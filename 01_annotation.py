#!/usr/bin/env python3
"""01 — Build gene and transcript feature tables from the Ensembl 115 GTF.

Outputs (cache/):
  gene_annotation.tsv.gz        one row per gene: biotype, category, coordinates,
                                union exonic length, n transcripts, n exons,
                                mono-exonic flag, genomic context (lncRNA:
                                intergenic/antisense/sense-overlapping; small RNAs:
                                same-strand host gene or not), host gene id/name
  transcript_annotation.tsv.gz  one row per transcript: gene, biotype, category,
                                spliced length, n exons, canonical / MANE tags, TSL
Tables (tables/):
  T_annotation_summary.tsv      genes and transcripts per category in Ensembl 115
"""
import gzip
import re
import sys
from collections import defaultdict

import numpy as np
import pandas as pd

from ncb_common import (load_config, cache_dir, log, biotype_to_category, tx_biotype_to_category,
                        write_table, CATEGORY_ORDER, TX_CATEGORY_ORDER)

ATTR = re.compile(r'(\S+) "([^"]*)"')


def parse_gtf(path):
    genes, txs, exons = {}, {}, []
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            feat = f[2]
            if feat not in ("gene", "transcript", "exon"):
                continue
            chrom, start, end, strand = f[0], int(f[3]), int(f[4]), f[6]
            attrs = {}
            tags = []
            for k, v in ATTR.findall(f[8]):
                if k == "tag":
                    tags.append(v)
                else:
                    attrs[k] = v
            gid = attrs.get("gene_id")
            if feat == "gene":
                genes[gid] = (chrom, start, end, strand, attrs.get("gene_name", gid),
                              attrs.get("gene_biotype", attrs.get("gene_type", "NA")))
            elif feat == "transcript":
                tid = attrs["transcript_id"]
                txs[tid] = (gid, chrom, start, end, strand,
                            attrs.get("transcript_name", tid),
                            attrs.get("transcript_biotype", attrs.get("transcript_type", "NA")),
                            attrs.get("transcript_support_level", "NA").split(" ")[0],
                            int("Ensembl_canonical" in tags), int("MANE_Select" in tags),
                            int("basic" in tags))
            else:
                exons.append((gid, attrs["transcript_id"], chrom, start, end, strand))
    return genes, txs, exons


def union_length(ex: pd.DataFrame) -> pd.Series:
    """Union exonic length per gene (vectorised interval merge)."""
    e = ex[["gene_id", "start", "end"]].sort_values(["gene_id", "start", "end"]).reset_index(drop=True)
    prev_end = e.groupby("gene_id")["end"].cummax().groupby(e["gene_id"]).shift(1)
    new_block = prev_end.isna() | (e["start"] > prev_end)
    block = new_block.cumsum()
    b = e.groupby(block).agg(gene_id=("gene_id", "first"), start=("start", "min"), end=("end", "max"))
    return (b["end"] - b["start"] + 1).groupby(b["gene_id"]).sum()


def overlaps_by_chrom(query: pd.DataFrame, ref: pd.DataFrame, chunk=2000):
    """For each query row, list ref row indices whose [start,end] overlaps (any strand)."""
    hits = {}
    for chrom, q in query.groupby("chrom"):
        r = ref[ref["chrom"] == chrom]
        if r.empty:
            continue
        rs, re_, ri = r["start"].to_numpy(), r["end"].to_numpy(), r.index.to_numpy()
        qs, qe, qi = q["start"].to_numpy(), q["end"].to_numpy(), q.index.to_numpy()
        for a in range(0, len(q), chunk):
            m = (qs[a:a+chunk, None] <= re_[None, :]) & (qe[a:a+chunk, None] >= rs[None, :])
            for k, row in enumerate(m):
                if row.any():
                    hits[qi[a + k]] = ri[row]
    return hits


def main():
    cfg = load_config()
    gtf = cfg["gtf"]
    log.info(f"parsing {gtf}")
    genes, txs, exons = parse_gtf(gtf)
    log.info(f"{len(genes)} genes, {len(txs)} transcripts, {len(exons)} exons")

    g = pd.DataFrame.from_dict(genes, orient="index",
                               columns=["chrom", "start", "end", "strand", "gene_name", "gene_biotype"])
    g.index.name = "gene_id"
    g["category"] = g["gene_biotype"].map(biotype_to_category)

    t = pd.DataFrame.from_dict(txs, orient="index",
                               columns=["gene_id", "chrom", "start", "end", "strand", "transcript_name",
                                        "transcript_biotype", "tsl", "canonical", "mane_select", "basic"])
    t.index.name = "transcript_id"
    ex = pd.DataFrame(exons, columns=["gene_id", "transcript_id", "chrom", "start", "end", "strand"])
    ex["len"] = ex["end"] - ex["start"] + 1

    tl = ex.groupby("transcript_id").agg(tx_length=("len", "sum"), n_exons=("len", "size"))
    t = t.join(tl)
    t["tx_category"] = t["transcript_biotype"].map(tx_biotype_to_category)
    t["gene_category"] = t["gene_id"].map(g["category"])
    t["gene_name"] = t["gene_id"].map(g["gene_name"])

    g["union_exonic_length"] = union_length(ex)
    g["n_transcripts"] = t.groupby("gene_id").size()
    g["n_unique_exons"] = ex.drop_duplicates(["gene_id", "start", "end"]).groupby("gene_id").size()
    g["max_tx_exons"] = t.groupby("gene_id")["n_exons"].max()
    g["mono_exonic"] = (g["max_tx_exons"] == 1).astype(int)
    g["max_tx_length"] = t.groupby("gene_id")["tx_length"].max()
    g["min_tx_length"] = t.groupby("gene_id")["tx_length"].min()

    # ---- genomic context ---------------------------------------------------
    host_cats = {"Protein-coding", "lncRNA"}
    pc = g[g["category"] == "Protein-coding"].reset_index()
    lnc = g[g["category"] == "lncRNA"].reset_index()
    hits = overlaps_by_chrom(lnc, pc)
    ctx = []
    for i, row in lnc.iterrows():
        h = hits.get(i)
        if h is None or len(h) == 0:
            ctx.append("intergenic")
            continue
        strands = pc.loc[h, "strand"].to_numpy()
        ctx.append("sense-overlapping" if (strands == row["strand"]).any() else "antisense")
    g["context"] = ""
    g.loc[lnc["gene_id"], "context"] = ctx

    # small RNAs: is there a same-strand PC/lncRNA gene body around them (a host)?
    small = g[g["category"].isin(["miRNA", "snoRNA/scaRNA", "snRNA", "misc small RNA"])].reset_index()
    hosts = g[g["category"].isin(host_cats)].reset_index()
    hits = overlaps_by_chrom(small, hosts)
    sctx, hid, hname = [], [], []
    for i, row in small.iterrows():
        h = hits.get(i)
        if h is None or len(h) == 0:
            sctx.append("intergenic"); hid.append(""); hname.append(""); continue
        hh = hosts.loc[h]
        same = hh[(hh["strand"] == row["strand"]) & (hh["gene_id"] != row["gene_id"])]
        if len(same):
            # prefer the shortest enclosing same-strand gene
            same = same.assign(L=same["end"] - same["start"]).sort_values("L")
            sctx.append("intragenic, same strand"); hid.append(same.iloc[0]["gene_id"]); hname.append(same.iloc[0]["gene_name"])
        else:
            sctx.append("intragenic, opposite strand"); hid.append(""); hname.append("")
    g.loc[small["gene_id"], "context"] = sctx
    g["host_gene_id"] = ""
    g["host_gene_name"] = ""
    g.loc[small["gene_id"], "host_gene_id"] = hid
    g.loc[small["gene_id"], "host_gene_name"] = hname

    cd = cache_dir(cfg)
    g.to_csv(cd / "gene_annotation.tsv.gz", sep="\t")
    t.to_csv(cd / "transcript_annotation.tsv.gz", sep="\t")
    log.info(f"wrote {cd/'gene_annotation.tsv.gz'} and transcript_annotation.tsv.gz")

    s1 = g.groupby("category").agg(genes=("gene_name", "size"),
                                   median_union_exonic_length=("union_exonic_length", "median"),
                                   median_transcripts=("n_transcripts", "median"),
                                   pct_mono_exonic=("mono_exonic", lambda x: round(100 * x.mean(), 1)))
    s1 = s1.reindex([c for c in CATEGORY_ORDER if c in s1.index]).reset_index()
    write_table(s1, cfg, "T_annotation_summary_genes.tsv")
    s2 = t.groupby("tx_category").agg(transcripts=("gene_id", "size"),
                                      median_length=("tx_length", "median"))
    s2 = s2.reindex([c for c in TX_CATEGORY_ORDER if c in s2.index]).reset_index()
    write_table(s2, cfg, "T_annotation_summary_transcripts.tsv")
    ctxs = g[g["context"] != ""].groupby(["category", "context"]).size().rename("genes").reset_index()
    write_table(ctxs, cfg, "T_annotation_context.tsv")


if __name__ == "__main__":
    main()
