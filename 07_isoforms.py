#!/usr/bin/env python3
"""07 — Do the transcript-level pipelines agree on which isoform a gene mainly makes?

For multi-isoform genes detected by all three transcript pipelines (STAR-RSEM,
STAR-Salmon, Salmon) in a contrast:
  * dominant isoform = highest mean TPM over the contrast's samples
  * agreement: all three pick the same isoform; pairwise agreement
  * biotype of the dominant isoform (e.g. how often a retained-intron transcript wins:
    intronic reads from pre-mRNA are abundant in rRNA-depleted total RNA libraries)
  * number of isoforms detected per gene
Outputs (tables/): T_iso_dominant.tsv, T_iso_dominant_biotype.tsv, T_iso_per_gene.tsv
"""
import itertools

import numpy as np
import pandas as pd

from ncb_common import (load_config, log, load_matrix, load_gene_annot, load_tx_annot, contrast_samples,
                        write_table, cache_dir, TX_PIPELINES)


def main():
    cfg = load_config()
    ga = load_gene_annot(cfg)
    ta = load_tx_annot(cfg)
    cd = cache_dir(cfg)
    dom_rows, bt_rows, per_rows = [], [], []
    for cname in cfg["contrasts"]:
        fg, ft = cd / f"detected_gene__{cname}.tsv.gz", cd / f"detected_tx__{cname}.tsv.gz"
        if not (fg.exists() and ft.exists()):
            continue
        DG = pd.read_csv(fg, sep="\t", index_col=0).astype(bool)
        DT = pd.read_csv(ft, sep="\t", index_col=0).astype(bool)
        pipes = [p for p in TX_PIPELINES if p in DT.columns and p in DG.columns]
        if len(pipes) < 2:
            continue
        multi = ga.index[ga["n_transcripts"] >= 2]
        genes = DG.index[DG[pipes].all(axis=1)].intersection(multi)
        tx_sub = ta[ta["gene_id"].isin(genes)]
        dom = {}
        for p in pipes:
            T = load_matrix(cfg, "tx", "tpm", p)
            d, n = contrast_samples(cfg, cname, T.columns)
            mt = T.loc[T.index.intersection(tx_sub.index), d + n].mean(axis=1)
            df = pd.DataFrame({"tpm": mt, "gene_id": tx_sub["gene_id"].reindex(mt.index)})
            df.index.name = "transcript_id"
            dom[p] = df.sort_values("tpm", ascending=False).groupby("gene_id").head(1).reset_index().set_index("gene_id")["transcript_id"]
            # number of detected isoforms per detected gene
            nd = DT[p].reindex(ta.index).fillna(False).groupby(ta["gene_id"]).sum()
            for mcat in ["Protein-coding", "lncRNA"]:
                gg = DG.index[DG[p]].intersection(ga.index[ga["main_category"] == mcat])
                v = nd.reindex(gg).fillna(0)
                for k, cnt in v.clip(upper=6).value_counts().sort_index().items():
                    per_rows.append(dict(contrast=cname, pipeline=p, main_category=mcat,
                                         isoforms_detected=("6+" if k >= 6 else str(int(k))), genes=int(cnt)))
        Dm = pd.DataFrame(dom).dropna()
        Dm["main_category"] = ga["main_category"].reindex(Dm.index)
        for mcat, sub in Dm.groupby("main_category"):
            if len(sub) < 10:
                continue
            row = dict(contrast=cname, main_category=mcat, genes=len(sub),
                       pct_all_agree=100 * (sub[pipes].nunique(axis=1) == 1).mean())
            for a, b in itertools.combinations(pipes, 2):
                row[f"pct_agree_{a}_vs_{b}"] = 100 * (sub[a] == sub[b]).mean()
            dom_rows.append(row)
            for p in pipes:
                bt = ta["tx_category"].reindex(sub[p]).value_counts(normalize=True) * 100
                for k, v in bt.items():
                    bt_rows.append(dict(contrast=cname, pipeline=p, main_category=mcat, dominant_tx_category=k, pct=v))
        log.info(f"{cname}: isoform analysis on {len(Dm)} multi-isoform genes")
    write_table(pd.DataFrame(dom_rows), cfg, "T_iso_dominant.tsv")
    write_table(pd.DataFrame(bt_rows), cfg, "T_iso_dominant_biotype.tsv")
    write_table(pd.DataFrame(per_rows), cfg, "T_iso_per_gene.tsv")


if __name__ == "__main__":
    main()
