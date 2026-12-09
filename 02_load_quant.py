#!/usr/bin/env python3
"""02 — Read every pipeline's per-sample output into gene and transcript matrices.

Per-sample files are read (not the nf-core merged tables) so that sample names can be
harmonised across runs and the GSE147026 donor aortas can be reused as the reference
for GSE153434 without re-quantification.

  STAR-HTSeq   <dir>/<sample>_counts.txt (+ __no_feature etc.)          gene counts
  STAR-RSEM    <dir>/<sample>.genes.results / .isoforms.results         expected_count, TPM, effective_length
  STAR-Salmon  <dir>/<sample>/{<sample>.quant.sf|quant.sf}              NumReads, TPM, EffectiveLength
  Salmon       <dir>/<sample>/{<sample>.quant.sf|quant.sf}

Gene level for Salmon/RSEM transcripts is the sum over the gene's transcripts
(the tximport 'no' countsFromAbundance default used by nf-core). HTSeq TPM is computed
from counts and union exonic length.

Outputs (cache/):
  gene_counts__<P>.tsv.gz, gene_tpm__<P>.tsv.gz         P in 4 gene-level pipelines
  tx_counts__<P>.tsv.gz,  tx_tpm__<P>.tsv.gz, tx_efflen__<P>.tsv.gz   P in 3 transcript pipelines
  htseq_special.tsv.gz                                    HTSeq __ counters per sample
Table: T_samples_loaded.tsv (which sample came from which file)
"""
import glob
import os
from pathlib import Path

import numpy as np
import pandas as pd

from ncb_common import (load_config, cache_dir, log, harmonise_sample, sid, strip_version,
                        load_gene_annot, load_tx_annot, write_table, mat_path,
                        GENE_PIPELINES, TX_PIPELINES)


def _keep(dataset_cfg, sample):
    from ncb_common import group_of
    return group_of(sample) in dataset_cfg.get("groups", ["Normal", "Disease"])


def read_htseq(dirs, ds, dcfg, rows):
    counts, special = {}, {}
    for d in dirs:
        for f in sorted(glob.glob(os.path.join(d, "*_counts.txt"))):
            s = harmonise_sample(os.path.basename(f)[: -len("_counts.txt")])
            if s is None or not _keep(dcfg, s):
                continue
            x = pd.read_csv(f, sep="\t", header=None, index_col=0, names=["id", "n"])["n"]
            if "__alignment_not_unique" not in x.index:
                log.warning(f"HTSeq {ds} {s}: {f} has no __ counters (incomplete run?) - skipped; rerun 00b")
                continue
            sid_ = sid(ds, s)
            if sid_ in counts:
                log.warning(f"HTSeq {ds}: duplicate sample {s} ({f}); keeping first")
                continue
            sp = x[x.index.str.startswith("__")]
            x = x[~x.index.str.startswith("__")]
            x.index = x.index.map(strip_version)
            counts[sid(ds, s)] = x
            special[sid(ds, s)] = sp
            rows.append((ds, "STAR-HTSeq", s, f))
    return counts, special


def read_rsem(dirs, ds, dcfg, rows):
    gc, gt, tc, tt, te = {}, {}, {}, {}, {}
    for d in dirs:
        for f in sorted(glob.glob(os.path.join(d, "*.genes.results"))):
            s = harmonise_sample(os.path.basename(f)[: -len(".genes.results")])
            if s is None or not _keep(dcfg, s):
                continue
            k = sid(ds, s)
            if k in gc:
                continue
            x = pd.read_csv(f, sep="\t", index_col=0)
            x.index = x.index.map(strip_version)
            gc[k], gt[k] = x["expected_count"], x["TPM"]
            fi = f[: -len(".genes.results")] + ".isoforms.results"
            if os.path.exists(fi):
                y = pd.read_csv(fi, sep="\t", index_col=0)
                y.index = y.index.map(strip_version)
                tc[k], tt[k], te[k] = y["expected_count"], y["TPM"], y["effective_length"]
            rows.append((ds, "STAR-RSEM", s, f))
    return gc, gt, tc, tt, te


def _salmon_quant_file(sample_dir):
    cands = sorted(glob.glob(os.path.join(sample_dir, "*.quant.sf"))) + \
        [os.path.join(sample_dir, "quant.sf")]
    for c in cands:
        if os.path.exists(c):
            return c
    return None


def read_salmon(dirs, ds, dcfg, rows, pipe):
    tc, tt, te = {}, {}, {}
    for d in dirs:
        if not os.path.isdir(d):
            log.warning(f"{pipe} {ds}: folder not found {d}")
            continue
        for sd in sorted(glob.glob(os.path.join(d, "*"))):
            if not os.path.isdir(sd):
                continue
            s = harmonise_sample(os.path.basename(sd))
            if s is None:
                continue
            q = _salmon_quant_file(sd)
            if q is None or not _keep(dcfg, s):
                continue
            k = sid(ds, s)
            if k in tc:
                log.warning(f"{pipe} {ds}: duplicate sample {s} ({sd}); keeping first")
                continue
            x = pd.read_csv(q, sep="\t", index_col=0)
            x.index = x.index.map(strip_version)
            tc[k], tt[k], te[k] = x["NumReads"], x["TPM"], x["EffectiveLength"]
            rows.append((ds, pipe, s, q))
    return tc, tt, te


def to_frame(d, index=None):
    if not d:
        return None
    df = pd.DataFrame(d)
    if index is not None:
        df = df.reindex(index).fillna(0.0)
    return df


def tx_to_gene(txm: pd.DataFrame, tx2g: pd.Series, genes_index) -> pd.DataFrame:
    g = tx2g.reindex(txm.index)
    miss = g.isna().sum()
    if miss:
        log.warning(f"{miss} transcripts not in GTF annotation (dropped from gene sums)")
    out = txm[g.notna()].groupby(g[g.notna()]).sum()
    return out.reindex(genes_index).fillna(0.0)


def htseq_tpm(counts: pd.DataFrame, length: pd.Series) -> pd.DataFrame:
    L = length.reindex(counts.index).fillna(length.median()) / 1e3
    rpk = counts.div(L, axis=0)
    return rpk / rpk.sum() * 1e6


def main():
    cfg = load_config()
    ga = load_gene_annot(cfg)
    ta = load_tx_annot(cfg)
    tx2g = ta["gene_id"]
    rows = []
    gene_c = {p: {} for p in GENE_PIPELINES}
    gene_t = {p: {} for p in GENE_PIPELINES}
    tx_c = {p: {} for p in TX_PIPELINES}
    tx_t = {p: {} for p in TX_PIPELINES}
    tx_e = {p: {} for p in TX_PIPELINES}
    specials = {}

    for ds, dcfg in cfg["datasets"].items():
        src = dcfg["sources"]
        if "STAR-HTSeq" in src:
            c, sp = read_htseq(src["STAR-HTSeq"], ds, dcfg, rows)
            gene_c["STAR-HTSeq"].update(c)
            specials.update(sp)
        if "STAR-RSEM" in src:
            gc, gt, tc, tt, te = read_rsem(src["STAR-RSEM"], ds, dcfg, rows)
            gene_c["STAR-RSEM"].update(gc); gene_t["STAR-RSEM"].update(gt)
            tx_c["STAR-RSEM"].update(tc); tx_t["STAR-RSEM"].update(tt); tx_e["STAR-RSEM"].update(te)
        for pipe in ("STAR-Salmon", "Salmon"):
            if pipe in src:
                tc, tt, te = read_salmon(src[pipe], ds, dcfg, rows, pipe)
                tx_c[pipe].update(tc); tx_t[pipe].update(tt); tx_e[pipe].update(te)

    genes = ga.index
    txs = ta.index
    cd = cache_dir(cfg)
    for p in TX_PIPELINES:
        if not tx_c[p]:
            log.warning(f"no transcript data for {p}")
            continue
        C, T, E = to_frame(tx_c[p], txs), to_frame(tx_t[p], txs), to_frame(tx_e[p], txs)
        C.to_csv(mat_path(cfg, "tx", "counts", p), sep="\t")
        T.to_csv(mat_path(cfg, "tx", "tpm", p), sep="\t")
        E.to_csv(mat_path(cfg, "tx", "efflen", p), sep="\t")
        if p in ("STAR-Salmon", "Salmon"):
            gene_c[p] = tx_to_gene(C, tx2g, genes)
            gene_t[p] = tx_to_gene(T, tx2g, genes)
        log.info(f"{p}: {C.shape[1]} samples, {C.shape[0]} transcripts")

    for p in GENE_PIPELINES:
        C = gene_c[p] if isinstance(gene_c[p], pd.DataFrame) else to_frame(gene_c[p], genes)
        if C is None or C.empty:
            log.warning(f"no gene data for {p}")
            continue
        C = C.reindex(genes).fillna(0.0)
        if p == "STAR-HTSeq":
            T = htseq_tpm(C, ga["union_exonic_length"])
        else:
            T = gene_t[p] if isinstance(gene_t[p], pd.DataFrame) else to_frame(gene_t[p], genes)
            T = T.reindex(genes).fillna(0.0)
        C = C[sorted(C.columns)]
        T = T[C.columns]
        C.to_csv(mat_path(cfg, "gene", "counts", p), sep="\t")
        T.to_csv(mat_path(cfg, "gene", "tpm", p), sep="\t")
        log.info(f"{p}: {C.shape[1]} samples ({', '.join(C.columns)})")

    if specials:
        pd.DataFrame(specials).T.to_csv(cd / "htseq_special.tsv.gz", sep="\t")
    tab = pd.DataFrame(rows, columns=["dataset", "pipeline", "sample", "file"])
    write_table(tab, cfg, "T_samples_loaded.tsv")
    # sample x pipeline presence matrix, printed for a quick check
    pres = tab.pivot_table(index=["dataset", "sample"], columns="pipeline", values="file", aggfunc="count").fillna(0).astype(int)
    print(pres.to_string())


if __name__ == "__main__":
    main()
