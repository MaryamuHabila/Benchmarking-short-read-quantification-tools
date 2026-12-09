#!/usr/bin/env python3
"""04 — How many genes and transcripts of each RNA class does each pipeline detect?

Detection rule (per contrast = the disease + reference samples of one comparison):
  count >= detect_min_count (default 10) in >= n_min samples, n_min = size of the
  smaller group. This is the gene universe a DE analysis would test.
Sensitivity versions: thresholds 1..100 reads, and TPM >= 1 in >= n_min samples.

Outputs (tables/):
  T_detect_gene.tsv            contrast x pipeline x category: detected, annotated, %
  T_detect_gene_curve.tsv      same over count thresholds 1,2,5,10,20,50,100
  T_detect_gene_tpm1.tsv       TPM >= 1 rule
  T_detect_gene_persample.tsv  per-sample detected genes (>=1 and >=10 reads)
  T_detect_tx.tsv, T_detect_tx_curve.tsv   transcript level (3 pipelines)
  T_upset_gene.tsv             detected-set intersections per category (UpSet input)
  T_pipeline_specific_gene.tsv genes detected by exactly one pipeline, with features
Cache:
  detected_gene__<contrast>.tsv.gz, detected_tx__<contrast>.tsv.gz  (boolean gene x pipeline)
"""
import itertools

import numpy as np
import pandas as pd

from ncb_common import (load_config, log, load_matrix, load_gene_annot, load_tx_annot, contrast_samples,
                        detected, write_table, cache_dir, GENE_PIPELINES, TX_PIPELINES)

THRESHOLDS = [1, 2, 5, 10, 20, 50, 100]


def contrast_inputs(cfg, cname, level, pipes):
    mats, sets = {}, {}
    for p in pipes:
        m = load_matrix(cfg, level, "counts", p)
        if m is None:
            continue
        d, n = contrast_samples(cfg, cname, m.columns)
        if len(d) >= 2 and len(n) >= 2:
            mats[p] = m
            sets[p] = (d, n)
    return mats, sets


def main():
    cfg = load_config()
    ga = load_gene_annot(cfg)
    ta = load_tx_annot(cfg)
    mc = cfg["detect_min_count"]
    out, curve, tpm1, persample, upset, specific = [], [], [], [], [], []
    tx_out, tx_curve = [], []

    for cname in cfg["contrasts"]:
        # ------------------------------- genes ---------------------------------
        mats, sets = contrast_inputs(cfg, cname, "gene", GENE_PIPELINES)
        if len(mats) < 2:
            log.warning(f"{cname}: fewer than 2 pipelines with data; skipped")
            continue
        det = {}
        for p, m in mats.items():
            d, n = sets[p]
            S = d + n
            nmin = min(len(d), len(n))
            det[p] = detected(m, S, mc, nmin)
            for T in THRESHOLDS:
                dT = detected(m, S, T, nmin)
                for (cat, mcat), sub in ga.groupby(["category", "main_category"]):
                    curve.append(dict(contrast=cname, pipeline=p, threshold=T, category=cat,
                                      main_category=mcat, detected=int(dT.reindex(sub.index).fillna(False).sum())))
            tp = load_matrix(cfg, "gene", "tpm", p)
            dtp = detected(tp, S, 1.0, nmin)
            for (cat, mcat), sub in ga.groupby(["category", "main_category"]):
                ann = len(sub)
                nd = int(det[p].reindex(sub.index).fillna(False).sum())
                out.append(dict(contrast=cname, pipeline=p, category=cat, main_category=mcat,
                                detected=nd, annotated=ann, pct=100 * nd / ann, n_disease=len(d), n_normal=len(n)))
                tpm1.append(dict(contrast=cname, pipeline=p, category=cat, main_category=mcat,
                                 detected=int(dtp.reindex(sub.index).fillna(False).sum()), annotated=ann))
            for s in S:
                for cat, sub in ga.groupby("category"):
                    v = m.loc[m.index.intersection(sub.index), s]
                    persample.append(dict(contrast=cname, pipeline=p, sid=s, category=cat,
                                          ge1=int((v >= 1).sum()), ge10=int((v >= 10).sum())))
        D = pd.DataFrame(det).fillna(False)
        D.to_csv(cache_dir(cfg) / f"detected_gene__{cname}.tsv.gz", sep="\t")
        pipes = list(D.columns)
        # UpSet intersections (exclusive membership) per main category
        for mcat, sub in ga.groupby("main_category"):
            Dm = D.reindex(sub.index).fillna(False)
            Dm = Dm[Dm.any(axis=1)]
            key = Dm.apply(lambda r: "|".join([p for p in pipes if r[p]]), axis=1)
            for k, v in key.value_counts().items():
                upset.append(dict(contrast=cname, main_category=mcat, combination=k, genes=int(v),
                                  n_pipelines=k.count("|") + 1))
        # genes found by exactly one pipeline (or missed by exactly one)
        nd = D.sum(axis=1)
        for p in pipes:
            only = D.index[(nd == 1) & D[p]]
            missed = D.index[(nd == len(pipes) - 1) & ~D[p]]
            for kind, idx in (("only", only), ("missed_by", missed)):
                for gid in idx:
                    specific.append(dict(contrast=cname, pipeline=p, kind=kind, gene_id=gid))

        # ---------------------------- transcripts ------------------------------
        mats, sets = contrast_inputs(cfg, cname, "tx", TX_PIPELINES)
        if len(mats) >= 2:
            dtx = {}
            for p, m in mats.items():
                d, n = sets[p]
                S, nmin = d + n, min(len(d), len(n))
                dtx[p] = detected(m, S, mc, nmin)
                for T in THRESHOLDS:
                    dT = detected(m, S, T, nmin)
                    for cat, sub in ta.groupby("tx_category"):
                        tx_curve.append(dict(contrast=cname, pipeline=p, threshold=T, tx_category=cat,
                                             detected=int(dT.reindex(sub.index).fillna(False).sum())))
                # transcript category x parent-gene category (e.g. lncRNA transcripts of lncRNA genes)
                for (cat, gcat), sub in ta.groupby(["tx_category", "gene_category"]):
                    nd_ = int(dtx[p].reindex(sub.index).fillna(False).sum())
                    tx_out.append(dict(contrast=cname, pipeline=p, tx_category=cat, gene_category=gcat,
                                       detected=nd_, annotated=len(sub)))
            pd.DataFrame(dtx).fillna(False).to_csv(cache_dir(cfg) / f"detected_tx__{cname}.tsv.gz", sep="\t")
        log.info(f"{cname}: detection done ({', '.join(pipes)})")

    write_table(pd.DataFrame(out), cfg, "T_detect_gene.tsv")
    write_table(pd.DataFrame(curve), cfg, "T_detect_gene_curve.tsv")
    write_table(pd.DataFrame(tpm1), cfg, "T_detect_gene_tpm1.tsv")
    write_table(pd.DataFrame(persample), cfg, "T_detect_gene_persample.tsv")
    write_table(pd.DataFrame(upset), cfg, "T_upset_gene.tsv")
    sp = pd.DataFrame(specific)
    if len(sp):
        sp = sp.join(ga[["gene_name", "category", "main_category", "context", "union_exonic_length",
                         "n_transcripts", "mono_exonic"]], on="gene_id")
    write_table(sp, cfg, "T_pipeline_specific_gene.tsv")
    write_table(pd.DataFrame(tx_out), cfg, "T_detect_tx.tsv")
    write_table(pd.DataFrame(tx_curve), cfg, "T_detect_tx_curve.tsv")


if __name__ == "__main__":
    main()
