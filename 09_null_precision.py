#!/usr/bin/env python3
"""09 — Ground-truth-free performance: false discoveries in mock comparisons, and precision.

The same reads go into every pipeline, so between-sample variability that differs between
pipelines for the same gene in the same samples is quantification noise, not biology.

(a) Mock comparisons. A homogeneous group (default: the 10 GSE153434 TAAD tissues) is split
    at random into two halves; nothing differs between halves except chance, so every
    significant gene is a false discovery. The same splits are used for every pipeline.
    Reported per RNA class: genes with padj < 0.05, and genes passing the full DE call.
(b) Precision. In the same group, coefficient of variation of size-factor-normalised counts
    for genes detected by every pipeline (same genes, same samples, four quantifications).

Outputs (tables/): T_null_fp.tsv, T_precision_cv_summary.tsv, T_precision_cv_genes.tsv.gz
Runtime: ~null_splits x 4 DESeq2 fits (about 30-60 min for 20 splits on 8 cores).
"""
import itertools
import math

import numpy as np
import pandas as pd

from ncb_common import (load_config, log, load_matrix, load_gene_annot, samples_for, detected,
                        run_pydeseq2, write_table, tables_dir, GENE_PIPELINES)


def median_of_ratios(x: pd.DataFrame) -> pd.Series:
    lx = np.log(x.replace(0, np.nan))
    keep = lx.notna().all(axis=1)
    geo = lx[keep].mean(axis=1)
    return np.exp(lx[keep].sub(geo, axis=0).median())


def main():
    cfg = load_config()
    ga = load_gene_annot(cfg)
    rng = np.random.default_rng(cfg["seed"])
    mc, padj, lfc = cfg["detect_min_count"], cfg["de_padj"], cfg["de_lfc"]
    mats = {p: load_matrix(cfg, "gene", "counts", p) for p in GENE_PIPELINES}
    mats = {p: m for p, m in mats.items() if m is not None}
    fp_rows, cv_rows, cv_genes = [], [], []
    for ds, grp in cfg.get("null_sets", []):
        common = None
        for p, m in mats.items():
            s = set(samples_for(cfg, ds, grp, m.columns))
            common = s if common is None else common & s
        S = sorted(common or [])
        if len(S) < 4:
            log.warning(f"null set {ds}/{grp}: {len(S)} samples in all pipelines; skipped")
            continue
        h = len(S) // 2
        all_splits = [c for c in itertools.combinations(S, h) if S[0] in c]  # each split once
        k = min(cfg["null_splits"], len(all_splits))
        pick = rng.choice(len(all_splits), size=k, replace=False)
        log.info(f"null set {ds}/{grp}: n={len(S)}, {k} of {len(all_splits)} distinct splits")
        for si, ix in enumerate(pick):
            A = list(all_splits[ix])
            B = [s for s in S if s not in A][:h]
            for p, m in mats.items():
                keep = detected(m, A + B, mc, h)
                res = run_pydeseq2(m.loc[keep], A, B, n_cpus=cfg["threads"])
                res["main_category"] = ga["main_category"].reindex(res.index)
                sig = res["padj"] < padj
                de = sig & (res["log2FoldChange"].abs() > lfc)
                for mcat, sub in res.groupby("main_category"):
                    fp_rows.append(dict(null_set=f"{ds}:{grp}", split=si, pipeline=p, main_category=mcat,
                                        tested=len(sub), padj_lt=int(sig[sub.index].sum()),
                                        de_call=int(de[sub.index].sum())))
            log.info(f"  split {si+1}/{k} done")

        # ---- precision ----
        det_all = None
        norm = {}
        for p, m in mats.items():
            x = m[S]
            dd = detected(x, S, mc, len(S))  # detected in every sample of the set
            det_all = dd if det_all is None else (det_all & dd.reindex(det_all.index).fillna(False))
            norm[p] = x / median_of_ratios(x)
        genes = det_all[det_all].index
        for p, x in norm.items():
            v = x.loc[genes]
            cv = v.std(axis=1, ddof=1) / v.mean(axis=1)
            mean_all = np.log2(pd.concat([norm[q].loc[genes].mean(axis=1) for q in norm], axis=1).mean(axis=1) + 1)
            df = pd.DataFrame({"null_set": f"{ds}:{grp}", "pipeline": p, "gene_id": genes, "cv": cv.values,
                               "log2_mean": mean_all.values,
                               "main_category": ga["main_category"].reindex(genes).values})
            cv_genes.append(df)
        cg = pd.concat(cv_genes)
        cg["expr_bin"] = pd.qcut(cg["log2_mean"], 4, labels=["Q1 (lowest)", "Q2", "Q3", "Q4 (highest)"])
        for (p, mcat, eb), sub in cg.groupby(["pipeline", "main_category", "expr_bin"], observed=True):
            cv_rows.append(dict(null_set=f"{ds}:{grp}", pipeline=p, main_category=mcat, expr_bin=str(eb),
                                genes=len(sub), median_cv=sub["cv"].median()))
        # paired comparison: per gene, which pipeline gives the lowest CV
        wide = cg.pivot_table(index="gene_id", columns="pipeline", values="cv")
        best = wide.idxmin(axis=1).value_counts(normalize=True) * 100
        log.info("share of genes where each pipeline has the lowest CV:\n" + best.round(1).to_string())

    write_table(pd.DataFrame(fp_rows), cfg, "T_null_fp.tsv")
    write_table(pd.DataFrame(cv_rows), cfg, "T_precision_cv_summary.tsv")
    if cv_genes:
        pd.concat(cv_genes).to_csv(tables_dir(cfg) / "T_precision_cv_genes.tsv.gz", sep="\t", index=False)


if __name__ == "__main__":
    main()
