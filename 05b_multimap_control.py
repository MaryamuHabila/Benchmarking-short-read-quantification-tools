#!/usr/bin/env python3
"""05b - Multi-mapping control: is the HTSeq vs EM gap for small RNAs and pseudogenes a
multi-mapping effect?

Input: two featureCounts runs on the same STAR BAMs (00c_featurecounts_multimap.sh):
  FC-unique      uniquely aligned fragments only (the HTSeq rule)
  FC-fractional  multi-mapping fragments split 1/NH between their loci (no EM)
If FC-unique reproduces HTSeq and FC-fractional moves towards the EM pipelines, the gap is
caused by how multi-mapping reads are handled, not by the EM model or transcript-level
quantification.

Outputs (tables/):
  T_mm_control_composition.tsv  per sample: share of assigned fragments per RNA category
                                (all and nuclear-only) for FC-unique and FC-fractional
  T_mm_control_detect.tsv       per contrast: genes detected per main category, both routes
  T_mm_control_gene.tsv.gz      per gene, pooled over all samples: unique, fractional,
                                multimap_share = 1 - unique/fractional
  T_mm_control_vs_htseq.tsv     per dataset: Spearman rho and median ratio FC-unique / HTSeq
                                (sanity check that FC-unique is equivalent to HTSeq)
Skips quietly if the featureCounts files are absent.
"""
import os

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from ncb_common import (load_config, log, load_gene_annot, load_matrix, write_table, tables_dir, harmonise_sample,
                        sid, strip_version, contrast_samples, detected, group_of)

ROUTES = {"unique": "FC-unique", "fractional": "FC-fractional"}


def read_fc(path, ds, groups):
    x = pd.read_csv(path, sep="\t", comment="#", index_col=0, low_memory=False)
    x = x.iloc[:, 5:]
    x.index = x.index.map(strip_version)
    cols = {}
    for c in x.columns:
        s = harmonise_sample(os.path.basename(c))
        if s is not None and group_of(s) in groups:
            cols[c] = sid(ds, s)
    x = x[list(cols)].rename(columns=cols)
    return x.T.groupby(level=0).first().T


def main():
    cfg = load_config()
    fc = cfg.get("featurecounts") or {}
    ga = load_gene_annot(cfg)
    mats = {r: [] for r in ROUTES.values()}
    for ds, f in fc.items():
        if ds not in cfg["datasets"]:
            continue
        if not all(os.path.exists(f.get(k, "")) for k in ROUTES):
            log.info(f"featureCounts files for {ds} not found; skipped (run 00c_featurecounts_multimap.sh)")
            continue
        groups = cfg["datasets"][ds].get("groups", ["Normal", "Disease"])
        for k, r in ROUTES.items():
            mats[r].append(read_fc(f[k], ds, groups))
    mats = {r: pd.concat(v, axis=1).reindex(ga.index).fillna(0.0) for r, v in mats.items() if v}
    if not mats:
        log.info("no featureCounts data: multi-mapping control skipped")
        return

    cat = ga["category"]
    on_mt = ga["chrom"].astype(str).isin(["MT", "chrM"]).to_numpy()
    comp = []
    for r, m in mats.items():
        by = m.groupby(cat).sum()
        byn = m[~on_mt].groupby(cat[~on_mt]).sum()
        fr, frn = by / by.sum(), byn / byn.sum()
        for c in fr.index:
            for k in fr.columns:
                ds, s = k.split(":")
                comp.append(dict(dataset=ds, sample=s, sid=k, pipeline=r, category=c, fraction=fr.loc[c, k],
                                 fraction_nuclear=frn.loc[c, k] if c in frn.index else np.nan))
    write_table(pd.DataFrame(comp), cfg, "T_mm_control_composition.tsv")

    det = []
    mc = cfg["detect_min_count"]
    for cname in cfg["contrasts"]:
        for r, m in mats.items():
            d, n = contrast_samples(cfg, cname, m.columns)
            if len(d) < 2 or len(n) < 2:
                continue
            dd = detected(m, d + n, mc, min(len(d), len(n)))
            for mcat, sub in ga.groupby("main_category"):
                det.append(dict(contrast=cname, pipeline=r, main_category=mcat,
                                detected=int(dd.reindex(sub.index).fillna(False).sum()), annotated=len(sub)))
    write_table(pd.DataFrame(det), cfg, "T_mm_control_detect.tsv")

    if len(mats) == 2:
        u, f = mats["FC-unique"].sum(axis=1), mats["FC-fractional"].sum(axis=1)
        g = pd.DataFrame({"unique": u, "fractional": f})
        g["multimap_share"] = (1 - u / f.replace(0, np.nan)).clip(0, 1)
        g = g.join(ga[["gene_name", "category", "main_category", "gene_biotype"]])
        g.index.name = "gene_id"
        g.to_csv(tables_dir(cfg) / "T_mm_control_gene.tsv.gz", sep="\t")

    hs = load_matrix(cfg, "gene", "counts", "STAR-HTSeq")
    if hs is not None and "FC-unique" in mats:
        rows = []
        m = mats["FC-unique"]
        for ds in sorted({c.split(":")[0] for c in m.columns}):
            cols = [c for c in m.columns if c.startswith(ds + ":") and c in hs.columns]
            if not cols:
                continue
            a, b = m[cols].sum(axis=1), hs[cols].reindex(m.index).fillna(0).sum(axis=1)
            keep = (a + b) > 50
            ratio = (a[keep] + 1) / (b[keep] + 1)
            rows.append(dict(dataset=ds, genes=int(keep.sum()), spearman=spearmanr(a[keep], b[keep]).statistic,
                             median_ratio=float(ratio.median()),
                             pct_within_10pct=100 * float(((ratio > 0.9) & (ratio < 1.1)).mean())))
        write_table(pd.DataFrame(rows), cfg, "T_mm_control_vs_htseq.tsv")
    log.info("multi-mapping control done")


if __name__ == "__main__":
    main()
