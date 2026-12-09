#!/usr/bin/env python3
"""08 — Differential expression (disease vs reference aorta) with each pipeline's gene counts.

Every contrast x gene-level pipeline: PyDESeq2 (~condition, Wald test), genes pre-filtered
by that pipeline's own detection rule (count >= 10 in >= smaller-group samples).
DE call: padj < de_padj and |log2FC| > de_lfc (0.05 and 1 by default, as in the source studies).

Outputs:
  cache/de__<contrast>__<pipeline>.tsv.gz   full results + gene name/category
  tables/T_de_counts.tsv                    tested / up / down per RNA class
  tables/T_de_all_<contrast>.tsv.gz          one wide table: log2FC and padj per pipeline (supplement)
"""
import numpy as np
import pandas as pd

from ncb_common import (load_config, log, load_matrix, load_gene_annot, contrast_samples, detected,
                        run_pydeseq2, write_table, cache_dir, tables_dir, GENE_PIPELINES)


def main():
    cfg = load_config()
    ga = load_gene_annot(cfg)
    mc, padj, lfc = cfg["detect_min_count"], cfg["de_padj"], cfg["de_lfc"]
    rows = []
    for cname in cfg["contrasts"]:
        wide = []
        for p in GENE_PIPELINES:
            m = load_matrix(cfg, "gene", "counts", p)
            if m is None:
                continue
            d, n = contrast_samples(cfg, cname, m.columns)
            if len(d) < 2 or len(n) < 2:
                continue
            keep = detected(m, d + n, mc, min(len(d), len(n)))
            res = run_pydeseq2(m.loc[keep], d, n, n_cpus=cfg["threads"])
            res = res.join(ga[["gene_name", "category", "main_category", "gene_biotype"]])
            res["de"] = (res["padj"] < padj) & (res["log2FoldChange"].abs() > lfc)
            res.to_csv(cache_dir(cfg) / f"de__{cname}__{p}.tsv.gz", sep="\t")
            for mcat, sub in res.groupby("main_category"):
                rows.append(dict(contrast=cname, pipeline=p, main_category=mcat, tested=len(sub),
                                 up=int((sub["de"] & (sub["log2FoldChange"] > 0)).sum()),
                                 down=int((sub["de"] & (sub["log2FoldChange"] < 0)).sum()),
                                 n_disease=len(d), n_normal=len(n)))
            w = res[["log2FoldChange", "padj", "baseMean"]].add_prefix(f"{p}|")
            wide.append(w)
            log.info(f"{cname} {p}: {int(res['de'].sum())} DE of {len(res)} tested")
        if wide:
            W = pd.concat(wide, axis=1).join(ga[["gene_name", "category"]])
            W.to_csv(tables_dir(cfg) / f"T_de_all_{cname}.tsv.gz", sep="\t")
    write_table(pd.DataFrame(rows), cfg, "T_de_counts.tsv")


if __name__ == "__main__":
    main()
