#!/usr/bin/env python3
"""06 — Do the pipelines agree on how much of each RNA there is?

For every contrast and every pair of pipelines, by RNA class:
  * per-sample Spearman rho of TPM across genes detected by either pipeline
  * per-gene Spearman rho across samples (genes detected by both); share of genes with
    rho < 0.7 ('discordant', the definition of Zheng et al. 2019)
  * share of genes whose mean TPM differs more than 2-fold (|log2((a+1)/(b+1))| > 1)
Transcript level: the same for the three transcript pipelines.

Outputs (tables/): T_conc_gene_pairs.tsv, T_conc_tx_pairs.tsv, T_conc_gene_pergene.tsv.gz
"""
import itertools

import numpy as np
import pandas as pd

from ncb_common import (load_config, log, load_matrix, load_gene_annot, load_tx_annot, contrast_samples,
                        write_table, cache_dir, tables_dir, GENE_PIPELINES, TX_PIPELINES)


def rank_cols(x: pd.DataFrame) -> pd.DataFrame:
    return x.rank(axis=1)


def rowwise_spearman(a: pd.DataFrame, b: pd.DataFrame) -> pd.Series:
    """Spearman rho per row between two equally shaped frames (vectorised)."""
    ra = np.array(rank_cols(a), dtype=float, copy=True)
    rb = np.array(rank_cols(b), dtype=float, copy=True)
    ra -= ra.mean(axis=1, keepdims=True)
    rb -= rb.mean(axis=1, keepdims=True)
    num = (ra * rb).sum(axis=1)
    den = np.sqrt((ra ** 2).sum(axis=1) * (rb ** 2).sum(axis=1))
    with np.errstate(invalid="ignore", divide="ignore"):
        r = num / den
    return pd.Series(r, index=a.index)


def pair_stats(level, cfg, cname, pipes, annot, catcol, detfile):
    rows, pergene = [], []
    D = pd.read_csv(detfile, sep="\t", index_col=0).astype(bool)
    pipes = [p for p in pipes if p in D.columns]
    tpm = {p: load_matrix(cfg, level, "tpm", p) for p in pipes}
    for a, b in itertools.combinations(pipes, 2):
        da, na = contrast_samples(cfg, cname, tpm[a].columns)
        db, nb = contrast_samples(cfg, cname, tpm[b].columns)
        S = sorted(set(da + na) & set(db + nb))
        if len(S) < 4:
            continue
        A, B = tpm[a][S], tpm[b][S]
        either = D[a] | D[b]
        both = D[a] & D[b]
        for cat, sub in annot.groupby(catcol):
            ie = sub.index.intersection(either[either].index)
            ib = sub.index.intersection(both[both].index)
            if len(ie) < 10:
                continue
            la, lb = np.log2(A.loc[ie] + 1), np.log2(B.loc[ie] + 1)
            rho_s = [la[s].rank().corr(lb[s].rank()) for s in S]
            row = dict(contrast=cname, level=level, category=cat, pipe_a=a, pipe_b=b,
                       n_either=len(ie), n_both=len(ib), median_sample_rho=float(np.nanmedian(rho_s)),
                       min_sample_rho=float(np.nanmin(rho_s)))
            fd = (la.mean(axis=1) - lb.mean(axis=1)).abs()
            row["pct_gt2fold"] = 100 * float((fd > 1).mean())
            if len(ib) >= 10:
                r = rowwise_spearman(np.log2(A.loc[ib] + 1), np.log2(B.loc[ib] + 1))
                row["median_gene_rho"] = float(r.median())
                row["pct_gene_rho_lt0.7"] = 100 * float((r < 0.7).mean())
                if level == "gene":
                    pergene.append(pd.DataFrame({"contrast": cname, "gene_id": ib, "category": cat,
                                                 "pipe_a": a, "pipe_b": b, "rho": r.values}))
            rows.append(row)
    return rows, pergene


def main():
    cfg = load_config()
    ga = load_gene_annot(cfg)
    ta = load_tx_annot(cfg)
    cd = cache_dir(cfg)
    grows, trows, pg = [], [], []
    for cname in cfg["contrasts"]:
        f = cd / f"detected_gene__{cname}.tsv.gz"
        if f.exists():
            r, p = pair_stats("gene", cfg, cname, GENE_PIPELINES, ga, "main_category", f)
            grows += r
            pg += p
        f = cd / f"detected_tx__{cname}.tsv.gz"
        if f.exists():
            r, _ = pair_stats("tx", cfg, cname, TX_PIPELINES, ta, "tx_category", f)
            trows += r
        log.info(f"{cname}: concordance done")
    write_table(pd.DataFrame(grows), cfg, "T_conc_gene_pairs.tsv")
    write_table(pd.DataFrame(trows), cfg, "T_conc_tx_pairs.tsv")
    if pg:
        pd.concat(pg).to_csv(tables_dir(cfg) / "T_conc_gene_pergene.tsv.gz", sep="\t", index=False)


if __name__ == "__main__":
    main()
