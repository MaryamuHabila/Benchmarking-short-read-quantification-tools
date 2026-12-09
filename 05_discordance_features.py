#!/usr/bin/env python3
"""05 — Why do the pipelines disagree? Gene and transcript features of discordant detection.

  (a) lncRNA and pseudogene genes detected by at least one pipeline: share detected by
      ALL pipelines (concordant) vs by a subset, stratified by genomic context, isoform
      number, exon structure, length and expression. Pipeline-specific detection rate per stratum.
  (b) Transcript-length dependence: detection rate of each transcript pipeline by
      spliced-length bin, and the effective-length/length ratio that drives it.
  (c) Small RNAs (miRNA, snoRNA, snRNA, misc): detection by host context
      (same-strand host gene vs not). For intragenic small RNAs, correlation of the small
      RNA's counts with its host gene's counts across samples (pre-mRNA read-through signal).
  (d) Optional: multi-mapping share per gene from featureCounts (unique vs -M --fraction).

Outputs (tables/): T_feat_strata.tsv, T_length_detection.tsv, T_efflen_ratio.tsv,
                   T_smallrna_context.tsv, T_smallrna_host_corr.tsv, T_multimap_share.tsv
"""
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from ncb_common import (load_config, log, load_matrix, load_gene_annot, load_tx_annot, contrast_samples,
                        write_table, cache_dir, GENE_PIPELINES, TX_PIPELINES)

LEN_BINS = [0, 100, 200, 300, 400, 500, 750, 1000, 1500, 2000, 3000, 5000, 1e9]
LEN_LABELS = ["<100", "100-199", "200-299", "300-399", "400-499", "500-749", "750-999",
              "1.0-1.5k", "1.5-2k", "2-3k", "3-5k", ">5k"]


def multimap_share(cfg, ga):
    """1 - unique/fractional counts per gene, from two featureCounts runs (optional)."""
    fc = cfg.get("featurecounts") or {}
    out = []
    for ds, f in fc.items():
        try:
            u = pd.read_csv(f["unique"], sep="\t", comment="#", index_col=0).iloc[:, 5:].sum(axis=1)
            m = pd.read_csv(f["fractional"], sep="\t", comment="#", index_col=0).iloc[:, 5:].sum(axis=1)
        except Exception as e:  # noqa: BLE001
            log.warning(f"featureCounts files for {ds} unreadable: {e}")
            continue
        share = (1 - u / m.replace(0, np.nan)).clip(0, 1)
        out.append(pd.DataFrame({"dataset": ds, "gene_id": share.index, "multimap_share": share.values,
                                 "fractional_counts": m.values}))
    if not out:
        return None
    mm = pd.concat(out)
    return mm.groupby("gene_id")["multimap_share"].mean()


def main():
    cfg = load_config()
    ga = load_gene_annot(cfg)
    ta = load_tx_annot(cfg)
    cd = cache_dir(cfg)
    mm = multimap_share(cfg, ga)
    if mm is not None:
        ga["multimap_share"] = mm.reindex(ga.index)
        write_table(ga[["gene_name", "category", "multimap_share"]].dropna().reset_index(), cfg, "T_multimap_share.tsv")

    strata, lens, effr, sctx, hcorr = [], [], [], [], []
    for cname in cfg["contrasts"]:
        pD = cd / f"detected_gene__{cname}.tsv.gz"
        if not pD.exists():
            continue
        D = pd.read_csv(pD, sep="\t", index_col=0).astype(bool)
        pipes = list(D.columns)
        # mean log2 CPM over pipelines (expression stratum)
        cpms = []
        for p in pipes:
            m = load_matrix(cfg, "gene", "counts", p)
            d, n = contrast_samples(cfg, cname, m.columns)
            x = m[d + n]
            cpms.append(np.log2(x.div(x.sum()) * 1e6 + 1).mean(axis=1))
        expr = pd.concat(cpms, axis=1).max(axis=1)

        # ---------------- (a) strata ----------------
        a = ga.copy()
        a["expr_bin"] = pd.cut(expr.reindex(a.index), [-1, 1, 2, 4, 6, 100],
                               labels=["<1", "1-2", "2-4", "4-6", ">6"])
        a["tx_bin"] = pd.cut(a["n_transcripts"], [0, 1, 3, 1e6], labels=["1", "2-3", ">=4"])
        a["exon_bin"] = pd.cut(a["max_tx_exons"], [0, 1, 2, 4, 1e6], labels=["1", "2", "3-4", ">=5"])
        a["len_bin"] = pd.cut(a["union_exonic_length"], [0, 500, 1000, 2000, 5000, 1e9],
                              labels=["<0.5k", "0.5-1k", "1-2k", "2-5k", ">5k"])
        if "multimap_share" in a:
            a["mm_bin"] = pd.cut(a["multimap_share"], [-0.01, 0.05, 0.25, 0.5, 1.01],
                                 labels=["<5%", "5-25%", "25-50%", ">50%"])
        feats = ["context", "tx_bin", "exon_bin", "len_bin", "expr_bin"] + (["mm_bin"] if "mm_bin" in a else [])
        Dj = D.reindex(a.index).fillna(False).astype(bool)
        anyd = Dj.any(axis=1)
        alld = Dj.all(axis=1)
        for mcat in ["lncRNA", "Pseudogene", "Protein-coding"]:
            sel = (a["main_category"] == mcat) & anyd
            for f in feats:
                for lvl, idx in a[sel].groupby(f, observed=True).groups.items():
                    if lvl == "" or len(idx) < 5:
                        continue
                    row = dict(contrast=cname, main_category=mcat, feature=f, level=str(lvl), n=len(idx),
                               pct_concordant=100 * alld[idx].mean())
                    for p in pipes:
                        row[f"pct_detected_{p}"] = 100 * Dj.loc[idx, p].mean()
                    strata.append(row)

        # ---------------- (c) small RNA context ----------------
        small = a[a["category"].isin(["miRNA", "snoRNA/scaRNA", "snRNA", "misc small RNA"])]
        for (cat, ctx), sub in small.groupby(["category", "context"]):
            row = dict(contrast=cname, category=cat, context=ctx, annotated=len(sub))
            for p in pipes:
                row[f"detected_{p}"] = int(Dj.loc[sub.index, p].astype(bool).sum())
            sctx.append(row)
        # host correlation (HTSeq and every other pipeline)
        for p in pipes:
            m = load_matrix(cfg, "gene", "counts", p)
            d, n = contrast_samples(cfg, cname, m.columns)
            S = d + n
            x = np.log2(m[S] + 1)
            sub = small[(small["context"] == "intragenic, same strand") & Dj[p].reindex(small.index).fillna(False)]
            for gid, row in sub.iterrows():
                h = row["host_gene_id"]
                if h not in x.index or x.loc[gid].std() == 0 or x.loc[h].std() == 0:
                    continue
                r = spearmanr(x.loc[gid], x.loc[h]).statistic
                hcorr.append(dict(contrast=cname, pipeline=p, gene_id=gid, gene_name=row["gene_name"],
                                  category=row["category"], host=row["host_gene_name"], rho=r,
                                  mean_log2_small=x.loc[gid].mean(), mean_log2_host=x.loc[h].mean()))

        # ---------------- (b) transcript length ----------------
        pT = cd / f"detected_tx__{cname}.tsv.gz"
        if pT.exists():
            T = pd.read_csv(pT, sep="\t", index_col=0).astype(bool)
            t = ta.reindex(T.index)
            t["len_bin"] = pd.cut(t["tx_length"], LEN_BINS, labels=LEN_LABELS, right=False)
            for grp_name, tsel in (("all", t.index), ("non-coding", t.index[t["tx_category"] != "Protein-coding"]),
                                   ("protein-coding", t.index[t["tx_category"] == "Protein-coding"])):
                tt = t.loc[tsel]
                for lb, idx in tt.groupby("len_bin", observed=True).groups.items():
                    row = dict(contrast=cname, set=grp_name, len_bin=str(lb), n=len(idx))
                    for p in T.columns:
                        row[f"pct_detected_{p}"] = 100 * T.loc[idx, p].mean()
                    lens.append(row)
            for p in T.columns:
                E = load_matrix(cfg, "tx", "efflen", p)
                if E is None:
                    continue
                d, n = contrast_samples(cfg, cname, E.columns)
                e = E[d + n].median(axis=1)
                r = (e / ta["tx_length"].reindex(e.index)).replace([np.inf, -np.inf], np.nan)
                bins = pd.cut(ta["tx_length"].reindex(e.index), LEN_BINS, labels=LEN_LABELS, right=False)
                q = r.groupby(bins, observed=True).quantile([0.25, 0.5, 0.75]).unstack()
                for lb, rr in q.iterrows():
                    effr.append(dict(contrast=cname, pipeline=p, len_bin=str(lb), q25=rr[0.25],
                                     median=rr[0.5], q75=rr[0.75]))
        log.info(f"{cname}: features done")

    write_table(pd.DataFrame(strata), cfg, "T_feat_strata.tsv")
    write_table(pd.DataFrame(lens), cfg, "T_length_detection.tsv")
    write_table(pd.DataFrame(effr), cfg, "T_efflen_ratio.tsv")
    write_table(pd.DataFrame(sctx), cfg, "T_smallrna_context.tsv")
    write_table(pd.DataFrame(hcorr), cfg, "T_smallrna_host_corr.tsv")


if __name__ == "__main__":
    main()
