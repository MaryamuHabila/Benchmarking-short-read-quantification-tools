#!/usr/bin/env python3
"""10 — Does pipeline choice change the biological answer?

  * overlap of DE gene sets between pipelines (Jaccard), per RNA class
  * agreement of log2 fold changes (Spearman) for genes tested by both pipelines
  * concordance-at-the-top (CAT) curves: overlap of the k most significant genes
  * replication across contrasts: of genes DE in one contrast, the share that are
    p < 0.05 with the same sign in another (C1 and C2 share the GSE147026 reference
    samples, so their agreement is not independent; in this design every contrast uses the
    GSE147026 donors as reference)
  * candidate disease ncRNAs: lncRNAs / pseudogenes / small RNAs called DE in the same
    direction in >= 2 contrasts, and how many pipelines support each

Outputs (tables/): T_de_jaccard.tsv, T_de_lfc_corr.tsv, T_de_cat.tsv, T_de_replication.tsv,
                   T_candidates_ncRNA.tsv
"""
import itertools

import numpy as np
import pandas as pd

from ncb_common import (load_config, log, load_gene_annot, write_table, cache_dir, candidate_contrasts, GENE_PIPELINES)

CLASSES = {"All": None, "Protein-coding": ["Protein-coding"], "lncRNA": ["lncRNA"],
           "Pseudogene": ["Pseudogene"], "Small RNA": ["miRNA", "snoRNA/scaRNA", "snRNA", "misc small RNA"]}
KS = [10, 25, 50, 100, 200, 300, 500, 750, 1000]


def load_res(cfg, cname, p):
    f = cache_dir(cfg) / f"de__{cname}__{p}.tsv.gz"
    return pd.read_csv(f, sep="\t", index_col=0) if f.exists() else None


def subset(res, cls):
    cats = CLASSES[cls]
    return res if cats is None else res[res["main_category"].isin(cats)]


def main():
    cfg = load_config()
    ga = load_gene_annot(cfg)
    R = {c: {p: load_res(cfg, c, p) for p in GENE_PIPELINES} for c in cfg["contrasts"]}
    R = {c: {p: r for p, r in d.items() if r is not None} for c, d in R.items()}
    R = {c: d for c, d in R.items() if len(d) >= 2}
    jac, lfc, cat, rep = [], [], [], []
    for cname, rs in R.items():
        for a, b in itertools.combinations(rs, 2):
            for cls in CLASSES:
                A, B = subset(rs[a], cls), subset(rs[b], cls)
                da, db = set(A.index[A["de"]]), set(B.index[B["de"]])
                u = da | db
                jac.append(dict(contrast=cname, pipe_a=a, pipe_b=b, rna_class=cls, de_a=len(da), de_b=len(db),
                                both=len(da & db), jaccard=len(da & db) / len(u) if u else np.nan))
                common = A.index.intersection(B.index)
                if len(common) >= 10:
                    r = A.loc[common, "log2FoldChange"].rank().corr(B.loc[common, "log2FoldChange"].rank())
                    lfc.append(dict(contrast=cname, pipe_a=a, pipe_b=b, rna_class=cls, n=len(common), spearman=r))
                ra = A.sort_values("pvalue").index
                rb = B.sort_values("pvalue").index
                for k in KS:
                    if k > min(len(ra), len(rb)):
                        break
                    cat.append(dict(contrast=cname, pipe_a=a, pipe_b=b, rna_class=cls, k=k,
                                    concordance=len(set(ra[:k]) & set(rb[:k])) / k))
    # replication across contrasts, within a pipeline
    shared_ref = {}
    for c1, c2 in itertools.permutations(R, 2):
        n1, n2 = cfg["contrasts"][c1]["normal"], cfg["contrasts"][c2]["normal"]
        shared_ref[(c1, c2)] = list(n1) == list(n2)
    for c1, c2 in itertools.permutations(R, 2):
        for p in set(R[c1]) & set(R[c2]):
            for cls in CLASSES:
                A, B = subset(R[c1][p], cls), subset(R[c2][p], cls)
                de = A.index[A["de"]]
                tested = de.intersection(B.index)
                if len(de) == 0:
                    continue
                same = (np.sign(A.loc[tested, "log2FoldChange"]) == np.sign(B.loc[tested, "log2FoldChange"])) & \
                       (B.loc[tested, "pvalue"] < 0.05)
                rep.append(dict(discovery=c1, replication=c2, pipeline=p, rna_class=cls, de_discovery=len(de),
                                tested_in_replication=len(tested), replicated=int(same.sum()),
                                pct_replicated_of_de=100 * same.sum() / len(de),
                                shared_reference=shared_ref[(c1, c2)]))
    write_table(pd.DataFrame(jac), cfg, "T_de_jaccard.tsv")
    write_table(pd.DataFrame(lfc), cfg, "T_de_lfc_corr.tsv")
    write_table(pd.DataFrame(cat), cfg, "T_de_cat.tsv")
    write_table(pd.DataFrame(rep), cfg, "T_de_replication.tsv")

    # candidates: non-coding genes DE in the same direction in >= 2 contrasts, per pipeline
    cand = []
    nc = ga.index[ga["main_category"].isin(["lncRNA", "Pseudogene", "miRNA", "snoRNA/scaRNA", "snRNA", "misc small RNA"])]
    cc = candidate_contrasts(cfg)
    for p in GENE_PIPELINES:
        calls = []
        for cname, rs in R.items():
            if cname not in cc:
                continue
            if p in rs:
                r = rs[p]
                s = np.sign(r["log2FoldChange"]).where(r["de"], 0)
                calls.append(s.rename(cname))
        if len(calls) < 2:
            continue
        C = pd.concat(calls, axis=1).fillna(0).reindex(nc).fillna(0)
        up, down = (C > 0).sum(axis=1), (C < 0).sum(axis=1)
        hit = C.index[(up >= 2) | (down >= 2)]
        for g in hit:
            cand.append(dict(gene_id=g, pipeline=p, direction="up" if up[g] >= 2 else "down",
                             n_contrasts=int(max(up[g], down[g])),
                             contrasts=";".join(C.columns[C.loc[g] != 0])))
    cand = pd.DataFrame(cand)
    if len(cand):
        support = cand.groupby(["gene_id", "direction"])["pipeline"].agg(lambda x: ";".join(sorted(x))).rename("pipelines")
        nsup = cand.groupby(["gene_id", "direction"]).size().rename("n_pipelines")
        out = pd.concat([support, nsup], axis=1).reset_index()
        out = out.join(ga[["gene_name", "category", "context"]], on="gene_id").sort_values(
            ["n_pipelines", "category"], ascending=[False, True])
        write_table(out, cfg, "T_candidates_ncRNA.tsv")
    log.info("DE consistency done")


if __name__ == "__main__":
    main()
