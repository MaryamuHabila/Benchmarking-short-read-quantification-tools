#!/usr/bin/env python3
"""11 — Literature vascular non-coding RNAs: does each pipeline see them, and call them DE?

A fixed panel of lncRNAs, miRNA precursors and a pseudogene with published roles in
aortic aneurysm/dissection or vascular smooth muscle biology. Names missing from the
Ensembl 115 GTF are reported and skipped.

Outputs (tables/): T_vascular_panel.tsv (gene x contrast x pipeline: detection, mean log2 CPM,
                   log2FC, padj, DE call), T_vascular_panel_missing.tsv
"""
import numpy as np
import pandas as pd

from ncb_common import (load_config, log, load_matrix, load_gene_annot, contrast_samples, write_table,
                        cache_dir, GENE_PIPELINES)

# name: (class, evidence note). Evidence notes point to the reference list of the manuscript.
PANEL = {
    "H19": ("lncRNA", "AAA (Li 2018); aortic dissection (Wang 2025)"),
    "CARMN": ("lncRNA", "miR-143/145 host; AAA, VSMC phenotype (Liu 2024)"),
    "MALAT1": ("lncRNA", "reviewed in Kumar 2019, Ding 2022"),
    "MEG3": ("lncRNA", "reviewed in Kumar 2019, Ding 2022"),
    "NEAT1": ("lncRNA", "reviewed in Ding 2022"),
    "XIST": ("lncRNA", "TAAD VSMC (Zhang 2020)"),
    "HIF1A-AS2": ("lncRNA", "aortic dissection VSMC (Zhang 2022)"),
    "HIF1A-AS1": ("lncRNA", "reviewed in Ding 2022"),
    "CDKN2B-AS1": ("lncRNA", "ANRIL; reviewed in Kumar 2019"),
    "SMILR": ("lncRNA", "VSMC proliferation (Ballantyne 2016)"),
    "GAS5": ("lncRNA", "reviewed in Ding 2022"),
    "TUG1": ("lncRNA", "reviewed in Ding 2022"),
    "MIAT": ("lncRNA", "reviewed in Ding 2022"),
    "PVT1": ("lncRNA", "reviewed in Ding 2022"),
    "MIR21": ("miRNA", "AAA (Maegdefessel 2012)"),
    "MIR29A": ("miRNA", "aortic dilation (Boon 2011)"),
    "MIR29B1": ("miRNA", "aortic dilation (Boon 2011)"),
    "MIR29B2": ("miRNA", "aortic dilation (Boon 2011)"),
    "MIR29C": ("miRNA", "aortic dilation (Boon 2011)"),
    "MIR143": ("miRNA", "VSMC fate (Cordes 2009)"),
    "MIR145": ("miRNA", "VSMC fate (Cordes 2009)"),
    "MIR126": ("miRNA", "reviewed in Kumar 2019"),
    "MIR195": ("miRNA", "reviewed in Kumar 2019"),
    "MIR221": ("miRNA", "reviewed in Kumar 2019"),
    "MIR222": ("miRNA", "reviewed in Kumar 2019"),
    "PTENP1": ("pseudogene", "ceRNA of PTEN (Poliseno 2010)"),
}


def main():
    cfg = load_config()
    ga = load_gene_annot(cfg)
    by_name = ga.reset_index().drop_duplicates("gene_name").set_index("gene_name")
    missing = [n for n in PANEL if n not in by_name.index]
    if missing:
        log.warning("not in Ensembl 115 GTF (skipped): " + ", ".join(missing))
    rows = []
    for cname in cfg["contrasts"]:
        for p in GENE_PIPELINES:
            m = load_matrix(cfg, "gene", "counts", p)
            if m is None:
                continue
            d, n = contrast_samples(cfg, cname, m.columns)
            if len(d) < 2 or len(n) < 2:
                continue
            S = d + n
            cpm = m[S].div(m[S].sum()) * 1e6
            fde = cache_dir(cfg) / f"de__{cname}__{p}.tsv.gz"
            de = pd.read_csv(fde, sep="\t", index_col=0) if fde.exists() else None
            nmin = min(len(d), len(n))
            for name, (cls, ev) in PANEL.items():
                if name not in by_name.index:
                    continue
                gid = by_name.loc[name, "gene_id"]
                cnt = m.loc[gid, S] if gid in m.index else pd.Series(0, index=S)
                row = dict(contrast=cname, pipeline=p, gene_name=name, gene_id=gid, rna_class=cls,
                           biotype=by_name.loc[name, "gene_biotype"], context=by_name.loc[name, "context"],
                           host=by_name.loc[name, "host_gene_name"], evidence=ev,
                           detected=bool((cnt >= cfg["detect_min_count"]).sum() >= nmin),
                           mean_count=float(cnt.mean()),
                           mean_log2cpm=float(np.log2(cpm.loc[gid] + 1).mean()) if gid in cpm.index else 0.0)
                if de is not None and gid in de.index:
                    row.update(log2FC=de.loc[gid, "log2FoldChange"], padj=de.loc[gid, "padj"], de=bool(de.loc[gid, "de"]))
                else:
                    row.update(log2FC=np.nan, padj=np.nan, de=False)
                rows.append(row)
    write_table(pd.DataFrame(rows), cfg, "T_vascular_panel.tsv")
    write_table(pd.DataFrame({"gene_name": missing}), cfg, "T_vascular_panel_missing.tsv")


if __name__ == "__main__":
    main()
