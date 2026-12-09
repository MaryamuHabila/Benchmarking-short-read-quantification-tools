#!/usr/bin/env python3
"""13 - Every number quoted in the manuscripts, computed from tables/.

Writes tables/manuscript_numbers.tsv (key, value, source). 14_manuscripts.py substitutes
{{KEY}} in the manuscript templates with these values. A key that cannot be computed gets
the value "n.a." and is listed at the end of the run, so nothing is silently invented.

Conventions: percentages to one decimal; counts as integers with thousands separators;
pipeline names as in the figures.
"""
import numpy as np
import pandas as pd

from ncb_common import load_config, log, tables_dir, de_focus_contrasts, GENE_PIPELINES, TX_PIPELINES

cfg = load_config()
TD = tables_dir(cfg)
NUM = {}
SRC = {}
PK = {"STAR-HTSeq": "HTSEQ", "STAR-RSEM": "RSEM", "STAR-Salmon": "STARSAL", "Salmon": "SALMON",
      "FC-unique": "FCU", "FC-fractional": "FCF"}
CK = {"Protein-coding": "PC", "lncRNA": "LNC", "Pseudogene": "PSEUDO", "miRNA": "MIRNA", "snoRNA/scaRNA": "SNO",
      "snRNA": "SNRNA", "misc small RNA": "MISC", "Processed pseudogene": "PPSEUDO",
      "Transcribed pseudogene": "TPSEUDO", "Unprocessed pseudogene": "UPSEUDO", "Mitochondrial": "MT"}
EM = ["STAR-RSEM", "STAR-Salmon", "Salmon"]
FOCUS = cfg.get("focus_contrast")
DEF = de_focus_contrasts(cfg)
DS = list(cfg["datasets"])


def T(name):
    p = TD / name
    if not p.exists():
        log.warning(f"{name} missing")
        return pd.DataFrame()
    return pd.read_csv(p, sep="\t", low_memory=False)


def put(key, value, src, kind="num"):
    if value is None or (isinstance(value, float) and not np.isfinite(value)):
        NUM[key], SRC[key] = "n.a.", src
        return
    if kind == "pct":
        v = f"{value:.1f}"
    elif kind == "pct2":   # small shares: two significant digits, never scientific notation
        v = (f"{value:.1f}" if abs(value) >= 10 else f"{value:.2f}" if abs(value) >= 0.1
             else np.format_float_positional(value, precision=2, fractional=False, trim="-"))
    elif kind == "int":
        v = f"{int(round(value)):,}"
    elif kind == "r":
        v = f"{value:.2f}"
    elif kind == "r3":
        v = f"{value:.3f}"
    elif kind == "fold":
        v = f"{value:.0f}" if value >= 10 else f"{value:.1f}"
    elif kind == "M":
        v = f"{value/1e6:.1f}"
    else:
        v = str(value)
    NUM[key], SRC[key] = v, src


def ccode(c):
    return cfg["contrasts"][c].get("short", c).split(" ")[0]


def main():
    # ---------------- cohorts and sequencing ----------------
    sl = T("T_samples_loaded.tsv")
    star = T("T_star_mapping.tsv")
    if len(star):
        put("N_SAMPLES", star["sid"].nunique(), "T_star_mapping", "int")
        for ds in DS:
            s_ = star[star.dataset == ds]["sample"].astype(str)
            put(f"N_{ds}_DIS", s_.str.startswith("Disease").sum(), "T_star_mapping", "int")
            put(f"N_{ds}_NOR", s_.str.startswith("Normal").sum(), "T_star_mapping", "int")
        for ds in DS:
            s = star[star.dataset == ds]
            put(f"N_{ds}", len(s), "T_star_mapping", "int")
            put(f"READS_{ds}", s["input"].median(), "T_star_mapping (median input pairs, millions)", "M")
            put(f"UNIQ_{ds}", s["pct_unique"].median(), "T_star_mapping", "pct")
            put(f"MULTI_{ds}", s["pct_multi"].median(), "T_star_mapping", "pct")
    fate = T("T_readfate.tsv")
    if len(fate):
        for ds in DS:
            for p in GENE_PIPELINES:
                v = fate[(fate.dataset == ds) & (fate.pipeline == p)]["frac_assigned"].median() * 100
                put(f"ASSIGN_{ds}_{PK[p]}", v, "T_readfate", "pct")
    mito = T("T_mito_share.tsv")
    if len(mito):
        for ds in DS:
            s = mito[mito.dataset == ds]
            put(f"MTPCT_{ds}", s["pct_mt_genome"].median(), "T_mito_share (median over samples and pipelines)", "pct")
            put(f"MTRRNA_{ds}", s["pct_mt_rrna"].median(), "T_mito_share", "pct")
            put(f"NUCDEPTH_{ds}", s["nuclear_assigned"].median(), "T_mito_share (millions)", "M")
            put(f"MTPCT_{ds}_MIN", s["pct_mt_genome"].min(), "T_mito_share", "pct")
            put(f"MTPCT_{ds}_MAX", s["pct_mt_genome"].max(), "T_mito_share", "pct")
    hs = T("T_htseq_special.tsv")
    if len(hs) and "no_feature" in hs:
        hs["dataset"] = hs["sid"].str.split(":").str[0]
        for ds in DS:
            v = hs[hs.dataset == ds]
            put(f"NOFEAT_{ds}", 100 * v["no_feature"].median(), "T_htseq_special", "pct")
            put(f"NOTUNIQ_{ds}", 100 * v["alignment_not_unique"].median(), "T_htseq_special", "pct")
    sd = T("T_strandedness.tsv")
    if len(sd):
        for ds in DS:
            for comp, k in (("nuclear", "NUC"), ("MT", "MT")):
                v = sd[(sd.dataset == ds) & (sd.compartment == comp)]["fraction_reverse"]
                put(f"STRAND_{k}_{ds}", v.median() * 100, "T_strandedness", "pct")
                put(f"STRAND_{k}_{ds}_MIN", v.min() * 100, "T_strandedness", "pct")
        nuc = sd[sd.compartment == "nuclear"]
        put("STRAND_ALL_REVERSE", "yes" if len(nuc) and (nuc.verdict == "reverse").all() else "no", "T_strandedness", "str")
    ri = T("T_salmon_runinfo.tsv")
    if len(ri):
        for ds in DS:
            for p in ("Salmon",):
                s = ri[(ri.dataset == ds) & (ri.pipeline == p)]
                if len(s):
                    put(f"SALMAP_{ds}", s["percent_mapped"].astype(float).median(), "T_salmon_runinfo", "pct")
                    if "fraction_SR" in s:
                        put(f"SALSR_{ds}", s["fraction_SR"].astype(float).median() * 100, "T_salmon_runinfo", "pct")
            s = ri[ri.dataset == ds]
            if "frag_length_mean" in s and len(s):
                put(f"FRAGLEN_{ds}", s["frag_length_mean"].astype(float).median(), "T_salmon_runinfo", "int")

    # ---------------- composition (nuclear shares; cohorts with low mt contamination) ----------------
    comp = T("T_composition.tsv")
    if len(comp):
        col = "fraction_nuclear" if "fraction_nuclear" in comp else "fraction"
        for scope, dss in (("CLEAN", [d for d in DS if d != "GSE202267"]), ("ALL", DS)):
            c = comp[comp.dataset.isin(dss)]
            med = c.groupby(["pipeline", "category"])[col].median().unstack() * 100
            for cat, k in CK.items():
                if cat not in med.columns:
                    continue
                for p in GENE_PIPELINES:
                    if p in med.index:
                        put(f"COMP_{scope}_{k}_{PK[p]}", med.loc[p, cat], f"T_composition {col}", "pct2")
                em = med.reindex(EM)[cat]
                put(f"COMP_{scope}_{k}_EMMIN", em.min(), "T_composition", "pct2")
                put(f"COMP_{scope}_{k}_EMMAX", em.max(), "T_composition", "pct2")
                if "STAR-HTSeq" in med.index and med.loc["STAR-HTSeq", cat] > 0:
                    put(f"COMP_{scope}_{k}_FOLD", em.median() / med.loc["STAR-HTSeq", cat], "EM median / HTSeq", "fold")
                    put(f"COMP_{scope}_{k}_FOLDINV", med.loc["STAR-HTSeq", cat] / em.median() if em.median() > 0 else
                        np.nan, "HTSeq / EM median", "fold")
        g = comp[comp.dataset == "GSE202267"]
        if len(g):
            med = g.groupby(["pipeline", "category"])["fraction"].median().unstack() * 100
            for p in GENE_PIPELINES:
                if p in med.index:
                    for cat, k in (("lncRNA", "LNC"), ("Protein-coding", "PC"), ("Mitochondrial", "MT")):
                        if cat in med.columns:
                            put(f"COMP_TAA_RAW_{k}_{PK[p]}", med.loc[p, cat], "T_composition fraction, GSE202267", "pct2")

    # ---------------- gene detection ----------------
    det = T("T_detect_gene.tsv")
    if len(det):
        d = det.groupby(["contrast", "pipeline", "main_category"])[["detected", "annotated"]].sum().reset_index()
        for cat, k in CK.items():
            s = d[d.main_category == cat]
            if not len(s):
                continue
            put(f"ANN_{k}", s["annotated"].max(), "T_detect_gene", "int")
            for c in cfg["contrasts"]:
                sc = s[s.contrast == c].set_index("pipeline")["detected"]
                if not len(sc):
                    continue
                tag = "FOCUS" if c == FOCUS else ccode(c)
                for p in GENE_PIPELINES:
                    if p in sc.index:
                        put(f"DET_{tag}_{k}_{PK[p]}", sc[p], "T_detect_gene", "int")
                put(f"DET_{tag}_{k}_MIN", sc.min(), "T_detect_gene", "int")
                put(f"DET_{tag}_{k}_MAX", sc.max(), "T_detect_gene", "int")
                put(f"DET_{tag}_{k}_MAXPIPE", sc.idxmax(), "T_detect_gene", "str")
                put(f"DET_{tag}_{k}_MINPIPE", sc.idxmin(), "T_detect_gene", "str")
                put(f"DET_{tag}_{k}_RATIO", sc.max() / sc.min() if sc.min() > 0 else np.nan, "max/min", "fold")
                put(f"DET_{tag}_{k}_SPREADPCT", 100 * (sc.max() - sc.min()) / sc.max() if sc.max() else np.nan,
                    "(max-min)/max", "pct")
    up = T("T_upset_gene.tsv")
    if len(up):
        for cat, k in CK.items():
            s = up[(up.contrast == FOCUS) & (up.main_category == cat)]
            if len(s):
                tot = s.genes.sum()
                allp = s[s.n_pipelines == s.n_pipelines.max()].genes.sum()
                one = s[s.n_pipelines == 1].genes.sum()
                put(f"UPSET_{k}_ANY", tot, "T_upset_gene", "int")
                put(f"UPSET_{k}_ALLPCT", 100 * allp / tot, "T_upset_gene", "pct")
                put(f"UPSET_{k}_ONEPCT", 100 * one / tot, "T_upset_gene", "pct")
                put(f"UPSET_{k}_ONE", one, "T_upset_gene", "int")
    sp = T("T_pipeline_specific_gene.tsv")
    if len(sp):
        s = sp[(sp.contrast == FOCUS) & (sp.kind == "only")]
        for p in GENE_PIPELINES:
            put(f"ONLY_{PK[p]}", (s.pipeline == p).sum(), "T_pipeline_specific_gene", "int")
            ss = s[s.pipeline == p]
            if len(ss):
                put(f"ONLY_{PK[p]}_TOPCAT", ss["category"].value_counts().idxmax(), "T_pipeline_specific_gene", "str")
                put(f"ONLY_{PK[p]}_MONOPCT", 100 * ss["mono_exonic"].mean(), "T_pipeline_specific_gene", "pct")

    # ---------------- transcripts ----------------
    dtx = T("T_detect_tx.tsv")
    if len(dtx):
        s = dtx[dtx.contrast == FOCUS].groupby("pipeline")["detected"].sum()
        for p in TX_PIPELINES:
            if p in s.index:
                put(f"TXDET_{PK[p]}", s[p], "T_detect_tx", "int")
        put("TXANN", dtx[(dtx.contrast == FOCUS) & (dtx.pipeline == s.index[0])]["annotated"].sum(), "T_detect_tx", "int")
    ln = T("T_length_detection.tsv")
    if len(ln):
        s = ln[(ln.contrast == FOCUS) & (ln.set == "all")]
        for p in TX_PIPELINES:
            c = f"pct_detected_{p}"
            if c in s and len(s):
                short = s[s.len_bin.isin(["<100", "100-199", "200-299"])]
                longb = s[s.len_bin.isin(["2-3k", "3-5k", ">5k"])]
                put(f"TXLEN_SHORT_{PK[p]}", (short[c] * short.n).sum() / short.n.sum() if len(short) else np.nan,
                    "T_length_detection <300 nt", "pct")
                put(f"TXLEN_LONG_{PK[p]}", (longb[c] * longb.n).sum() / longb.n.sum() if len(longb) else np.nan,
                    "T_length_detection >2 kb", "pct")
    dom = T("T_iso_dominant.tsv")
    if len(dom):
        for cat, k in (("Protein-coding", "PC"), ("lncRNA", "LNC")):
            s = dom[dom.main_category == cat]
            if len(s):
                put(f"ISO_{k}_MIN", s.pct_all_agree.min(), "T_iso_dominant", "pct")
                put(f"ISO_{k}_MAX", s.pct_all_agree.max(), "T_iso_dominant", "pct")
                f = s[s.contrast == FOCUS]
                if len(f):
                    put(f"ISO_{k}_FOCUS", f.pct_all_agree.iloc[0], "T_iso_dominant", "pct")
                    put(f"ISO_{k}_GENES", f.genes.iloc[0], "T_iso_dominant", "int")
    dbt = T("T_iso_dominant_biotype.tsv")
    if len(dbt):
        s = dbt[(dbt.contrast == FOCUS) & (dbt.main_category == "Protein-coding") &
                (dbt.dominant_tx_category == "Retained intron")]
        for p in TX_PIPELINES:
            v = s[s.pipeline == p]["pct"]
            put(f"ISO_RI_{PK[p]}", v.iloc[0] if len(v) else 0.0, "T_iso_dominant_biotype", "pct")

    # ---------------- why: features, small RNAs, multi-mapping ----------------
    st = T("T_feat_strata.tsv")
    if len(st):
        s = st[(st.contrast == FOCUS) & (st.main_category == "lncRNA")]

        def lv(feat, level):
            v = s[(s.feature == feat) & (s.level == level)]["pct_concordant"]
            return v.iloc[0] if len(v) else np.nan
        put("FEAT_LNC_EXON1", lv("exon_bin", "1"), "T_feat_strata", "pct")
        put("FEAT_LNC_EXON5", lv("exon_bin", ">=5"), "T_feat_strata", "pct")
        put("FEAT_LNC_TX1", lv("tx_bin", "1"), "T_feat_strata", "pct")
        put("FEAT_LNC_TX4", lv("tx_bin", ">=4"), "T_feat_strata", "pct")
        put("FEAT_LNC_EXPRLOW", lv("expr_bin", "<1"), "T_feat_strata", "pct")
        put("FEAT_LNC_EXPRHIGH", lv("expr_bin", ">6"), "T_feat_strata", "pct")
        for ctx, k in (("intergenic", "INTER"), ("antisense", "ANTI"), ("sense-overlapping", "SENSE")):
            put(f"FEAT_LNC_{k}", lv("context", ctx), "T_feat_strata", "pct")
    sc = T("T_smallrna_context.tsv")
    if len(sc):
        s = sc[sc.contrast == FOCUS]
        for cat, k in (("miRNA", "MIRNA"), ("snoRNA/scaRNA", "SNO"), ("snRNA", "SNRNA"), ("misc small RNA", "MISC")):
            for ctx, ck in (("intragenic, same strand", "SAME"), ("intergenic", "NOHOST")):
                r = s[(s.category == cat) & (s.context == ctx)]
                if len(r):
                    for p in GENE_PIPELINES:
                        put(f"SMALL_{k}_{ck}_{PK[p]}", 100 * r[f"detected_{p}"].iloc[0] / r["annotated"].iloc[0],
                            "T_smallrna_context", "pct")
    hc = T("T_smallrna_host_corr.tsv")
    if len(hc):
        s = hc[(hc.contrast == FOCUS) & (hc.pipeline == "STAR-HTSeq")]
        put("HOSTRHO_ALL", s.rho.median(), "T_smallrna_host_corr (HTSeq)", "r")
        put("HOSTRHO_N", s.rho.notna().sum(), "T_smallrna_host_corr", "int")
        put("HOSTRHO_GT05", 100 * (s.rho > 0.5).mean(), "T_smallrna_host_corr", "pct")
        for cat, k in (("miRNA", "MIRNA"), ("snoRNA/scaRNA", "SNO"), ("snRNA", "SNRNA"), ("misc small RNA", "MISC")):
            put(f"HOSTRHO_{k}", s[s.category == cat].rho.median(), "T_smallrna_host_corr", "r")
    mm = T("T_mm_control_composition.tsv")
    if len(mm):
        clean = [d for d in DS if d != "GSE202267"]
        med = mm[mm.dataset.isin(clean)].groupby(["pipeline", "category"])["fraction_nuclear"].median().unstack() * 100
        for r in ("FC-unique", "FC-fractional"):
            for cat, k in CK.items():
                if r in med.index and cat in med.columns:
                    put(f"COMP_CLEAN_{k}_{PK[r]}", med.loc[r, cat], "T_mm_control_composition", "pct2")
        NUM["MM_DONE"] = "yes"
    else:
        NUM["MM_DONE"] = "no"
    vs = T("T_mm_control_vs_htseq.tsv")
    if len(vs):
        put("FCU_HTSEQ_RHO_MIN", vs.spearman.min(), "T_mm_control_vs_htseq", "r3")
        put("FCU_HTSEQ_RATIO", vs.median_ratio.median(), "T_mm_control_vs_htseq", "r")
    mg = T("T_mm_control_gene.tsv.gz")
    if len(mg):
        mg = mg[mg.fractional >= 10]
        for cat, k in CK.items():
            v = mg[mg.category == cat]["multimap_share"]
            if len(v):
                put(f"MMSHARE_{k}", 100 * v.median(), "T_mm_control_gene median per gene", "pct")
                put(f"MMSHARE_{k}_GT50", 100 * (v > 0.5).mean(), "T_mm_control_gene", "pct")
    dmm = T("T_mm_control_detect.tsv")
    if len(dmm):
        s = dmm[dmm.contrast == FOCUS]
        for r in ("FC-unique", "FC-fractional"):
            for cat, k in CK.items():
                v = s[(s.pipeline == r) & (s.main_category == cat)]["detected"]
                if len(v):
                    put(f"DET_FOCUS_{k}_{PK[r]}", v.iloc[0], "T_mm_control_detect", "int")

    # ---------------- agreement ----------------
    cp = T("T_conc_gene_pairs.tsv")
    if len(cp):
        s = cp[cp.contrast == FOCUS]
        for cat, k in CK.items():
            v = s[s.category == cat]
            if len(v):
                put(f"RHO_{k}_MED", v.median_gene_rho.median(), "T_conc_gene_pairs (median over pairs)", "r")
                put(f"RHO_{k}_MIN", v.median_gene_rho.min(), "T_conc_gene_pairs", "r")
                put(f"RHO_{k}_MAX", v.median_gene_rho.max(), "T_conc_gene_pairs", "r")
                put(f"LT07_{k}_MED", v["pct_gene_rho_lt0.7"].median(), "T_conc_gene_pairs", "pct")
                put(f"LT07_{k}_MAX", v["pct_gene_rho_lt0.7"].max(), "T_conc_gene_pairs", "pct")
                put(f"FOLD2_{k}_MED", v.pct_gt2fold.median(), "T_conc_gene_pairs", "pct")
                put(f"FOLD2_{k}_MAX", v.pct_gt2fold.max(), "T_conc_gene_pairs", "pct")
                em = v[v.pipe_a.isin(EM) & v.pipe_b.isin(EM)]
                ht = v[(v.pipe_a == "STAR-HTSeq")]
                put(f"FOLD2_{k}_EMPAIRS", em.pct_gt2fold.median() if len(em) else np.nan, "EM-EM pairs", "pct")
                put(f"FOLD2_{k}_HTPAIRS", ht.pct_gt2fold.median() if len(ht) else np.nan, "HTSeq-EM pairs", "pct")
        tp = T("T_conc_tx_pairs.tsv")
        if len(tp):
            s = tp[tp.contrast == FOCUS]
            for cat, k in (("Protein-coding", "PC"), ("lncRNA", "LNC"), ("Retained intron", "RI")):
                v = s[s.category == cat]
                if len(v):
                    put(f"TXRHO_{k}_MED", v.median_gene_rho.median(), "T_conc_tx_pairs", "r")
                    put(f"TXLT07_{k}_MED", v["pct_gene_rho_lt0.7"].median(), "T_conc_tx_pairs", "pct")

    # ---------------- differential expression ----------------
    dc = T("T_de_counts.tsv")
    if len(dc):
        for c in cfg["contrasts"]:
            s = dc[dc.contrast == c]
            if not len(s):
                continue
            tag = ccode(c)
            tot = (s.up + s.down).groupby(s.pipeline).sum()
            put(f"DE_{tag}_ALL_MIN", tot.min(), "T_de_counts", "int")
            put(f"DE_{tag}_ALL_MAX", tot.max(), "T_de_counts", "int")
            for cat, k in CK.items():
                v = s[s.main_category == cat]
                if len(v):
                    n = (v.up + v.down).groupby(v.pipeline).sum()
                    put(f"DE_{tag}_{k}_MIN", n.min(), "T_de_counts", "int")
                    put(f"DE_{tag}_{k}_MAX", n.max(), "T_de_counts", "int")
                    for p in GENE_PIPELINES:
                        if p in n.index:
                            put(f"DE_{tag}_{k}_{PK[p]}", n[p], "T_de_counts", "int")
            nc = s[~s.main_category.isin(["Protein-coding", "Mitochondrial", "Other"])]
            n = (nc.up + nc.down).groupby(nc.pipeline).sum()
            put(f"DE_{tag}_NC_MIN", n.min(), "T_de_counts", "int")
            put(f"DE_{tag}_NC_MAX", n.max(), "T_de_counts", "int")
    jac = T("T_de_jaccard.tsv")
    if len(jac):
        for cls, k in (("Protein-coding", "PC"), ("lncRNA", "LNC"), ("Pseudogene", "PSEUDO"), ("Small RNA", "SMALL"),
                       ("All", "ALL")):
            v = jac[jac.rna_class == cls]["jaccard"].dropna()
            put(f"JAC_{k}_MED", v.median(), "T_de_jaccard (all pairs, all contrasts)", "r")
            put(f"JAC_{k}_MIN", v.min(), "T_de_jaccard", "r")
            put(f"JAC_{k}_MAX", v.max(), "T_de_jaccard", "r")
            for c in DEF:
                vv = jac[(jac.rna_class == cls) & (jac.contrast == c)]["jaccard"].dropna()
                put(f"JAC_{k}_{ccode(c)}_MED", vv.median(), "T_de_jaccard", "r")
            ht = jac[(jac.rna_class == cls) & (jac.pipe_a == "STAR-HTSeq")]["jaccard"].dropna()
            em = jac[(jac.rna_class == cls) & jac.pipe_a.isin(EM) & jac.pipe_b.isin(EM)]["jaccard"].dropna()
            put(f"JAC_{k}_HTPAIRS", ht.median(), "HTSeq vs EM pairs", "r")
            put(f"JAC_{k}_EMPAIRS", em.median(), "EM vs EM pairs", "r")
    lfc = T("T_de_lfc_corr.tsv")
    if len(lfc):
        for cls, k in (("Protein-coding", "PC"), ("lncRNA", "LNC"), ("Small RNA", "SMALL")):
            put(f"LFCRHO_{k}_MED", lfc[lfc.rna_class == cls].spearman.median(), "T_de_lfc_corr", "r")
    cat = T("T_de_cat.tsv")
    if len(cat) and DEF:
        for cls, k in (("Protein-coding", "PC"), ("lncRNA", "LNC")):
            for kk in (50, 100):
                v = cat[(cat.contrast == DEF[0]) & (cat.rna_class == cls) & (cat.k == kk)]["concordance"]
                put(f"CAT{kk}_{k}_MED", 100 * v.median() if len(v) else np.nan, "T_de_cat", "pct")
    fp = T("T_null_fp.tsv")
    if len(fp):
        put("NULL_SPLITS", fp["split"].nunique(), "T_null_fp", "int")
        tot = fp.groupby(["pipeline", "split"])["padj_lt"].sum().groupby("pipeline")
        mean, mx = tot.mean(), tot.max()
        for p in GENE_PIPELINES:
            if p in mean.index:
                put(f"NULL_{PK[p]}_MEAN", mean[p], "T_null_fp (genes with padj<0.05 per split)", "r")
                put(f"NULL_{PK[p]}_MAX", mx[p], "T_null_fp", "int")
        put("NULL_MOST_PIPE", mean.idxmax(), "T_null_fp", "str")
        put("NULL_FEWEST_PIPE", mean.idxmin(), "T_null_fp", "str")
        z = fp.groupby(["pipeline", "split"])["padj_lt"].sum()
        put("NULL_PCT_SPLITS_ZERO", 100 * (z == 0).mean(), "T_null_fp", "pct")
        de = fp.groupby(["pipeline", "split"])["de_call"].sum()
        put("NULL_DECALL_MAX", de.max(), "T_null_fp", "int")
        nc = fp[fp.main_category != "Protein-coding"].groupby(["pipeline", "split"])["padj_lt"].sum()
        allfp = fp.groupby(["pipeline", "split"])["padj_lt"].sum()
        put("NULL_NC_SHARE", 100 * nc.sum() / allfp.sum() if allfp.sum() else np.nan, "T_null_fp", "pct")
        tested = fp[fp.split == 0].groupby("main_category")["tested"].mean()
        put("NULL_NC_TESTED_SHARE", 100 * tested.drop("Protein-coding", errors="ignore").sum() / tested.sum(),
            "T_null_fp", "pct")
    cvg = T("T_precision_cv_genes.tsv.gz")
    if len(cvg):
        w = cvg.pivot_table(index="gene_id", columns="pipeline", values="cv")
        best = w.idxmin(axis=1).value_counts(normalize=True) * 100
        for p in GENE_PIPELINES:
            put(f"CVBEST_{PK[p]}", best.get(p, 0.0), "T_precision_cv_genes", "pct")
        put("CVBEST_PIPE", best.idxmax(), "T_precision_cv_genes", "str")
        put("CV_GENES", len(w), "T_precision_cv_genes", "int")
        med = cvg.groupby(["pipeline", "main_category"])["cv"].median()
        for p in GENE_PIPELINES:
            for cat, k in (("Protein-coding", "PC"), ("lncRNA", "LNC")):
                if (p, cat) in med.index:
                    put(f"CV_{k}_{PK[p]}", med[(p, cat)], "T_precision_cv_genes median CV", "r")
    rp = T("T_de_replication.tsv")
    if len(rp):
        for cls, k in (("Protein-coding", "PC"), ("lncRNA", "LNC")):
            s = rp[rp.rna_class == cls]
            put(f"REP_{k}_MED", s.pct_replicated_of_de.median(), "T_de_replication (all pairs; shared reference)", "pct")
            for p in GENE_PIPELINES:
                v = s[s.pipeline == p].pct_replicated_of_de
                put(f"REP_{k}_{PK[p]}", v.median() if len(v) else np.nan, "T_de_replication", "pct")

    # ---------------- literature panel and candidates ----------------
    vp = T("T_vascular_panel.tsv")
    if len(vp):
        put("PANEL_N", vp.gene_name.nunique(), "T_vascular_panel", "int")
        miss = T("T_vascular_panel_missing.tsv")
        put("PANEL_MISSING", ", ".join(miss.gene_name) if len(miss) else "none", "T_vascular_panel_missing", "str")
        put("PANEL_MISSING_N", len(miss), "T_vascular_panel_missing", "int")
        dall = vp.groupby("gene_name")["detected"].all()
        put("PANEL_DET_ALL", dall.sum(), "T_vascular_panel", "int")
        put("PANEL_DET_NONE", (~vp.groupby("gene_name")["detected"].any()).sum(), "T_vascular_panel", "int")
        disc = []
        for (c, g), s in vp.groupby(["contrast", "gene_name"]):
            if s.de.astype(bool).any() and not s.de.astype(bool).all():
                disc.append((c, g, ",".join(PK[p] for p in s[s.de.astype(bool)].pipeline)))
        dg = sorted({g for _, g, _ in disc})
        put("PANEL_DE_DISCORDANT_N", len(dg), "T_vascular_panel", "int")
        put("PANEL_DE_DISCORDANT", ", ".join(f"*{g}*" for g in dg) if dg else "none", "T_vascular_panel", "str")
        detdisc = sorted({g for (c, g), s in vp.groupby(["contrast", "gene_name"])
                          if s.detected.astype(bool).any() and not s.detected.astype(bool).all()})
        put("PANEL_DET_DISCORDANT", ", ".join(f"*{g}*" for g in detdisc) if detdisc else "none", "T_vascular_panel", "str")
        put("PANEL_DET_DISCORDANT_N", len(detdisc), "T_vascular_panel", "int")
        ded = sorted({g for g, s in vp.groupby("gene_name") if s.de.astype(bool).all()})
        put("PANEL_DE_ALLPIPES_ANYC", ", ".join(f"*{g}*" for g in sorted(
            {g for (c, g), s in vp.groupby(["contrast", "gene_name"]) if s.de.astype(bool).all()})) or "none",
            "T_vascular_panel", "str")
    cand = T("T_candidates_ncRNA.tsv")
    if len(cand):
        put("CAND_N", cand.gene_id.nunique(), "T_candidates_ncRNA", "int")
        put("CAND_ALL4", (cand.n_pipelines == 4).sum(), "T_candidates_ncRNA", "int")
        put("CAND_ONE", (cand.n_pipelines == 1).sum(), "T_candidates_ncRNA", "int")
        put("CAND_ALL4_PCT", 100 * (cand.n_pipelines == 4).mean(), "T_candidates_ncRNA", "pct")
        top = cand[cand.n_pipelines == 4].head(8)
        put("CAND_EXAMPLES", ", ".join(f"*{n}*" for n in top.gene_name.fillna(top.gene_id)) or "none",
            "T_candidates_ncRNA", "str")
        for cat, k in (("lncRNA", "LNC"),):
            put(f"CAND_{k}", (cand.category == cat).sum(), "T_candidates_ncRNA", "int")
        one = cand[cand.n_pipelines == 1]
        if len(one):
            put("CAND_ONE_TOPPIPE", one.pipelines.value_counts().idxmax(), "T_candidates_ncRNA", "str")

    # ---------------- annotation ----------------
    an = T("T_annotation_summary_genes.tsv")
    if len(an):
        a = an.set_index("category")
        for cat, k in CK.items():
            if cat in a.index:
                put(f"GTF_{k}_N", a.loc[cat, "genes"], "T_annotation_summary_genes", "int")
                put(f"GTF_{k}_LEN", a.loc[cat, "median_union_exonic_length"], "T_annotation_summary_genes", "int")
                put(f"GTF_{k}_MONO", a.loc[cat, "pct_mono_exonic"], "T_annotation_summary_genes", "pct")
        put("GTF_GENES", a["genes"].sum(), "T_annotation_summary_genes", "int")
        put("GTF_PSEUDO_N", a.reindex(["Processed pseudogene", "Unprocessed pseudogene", "Transcribed pseudogene"])
            ["genes"].sum(), "T_annotation_summary_genes", "int")
        put("GTF_SMALL_N", a.reindex(["miRNA", "snoRNA/scaRNA", "snRNA", "misc small RNA"])["genes"].sum(),
            "T_annotation_summary_genes", "int")
    ctx = T("T_annotation_context.tsv")
    if len(ctx):
        sm = ctx[ctx.category.isin(["miRNA", "snoRNA/scaRNA", "snRNA", "misc small RNA"])]
        put("GTF_SMALL_SAMEHOST_PCT", 100 * sm[sm.context == "intragenic, same strand"].genes.sum() / sm.genes.sum(),
            "T_annotation_context", "pct")
        put("GTF_MIRNA_SAMEHOST_PCT", 100 * sm[(sm.category == "miRNA") & (sm.context == "intragenic, same strand")]
            .genes.sum() / sm[sm.category == "miRNA"].genes.sum(), "T_annotation_context", "pct")

    # ---------------- software versions ----------------
    import glob
    import os
    import re
    import yaml
    from ncb_common import outdir
    vt = outdir(cfg, "logs") / "versions.txt"
    if vt.exists():
        txt = vt.read_text()
        for k, pat in (("PYTHON", r"python (\S+)"), ("PANDAS", r"pandas (\S+)"), ("PYDESEQ2", r"pydeseq2 (\S+)"),
                       ("HTSEQ", r"htseq (\S+)"), ("FC", r"featurecounts v?(\S+)")):
            m = re.search(pat, txt)
            if m:
                put(f"VER_{k}", m.group(1), "logs/versions.txt", "str")
    tools = {}
    for ds, d in cfg["datasets"].items():
        for root in [os.path.dirname(x.rstrip("/")) for x in d.get("star_logs", [])]:
            res = os.path.dirname(root)
            for f in glob.glob(os.path.join(res, "pipeline_info", "*versions*.yml")):
                try:
                    y = yaml.safe_load(open(f))
                except Exception:  # noqa: BLE001
                    continue

                def walk(o):
                    if isinstance(o, dict):
                        for k2, v2 in o.items():
                            if isinstance(v2, (dict, list)):
                                walk(v2)
                            else:
                                tools.setdefault(str(k2).lower(), set()).add(str(v2))
                walk(y)
    for k, names in (("STAR", ["star"]), ("SALMON", ["salmon"]), ("RSEM", ["rsem"]), ("SAMTOOLS", ["samtools"]),
                     ("NFCORE", ["nf-core/rnaseq"])):
        v = set().union(*[tools.get(n, set()) for n in names])
        if v:
            put(f"VER_{k}", " / ".join(sorted(v)), "nf-core pipeline_info versions.yml", "str")

    put("FOCUS_CODE", ccode(FOCUS), "config", "str")
    put("NULL_SET", "; ".join(f"{a} {b}" for a, b in cfg.get("null_sets", [])), "config", "str")
    put("DETECT_MIN", cfg["detect_min_count"], "config", "int")
    out = pd.DataFrame({"key": list(NUM), "value": list(NUM.values()), "source": [SRC.get(k, "") for k in NUM]})
    out.to_csv(TD / "manuscript_numbers.tsv", sep="\t", index=False)
    na = out[out.value == "n.a."]
    log.info(f"{len(out)} numbers written to {TD/'manuscript_numbers.tsv'}; {len(na)} not available")
    if len(na):
        log.info("not available: " + ", ".join(na.key.head(40)) + (" ..." if len(na) > 40 else ""))


if __name__ == "__main__":
    main()
