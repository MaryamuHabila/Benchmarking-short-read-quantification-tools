#!/usr/bin/env python3
"""12 - Main and supporting figures, graphical abstract.

Reads only tables/ and cache/ written by scripts 00d-11; re-run alone to restyle.
Every figure is 7.0 in (178 mm) wide and at most 8.75 in high: one file set that meets the
PLOS (Computational Biology, ONE) and NAR Genomics and Bioinformatics limits. Each figure is
written as TIFF (300 dpi, LZW, RGB), PDF (vector) and PNG (preview). Arial, text 5.5-8 pt.

Fig1  Design, library quality and where the assigned fragments go
Fig2  Gene-level detection by RNA class (4 pipelines, 4 contrasts)
Fig3  Transcript-level detection, length dependence, dominant isoform (3 pipelines)
Fig4  Why the pipelines disagree: lncRNA features, small RNAs and host genes, multi-mapping control
Fig5  Quantitative agreement between pipelines by RNA class
Fig6  Consequences for differential expression: DE calls, overlap, top-rank agreement,
      false discoveries in mock comparisons, precision
Fig7  Literature vascular ncRNAs and candidate disease ncRNAs across pipelines
S1-S8 supporting figures; GA graphical abstract (NAR Genomics and Bioinformatics, 5:2)
"""
import math
import textwrap

import numpy as np
import pandas as pd

from ncb_common import (load_config, log, tables_dir, figs_dir, set_style, save_plos, panel_letter,
                        pipe_handles, fmt_k, de_focus_contrasts, PIPE_COLOURS, PIPE_MARKERS, PIPE_SHORT,
                        GENE_PIPELINES, TX_PIPELINES, MAIN_CATEGORIES, CAT_COLOURS, TX_CATEGORY_ORDER,
                        TX_CAT_COLOURS, CATEGORY_ORDER, PLOS_FULL_W)

set_style()
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.gridspec import GridSpec, GridSpecFromSubplotSpec  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch  # noqa: E402
from matplotlib.ticker import FuncFormatter  # noqa: E402

cfg = load_config()
TD = tables_dir(cfg)
FD = figs_dir(cfg)
W = PLOS_FULL_W
CONTRASTS = list(cfg["contrasts"])
FOCUS = cfg.get("focus_contrast", CONTRASTS[0])
DEFOCUS = de_focus_contrasts(cfg)
CSHORT = {c: cfg["contrasts"][c].get("short", c) for c in CONTRASTS}
CCODE = {c: CSHORT[c].split(" ")[0] for c in CONTRASTS}
DATASETS = list(cfg["datasets"])
GREY = "#6E6E6E"
SMALL_CATS = ["miRNA", "snoRNA/scaRNA", "snRNA", "misc small RNA"]
FC_COLOURS = {"FC-unique": "#7F7F7F", "FC-fractional": "#CC79A7"}
FC_MARKERS = {"FC-unique": "s", "FC-fractional": "P"}
CAT_SHORT = {"Protein-coding": "Protein-coding", "snoRNA/scaRNA": "snoRNA", "misc small RNA": "misc small",
             "Processed pseudogene": "Proc. pseudogene", "Unprocessed pseudogene": "Unproc. pseudogene",
             "Transcribed pseudogene": "Transcr. pseudogene"}


def T(name):
    p = TD / name
    if not p.exists():
        log.warning(f"missing {p.name}; dependent panels left empty")
        return pd.DataFrame()
    try:
        return pd.read_csv(p, sep="\t", low_memory=False)
    except pd.errors.EmptyDataError:
        log.warning(f"{p.name} is empty; dependent values left out")
        return pd.DataFrame()


def mm_available():
    """True when the featureCounts multi-mapping control (00c + 05b) produced tables."""
    p = TD / "T_mm_control_composition.tsv"
    return p.exists() and p.stat().st_size > 1


def contrasts_in(df, col="contrast"):
    return [c for c in CONTRASTS if len(df) and col in df and c in set(df[col])]


def empty(ax, msg="not available"):
    ax.text(0.5, 0.5, msg, ha="center", va="center", color=GREY, fontsize=6.5, transform=ax.transAxes)
    ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(False)


def dodge(n, width=0.7):
    return np.array([0.0]) if n == 1 else np.linspace(-width / 2, width / 2, n)


def jitter(n, seed, w=0.04):
    return np.random.default_rng(seed).uniform(-w, w, n)


def short_sid(s):
    ds, smp = s.split(":")
    return ds.replace("GSE", "")[-3:] + ":" + smp.replace("Disease", "D").replace("Normal", "N")


def save(fig, name):
    save_plos(fig, FD / name)
    plt.close(fig)


# =====================================================================================
# Fig 1 - design, library quality, composition
# =====================================================================================

def draw_schematic(ax):
    ax.set_xlim(0, 100); ax.set_ylim(1.5, 33); ax.axis("off")

    def box(x, y, w, h, text, fc="#F2F2F2", ec="#B0B0B0", fs=6.3, bold=False):
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.25,rounding_size=0.8", fc=fc, ec=ec, lw=0.6))
        ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=fs,
                fontweight="bold" if bold else "normal", linespacing=1.15)

    def arrow(x0, y0, x1, y1):
        ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>", mutation_scale=6, lw=0.6,
                                     color="#808080", shrinkA=0, shrinkB=0))
    ax.text(10, 31.2, "Human ascending aorta\nrRNA-depleted, stranded PE", ha="center", va="center", fontsize=6.5,
            fontweight="bold")
    labs = ["GSE147026\nacute AD 4 · donor 4", "GSE153434\ntype A AD 10", "GSE202267\nTAA 4"]
    for y, l in zip([22.0, 15.0, 8.0], labs):
        box(0.5, y, 19, 5.2, l, fs=6.0)
    arrow(20, 17.6, 25.5, 17.6)
    box(26, 12.0, 12, 11.4, "nf-core/rnaseq\n3.22.2\nEnsembl 115\nGRCh38", fs=6.0)
    py = {"STAR-HTSeq": 24.5, "STAR-RSEM": 17.7, "STAR-Salmon": 10.9, "Salmon": 4.1}
    desc = {"STAR-HTSeq": "genome alignment → union counting\n(unique fragments only)",
            "STAR-RSEM": "genome alignment → transcriptome\nprojection → RSEM EM",
            "STAR-Salmon": "same projected alignments\n→ Salmon EM",
            "Salmon": "selective alignment to transcriptome\n(genome decoys) → Salmon EM"}
    for p, y in py.items():
        arrow(38.5, 17.6, 41.5, y + 2.2)
        box(42, y, 33, 4.4, f"{p}: {desc[p]}", fc=PIPE_COLOURS[p] + "33", ec=PIPE_COLOURS[p], fs=5.6)
    box(79.5, 17.0, 20, 11.4, "Gene level, 4 pipelines\ndetection · agreement\nDE · mock DE · precision"
        + ("\n+ featureCounts\nmulti-mapping control" if mm_available() else ""), fs=5.7)
    box(79.5, 3.0, 20, 10.6, "Transcript level\n3 pipelines\ndetection · length\ndominant isoform", fs=5.7)
    for p, y in py.items():
        arrow(75.2, y + 2.2, 79.3, 22.5)
        if p != "STAR-HTSeq":
            arrow(75.2, y + 2.2, 79.3, 8.3)
    ax.text(50, 0.6, "Controls for every contrast: GSE147026 donor aortas.  C1 acute AD (same study) · "
                     "C2 type A AD (cross-study) · C3 TAA (cross-study)",
            ha="center", va="center", fontsize=5.6, color=GREY)


def fig1():
    fate, comp, star, mito = T("T_readfate.tsv"), T("T_composition.tsv"), T("T_star_mapping.tsv"), T("T_mito_share.tsv")
    fig = plt.figure(figsize=(W, 7.2))
    gs = GridSpec(3, 3, figure=fig, height_ratios=[0.8, 1.0, 1.15], hspace=0.55, wspace=0.55)
    ax = fig.add_subplot(gs[0, :])
    draw_schematic(ax)
    panel_letter(ax, "A", dx=-0.03, dy=0.97)
    dss = [d for d in DATASETS]
    dlab = [cfg["datasets"][d].get("short", d) for d in dss]
    # B: STAR alignment
    ax = fig.add_subplot(gs[1, 0])
    if len(star):
        for j, ds in enumerate(dss):
            s = star[star.dataset == ds]
            for k, (col, c, mk) in enumerate((("pct_unique", "#4D4D4D", "o"), ("pct_multi", "#B0B0B0", "o"))):
                v = s[col].dropna()
                x = j + (-0.15 if k == 0 else 0.15)
                ax.scatter(x + jitter(len(v), 10 + k), v, s=7, color=c, lw=0, zorder=3)
                if len(v):
                    ax.plot([x - 0.1, x + 0.1], [v.median()] * 2, color="black", lw=0.9)
        ax.set_xticks(range(len(dss))); ax.set_xticklabels(dlab, rotation=25, ha="right")
        ax.set_ylabel("Input read pairs (%)")
        ax.set_title("STAR alignment")
        ax.set_ylim(0, 100)
        ax.legend(handles=[Line2D([0], [0], marker="o", color="none", markerfacecolor=c, markeredgecolor="none",
                                  markersize=4, label=l) for c, l in (("#4D4D4D", "unique"), ("#B0B0B0", "multi-mapped"))],
                  loc="center right", fontsize=5.8)
    else:
        empty(ax)
    panel_letter(ax, "B", dx=-0.38)
    # C: fragments assigned to genes
    ax = fig.add_subplot(gs[1, 1])
    if len(fate):
        for i, p in enumerate(GENE_PIPELINES):
            for j, ds in enumerate(dss):
                v = fate[(fate.pipeline == p) & (fate.dataset == ds)]["frac_assigned"].dropna() * 100
                x = j + dodge(4, 0.62)[i]
                ax.scatter(x + jitter(len(v), 1), v, s=6, color=PIPE_COLOURS[p], marker=PIPE_MARKERS[p], lw=0, zorder=3)
                if len(v):
                    ax.plot([x - 0.07, x + 0.07], [v.median()] * 2, color="black", lw=0.8, zorder=4)
        ax.set_xticks(range(len(dss))); ax.set_xticklabels(dlab, rotation=25, ha="right")
        ax.set_ylabel("Input fragments assigned\nto genes (%)")
        ax.set_title("Fragments assigned to genes")
        ax.set_ylim(0, 100)
    else:
        empty(ax)
    panel_letter(ax, "C", dx=-0.38)
    # D: mitochondrial share
    ax = fig.add_subplot(gs[1, 2])
    if len(mito):
        for i, p in enumerate(GENE_PIPELINES):
            for j, ds in enumerate(dss):
                v = mito[(mito.pipeline == p) & (mito.dataset == ds)]["pct_mt_genome"].dropna()
                x = j + dodge(4, 0.62)[i]
                ax.scatter(x + jitter(len(v), 2), v, s=6, color=PIPE_COLOURS[p], marker=PIPE_MARKERS[p], lw=0, zorder=3)
        ax.set_xticks(range(len(dss))); ax.set_xticklabels(dlab, rotation=25, ha="right")
        ax.set_ylabel("Assigned fragments from the\nmitochondrial genome (%)")
        ax.set_title("Mitochondrial share")
        ax.set_ylim(-3, 100)
    else:
        empty(ax)
    panel_letter(ax, "D", dx=-0.38)
    # E: nuclear composition per dataset
    gE = GridSpecFromSubplotSpec(1, len(dss), subplot_spec=gs[2, :], wspace=0.12)
    if len(comp):
        col = "fraction_nuclear" if "fraction_nuclear" in comp else "fraction"
        cats = [c for c in CATEGORY_ORDER if c in set(comp.category) and c not in ("Other", "Mitochondrial")]
        for k, ds in enumerate(dss):
            ax = fig.add_subplot(gE[k])
            med = comp[comp.dataset == ds].groupby(["pipeline", "category"])[col].median().unstack() * 100
            for i, p in enumerate(GENE_PIPELINES):
                if p not in med.index:
                    continue
                y = np.arange(len(cats)) + dodge(4, 0.6)[i]
                v = med.loc[p].reindex(cats).to_numpy()
                ax.scatter(np.where(v > 0, v, np.nan), y, color=PIPE_COLOURS[p], marker=PIPE_MARKERS[p], s=10, lw=0, zorder=3)
                z = ~(v > 0)
                ax.scatter(np.full(z.sum(), 1e-5), y[z], facecolors="none", edgecolors=PIPE_COLOURS[p],
                           marker=PIPE_MARKERS[p], s=8, lw=0.5)
            ax.set_xscale("log"); ax.set_xlim(5e-6, 200)
            ax.set_xticks([1e-5, 1e-3, 1e-1, 10]); ax.set_xticklabels(["0", "0.001", "0.1", "10"])
            ax.minorticks_off()
            ax.set_yticks(range(len(cats)))
            ax.set_yticklabels([CAT_SHORT.get(c, c) for c in cats] if k == 0 else [])
            ax.invert_yaxis()
            for yy in np.arange(len(cats) - 1) + 0.5:
                ax.axhline(yy, color="#EEEEEE", lw=0.5, zorder=0)
            ax.set_title(cfg["datasets"][ds].get("short", ds), fontsize=7)
            if k == 1:
                ax.set_xlabel("Share of nuclear assigned fragments (%, median of samples; open symbol = 0)")
            if k == 0:
                panel_letter(ax, "E", dx=-0.75, dy=1.05)
        fig.legend(handles=pipe_handles(), loc="lower center", ncol=4, bbox_to_anchor=(0.5, -0.01), fontsize=6.5)
    save(fig, "Fig1")


# =====================================================================================
# Fig 2 - gene detection
# =====================================================================================

def fig2():
    det, cur, up = T("T_detect_gene.tsv"), T("T_detect_gene_curve.tsv"), T("T_upset_gene.tsv")
    fig = plt.figure(figsize=(W, 7.3))
    gs = GridSpec(3, 1, figure=fig, height_ratios=[1.0, 0.95, 1.25], hspace=0.62)
    cs = contrasts_in(det)
    gA = GridSpecFromSubplotSpec(1, len(MAIN_CATEGORIES), subplot_spec=gs[0], wspace=0.62)
    if len(det):
        d = det.groupby(["contrast", "pipeline", "main_category"])[["detected", "annotated"]].sum().reset_index()
        for k, mcat in enumerate(MAIN_CATEGORIES):
            ax = fig.add_subplot(gA[k])
            sub = d[d.main_category == mcat]
            ann = sub["annotated"].max() if len(sub) else 0
            for j, c in enumerate(cs):
                for i, p in enumerate(GENE_PIPELINES):
                    v = sub[(sub.contrast == c) & (sub.pipeline == p)]["detected"]
                    if len(v):
                        ax.scatter(j + dodge(4, 0.6)[i], v.iloc[0], color=PIPE_COLOURS[p], marker=PIPE_MARKERS[p],
                                   s=9, lw=0, zorder=3)
            ax.set_xticks(range(len(cs))); ax.set_xticklabels([CCODE[c] for c in cs], fontsize=6)
            ax.set_xlim(-0.6, len(cs) - 0.4)
            ttl = {"Protein-coding": "Protein-\ncoding", "snoRNA/scaRNA": "snoRNA/\nscaRNA",
                   "misc small RNA": "misc small\nRNA"}.get(mcat, mcat + "\n")
            ax.set_title(f"{ttl}\n(n={fmt_k(ann)})", fontsize=6.5)
            ax.yaxis.set_major_formatter(FuncFormatter(fmt_k))
            ax.tick_params(axis="y", labelsize=6)
            ax.margins(y=0.2)
            if k == 0:
                ax.set_ylabel("Genes detected")
                panel_letter(ax, "A", dx=-1.1, dy=1.25)
        fig.legend(handles=pipe_handles(), loc="upper center", ncol=4, bbox_to_anchor=(0.5, 1.0), fontsize=6.5)
    gB = GridSpecFromSubplotSpec(1, 4, subplot_spec=gs[1], wspace=0.5)
    show = ["lncRNA", "Pseudogene", "snRNA", "misc small RNA"]
    if len(cur):
        c = FOCUS if FOCUS in set(cur.contrast) else cur.contrast.iloc[0]
        cc = cur[cur.contrast == c].groupby(["pipeline", "threshold", "main_category"])["detected"].sum().reset_index()
        for k, mcat in enumerate(show):
            ax = fig.add_subplot(gB[k])
            for p in GENE_PIPELINES:
                s = cc[(cc.pipeline == p) & (cc.main_category == mcat)].sort_values("threshold")
                if len(s):
                    ax.plot(s.threshold, s.detected, color=PIPE_COLOURS[p], marker=PIPE_MARKERS[p], ms=2.5, lw=0.8)
            ax.set_xscale("log"); ax.set_xticks([1, 10, 100]); ax.set_xticklabels(["1", "10", "100"]); ax.minorticks_off()
            ax.set_title(mcat + (f" ({CCODE[c]})" if k == 0 else ""), fontsize=7)
            ax.yaxis.set_major_formatter(FuncFormatter(fmt_k))
            ax.axvline(cfg["detect_min_count"], color="#BBBBBB", lw=0.5, ls="--", zorder=0)
            ax.set_xlabel("Minimum reads")
            if k == 0:
                ax.set_ylabel("Genes detected")
                panel_letter(ax, "B", dx=-0.5, dy=1.12)
    gC = GridSpecFromSubplotSpec(1, 2, subplot_spec=gs[2], wspace=0.55)
    for k, mcat in enumerate(["lncRNA", "Pseudogene"]):
        sub = up[(up.contrast == FOCUS) & (up.main_category == mcat)] if len(up) else up
        g2 = GridSpecFromSubplotSpec(2, 1, subplot_spec=gC[k], height_ratios=[1.5, 1], hspace=0.05)
        axb = fig.add_subplot(g2[0]); axm = fig.add_subplot(g2[1], sharex=axb)
        if not len(sub):
            empty(axb); empty(axm); continue
        sub = sub.sort_values("genes", ascending=False).head(10)
        pipes = [p for p in GENE_PIPELINES if any(p in x.split("|") for x in sub.combination)]
        x = np.arange(len(sub))
        cols = ["black" if n == len(pipes) else (PIPE_COLOURS[c] if n == 1 else "#9E9E9E")
                for c, n in zip(sub.combination, sub.n_pipelines)]
        axb.bar(x, sub.genes, color=cols, width=0.65)
        for xi, v in zip(x, sub.genes):
            axb.text(xi, v, fmt_k(v), ha="center", va="bottom", fontsize=5.5)
        axb.set_ylabel(f"{mcat} genes")
        axb.tick_params(axis="x", bottom=False, labelbottom=False)
        axb.margins(y=0.2)
        axb.set_title(f"{mcat} genes by pipeline combination ({CCODE[FOCUS]})", fontsize=7)
        for j, p in enumerate(pipes):
            for xi, comb in zip(x, sub.combination):
                axm.scatter(xi, j, s=14, color=PIPE_COLOURS[p] if p in comb.split("|") else "#E0E0E0", zorder=3, lw=0)
            axm.axhline(j, color="#F2F2F2", lw=3, zorder=0)
        for xi, comb in zip(x, sub.combination):
            ys = [j for j, p in enumerate(pipes) if p in comb.split("|")]
            if len(ys) > 1:
                axm.plot([xi, xi], [min(ys), max(ys)], color="#555555", lw=0.8, zorder=2)
        axm.set_yticks(range(len(pipes))); axm.set_yticklabels([PIPE_SHORT[p] for p in pipes], fontsize=6)
        axm.invert_yaxis(); axm.set_xticks([])
        for s_ in ("left", "bottom"):
            axm.spines[s_].set_visible(False)
        axm.tick_params(axis="y", left=False)
        panel_letter(axb, "C" if k == 0 else "D", dx=-0.25)
    save(fig, "Fig2")


# =====================================================================================
# Fig 3 - transcripts
# =====================================================================================

def fig3():
    det, ln, ef = T("T_detect_tx.tsv"), T("T_length_detection.tsv"), T("T_efflen_ratio.tsv")
    dom, dbt = T("T_iso_dominant.tsv"), T("T_iso_dominant_biotype.tsv")
    fig = plt.figure(figsize=(W, 5.8))
    gs = GridSpec(2, 3, figure=fig, hspace=0.75, wspace=0.8, width_ratios=[1.35, 1, 1])
    ax = fig.add_subplot(gs[0, 0])
    if len(det):
        d = det[det.contrast == FOCUS].groupby(["pipeline", "tx_category"])["detected"].sum().unstack()
        cats = [c for c in TX_CATEGORY_ORDER if c in d.columns]
        y = np.arange(len(cats))
        for i, p in enumerate(TX_PIPELINES):
            if p in d.index:
                ax.barh(y + dodge(3, 0.56)[i], d.loc[p, cats], height=0.22, color=PIPE_COLOURS[p], label=p)
        ax.set_yticks(y); ax.set_yticklabels(cats); ax.invert_yaxis()
        ax.xaxis.set_major_formatter(FuncFormatter(fmt_k))
        ax.set_xlabel("Transcripts detected")
        ax.set_title(f"By transcript biotype ({CCODE[FOCUS]})")
        ax.legend(handles=pipe_handles(TX_PIPELINES), loc="lower right", fontsize=5.8)
    else:
        empty(ax)
    panel_letter(ax, "A", dx=-0.55)
    ax = fig.add_subplot(gs[0, 1:])
    if len(ln):
        s = ln[(ln.contrast == FOCUS) & (ln.set == "all")]
        x = np.arange(len(s))
        ax2 = ax.twinx()
        ax2.bar(x, s.n, color="#E6E6E6", width=0.7, zorder=0)
        ax2.set_ylabel("Annotated transcripts", color=GREY)
        ax2.tick_params(axis="y", colors=GREY)
        ax2.yaxis.set_major_formatter(FuncFormatter(fmt_k))
        ax2.spines["right"].set_visible(True)
        for p in TX_PIPELINES:
            col = f"pct_detected_{p}"
            if col in s:
                ax.plot(x, s[col], color=PIPE_COLOURS[p], marker=PIPE_MARKERS[p], ms=3, lw=0.9)
        ax.set_zorder(ax2.get_zorder() + 1); ax.patch.set_visible(False)
        ax.set_xticks(x); ax.set_xticklabels(s.len_bin, rotation=45, ha="right")
        ax.set_xlabel("Annotated transcript length (nt)")
        ax.set_ylabel("Transcripts detected (%)")
        ax.set_title("Transcript detection by annotated length")
        ri = T("T_salmon_runinfo.tsv")
        if len(ri) and "frag_length_mean" in ri:
            fl = ri.groupby("dataset")["frag_length_mean"].median()
            ax.text(0.01, 0.97, "median fragment length: " + ", ".join(f"{k[-6:]} {v:.0f} nt" for k, v in fl.items()),
                    transform=ax.transAxes, fontsize=5.6, va="top", color=GREY)
    else:
        empty(ax)
    panel_letter(ax, "B", dx=-0.12)
    ax = fig.add_subplot(gs[1, 0])
    if len(ef):
        s = ef[ef.contrast == FOCUS]
        bins = list(dict.fromkeys(s.len_bin))
        if len(ln):
            order = list(dict.fromkeys(ln[(ln.contrast == FOCUS) & (ln.set == "all")].len_bin))
            bins = [b for b in order if b in set(bins)]
        for i, p in enumerate(TX_PIPELINES):
            q = s[s.pipeline == p].set_index("len_bin").reindex(bins)
            x = np.arange(len(bins)) + dodge(3, 0.45)[i]
            ax.errorbar(x, q["median"], yerr=[q["median"] - q["q25"], q["q75"] - q["median"]], fmt=PIPE_MARKERS[p],
                        ms=2.5, color=PIPE_COLOURS[p], lw=0.6, capsize=0)
        ax.set_xticks(range(len(bins))); ax.set_xticklabels(bins, rotation=60, ha="right", fontsize=5.8)
        ax.set_ylabel("Effective / annotated length")
        ax.set_xlabel("Annotated transcript length (nt)")
        ax.set_title("Effective length")
        ax.set_ylim(-0.03, 1.05)
    else:
        empty(ax)
    panel_letter(ax, "C", dx=-0.55)
    ax = fig.add_subplot(gs[1, 1])
    if len(dom):
        cs = contrasts_in(dom)
        cats = ["Protein-coding", "lncRNA"]
        alphas = np.linspace(1, 0.35, max(len(cs), 1))
        for j, cat in enumerate(cats):
            for k, c in enumerate(cs):
                r = dom[(dom.contrast == c) & (dom.main_category == cat)]
                if len(r):
                    xx = j + dodge(len(cs), 0.66)[k]
                    ax.bar(xx, r.pct_all_agree.iloc[0], width=0.66 / len(cs), color=CAT_COLOURS[cat], alpha=alphas[k],
                           edgecolor="white", lw=0.4)
                    ax.text(xx, 2, CCODE[c], rotation=90, ha="center", va="bottom", fontsize=5.2, color="white")
        ax.set_xticks(range(len(cats))); ax.set_xticklabels(cats)
        ax.set_ylim(0, 105)
        ax.set_ylabel("Multi-isoform genes where all\nthree pipelines agree (%)")
        ax.set_title("Same dominant isoform")
    else:
        empty(ax)
    panel_letter(ax, "D", dx=-0.5)
    ax = fig.add_subplot(gs[1, 2])
    if len(dbt):
        s = dbt[(dbt.contrast == FOCUS) & (dbt.main_category == "Protein-coding")]
        cats = [c for c in TX_CATEGORY_ORDER if c in set(s.dominant_tx_category)]
        left = np.zeros(len(TX_PIPELINES))
        for c in cats:
            v = s[s.dominant_tx_category == c].set_index("pipeline").reindex(TX_PIPELINES)["pct"].fillna(0).to_numpy()
            ax.barh(range(len(TX_PIPELINES)), v, left=left, color=TX_CAT_COLOURS.get(c, "#BBBBBB"), height=0.6, label=c)
            left += v
        ax.set_yticks(range(len(TX_PIPELINES))); ax.set_yticklabels([PIPE_SHORT[p] for p in TX_PIPELINES])
        ax.invert_yaxis()
        ax.set_xlabel("Protein-coding genes (%)")
        ax.set_title("Biotype of the dominant isoform")
        ax.legend(loc="upper center", bbox_to_anchor=(0.4, -0.38), ncol=2, fontsize=5.6)
    else:
        empty(ax)
    panel_letter(ax, "E", dx=-0.6)
    save(fig, "Fig3")


# =====================================================================================
# Fig 4 - why they disagree
# =====================================================================================

def mm_panel(ax, cats=("snRNA", "misc small RNA", "Transcribed pseudogene", "Processed pseudogene", "miRNA")):
    """Share of nuclear assigned fragments per class: HTSeq, featureCounts unique / fractional, EM pipelines."""
    mm, comp = T("T_mm_control_composition.tsv"), T("T_composition.tsv")
    if not len(mm) or not len(comp):
        empty(ax, "featureCounts control not run\n(00c_featurecounts_multimap.sh)")
        return False
    ds_main = [d for d in DATASETS if d in set(mm.dataset) and d != "GSE202267"] or sorted(set(mm.dataset))
    col = "fraction_nuclear"
    allc = pd.concat([comp[comp.dataset.isin(ds_main)], mm[mm.dataset.isin(ds_main)]])
    med = allc.groupby(["pipeline", "category"])[col].median().unstack() * 100
    pipelines = ["STAR-HTSeq", "FC-unique", "FC-fractional", "STAR-RSEM", "STAR-Salmon", "Salmon"]
    cats = [c for c in cats if c in med.columns]
    for i, r in enumerate(pipelines):
        if r not in med.index:
            continue
        colr = PIPE_COLOURS.get(r, FC_COLOURS.get(r))
        mk = PIPE_MARKERS.get(r, FC_MARKERS.get(r))
        v = med.loc[r].reindex(cats).to_numpy()
        ax.scatter(np.arange(len(cats)) + dodge(len(pipelines), 0.7)[i], np.where(v > 0, v, np.nan), color=colr,
                   marker=mk, s=13, lw=0, zorder=3)
    ax.set_yscale("log")
    ax.set_xticks(range(len(cats)))
    short = {"misc small RNA": "misc", "Transcribed pseudogene": "transcr. ψ", "Processed pseudogene": "proc. ψ",
             "Unprocessed pseudogene": "unproc. ψ"}
    ax.set_xticklabels([short.get(c, c) for c in cats], fontsize=6, rotation=40, ha="right")
    ax.set_ylabel("Share of nuclear assigned\nfragments (%, median)")
    ax.set_title("Multi-mapping control")
    h = [Line2D([0], [0], marker=FC_MARKERS[r], color="none", markerfacecolor=FC_COLOURS[r], markeredgecolor="none",
                markersize=4.5, label=r.replace("FC-", "featureCounts ")) for r in ("FC-unique", "FC-fractional")]
    ax.legend(handles=h, fontsize=5.5, loc="lower left")
    return True


def fig4():
    st, sc, hc = T("T_feat_strata.tsv"), T("T_smallrna_context.tsv"), T("T_smallrna_host_corr.tsv")
    fig = plt.figure(figsize=(W, 6.4))
    gs = GridSpec(2, 1, figure=fig, height_ratios=[1, 1.15], hspace=0.7)
    feats = [("context", "Genomic context"), ("tx_bin", "Annotated isoforms"), ("exon_bin", "Exons (longest isoform)"),
             ("expr_bin", "Expression (log2 CPM)")]
    gA = GridSpecFromSubplotSpec(1, 4, subplot_spec=gs[0], wspace=0.4)
    for k, (f, lab) in enumerate(feats):
        ax = fig.add_subplot(gA[k])
        s = st[(st.contrast == FOCUS) & (st.main_category == "lncRNA") & (st.feature == f)] if len(st) else st
        if not len(s):
            empty(ax); continue
        x = np.arange(len(s))
        ax.bar(x, s.pct_concordant, color="#E3E3E3", width=0.75, zorder=1)
        for i, p in enumerate(GENE_PIPELINES):
            colname = f"pct_detected_{p}"
            if colname in s:
                ax.scatter(x + dodge(4, 0.5)[i], s[colname], color=PIPE_COLOURS[p], marker=PIPE_MARKERS[p], s=8, lw=0,
                           zorder=3)
        ax.set_xticks(x); ax.set_xticklabels([textwrap.fill(str(v), 10) for v in s.level], fontsize=5.6)
        ax.set_xlabel(lab)
        ax.set_ylim(0, 108)
        for xi, n in zip(x, s.n):
            ax.text(xi, 102, fmt_k(n), ha="center", va="bottom", fontsize=5, color=GREY)
        if k == 0:
            ax.set_ylabel("Detected (% of lncRNAs\nfound by any pipeline)")
            panel_letter(ax, "A", dx=-0.6, dy=1.1)
    fig.legend(handles=pipe_handles(), loc="upper center", ncol=4, bbox_to_anchor=(0.5, 1.0), fontsize=6.5)
    fig.text(0.5, 0.955, f"lncRNA detection by gene feature (grey bar: detected by all four pipelines; {CCODE[FOCUS]})",
             ha="center", fontsize=6.5, color=GREY)
    has_mm = mm_available()
    gB = (GridSpecFromSubplotSpec(1, 3, subplot_spec=gs[1], wspace=1.0, width_ratios=[1.2, 0.75, 1.0]) if has_mm
          else GridSpecFromSubplotSpec(1, 2, subplot_spec=gs[1], wspace=0.9, width_ratios=[1.3, 0.8]))
    ax = fig.add_subplot(gB[0])
    if len(sc):
        s = sc[sc.contrast == FOCUS].copy()
        order = {c: i for i, c in enumerate(SMALL_CATS)}
        s = s.assign(o=s.category.map(order)).sort_values(["o", "context"])
        ctxmap = {"intergenic": "no host", "intragenic, same strand": "host, same strand",
                  "intragenic, opposite strand": "host, opposite"}
        s["label"] = [f"{CAT_SHORT.get(c, c)}, {ctxmap.get(x, x)} ({fmt_k(n)})"
                      for c, x, n in zip(s.category, s.context, s.annotated)]
        y = np.arange(len(s))
        for i, p in enumerate(GENE_PIPELINES):
            colname = f"detected_{p}"
            if colname in s:
                ax.barh(y + dodge(4, 0.66)[i], 100 * s[colname] / s["annotated"], height=0.16, color=PIPE_COLOURS[p])
        ax.set_yticks(y); ax.set_yticklabels(s.label, fontsize=5.6)
        ax.invert_yaxis()
        ax.set_xlim(0, 100)
        ax.set_xlabel("Annotated genes detected (%)")
        ax.set_title("Small RNAs by host gene")
    else:
        empty(ax)
    panel_letter(ax, "B", dx=-1.05)
    ax = fig.add_subplot(gB[1])
    if len(hc):
        s = hc[(hc.contrast == FOCUS) & (hc.pipeline == "STAR-HTSeq")]
        cats = [c for c in SMALL_CATS if c in set(s.category)]
        for j, c in enumerate(cats):
            v = s[s.category == c].rho.dropna()
            ax.scatter(j + jitter(len(v), 2, 0.18), v, s=4, color=CAT_COLOURS[c], lw=0, alpha=0.7)
            if len(v):
                ax.plot([j - 0.25, j + 0.25], [v.median()] * 2, color="black", lw=1)
                ax.text(j, 1.07, f"{len(v)}", ha="center", fontsize=5.2, color=GREY)
        ax.axhline(0, color="#BBBBBB", lw=0.5)
        ax.set_xticks(range(len(cats))); ax.set_xticklabels([CAT_SHORT.get(c, c) for c in cats], rotation=35, ha="right")
        ax.set_ylim(-1.05, 1.15)
        ax.set_ylabel("Spearman rho with host gene\n(STAR-HTSeq, across samples)")
        ax.set_title("Small RNA vs host")
    else:
        empty(ax)
    panel_letter(ax, "C", dx=-0.55)
    if has_mm:
        ax = fig.add_subplot(gB[2])
        mm_panel(ax)
        panel_letter(ax, "D", dx=-0.5)
    save(fig, "Fig4")


# =====================================================================================
# Fig 5 - quantitative agreement
# =====================================================================================

def heat(fig, ax, s, col, title, cmap, vmin, vmax, fmt, cols, cblabel):
    pairs = [f"{PIPE_SHORT[a]} vs {PIPE_SHORT[b]}" for a, b in zip(s.pipe_a, s.pipe_b)]
    s = s.assign(pair=pairs)
    rows = list(dict.fromkeys(pairs))
    M = s.pivot_table(index="pair", columns="category", values=col).reindex(index=rows, columns=cols)
    A = M.to_numpy(float)
    ax.imshow(A, cmap=cmap, vmin=vmin, vmax=vmax, aspect="auto")
    cm = plt.get_cmap(cmap)
    for (i, j), v in np.ndenumerate(A):
        if v == v:
            r, g, b_, _ = cm((min(max(v, vmin), vmax) - vmin) / (vmax - vmin))
            lum = 0.2126 * r + 0.7152 * g + 0.0722 * b_
            ax.text(j, i, fmt.format(v), ha="center", va="center", fontsize=5.6, color="white" if lum < 0.5 else "black")
        else:
            ax.add_patch(plt.Rectangle((j - 0.5, i - 0.5), 1, 1, fc="#F2F2F2", ec="white", lw=0.5))
            ax.text(j, i, "n.d.", ha="center", va="center", fontsize=5.2, color=GREY)
    ax.set_xticks(range(len(cols)))
    ax.set_xticklabels([CAT_SHORT.get(c, c) for c in cols], rotation=40, ha="right")
    ax.set_yticks(range(len(rows))); ax.set_yticklabels(rows, fontsize=6)
    ax.set_title(title)
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.tick_params(length=0)
    sm = plt.cm.ScalarMappable(cmap=cmap, norm=plt.Normalize(vmin, vmax))
    cb = fig.colorbar(sm, ax=ax, fraction=0.045, pad=0.02)
    cb.ax.tick_params(labelsize=5.8); cb.outline.set_visible(False)
    cb.set_label(cblabel, fontsize=6)


def fig5():
    cp, tp = T("T_conc_gene_pairs.tsv"), T("T_conc_tx_pairs.tsv")
    fig = plt.figure(figsize=(W, 5.8))
    gs = GridSpec(2, 2, figure=fig, wspace=0.75, hspace=0.95, height_ratios=[1.6, 1])
    if len(cp):
        cats = [c for c in MAIN_CATEGORIES if c in set(cp.category)]
        s = cp[cp.contrast == FOCUS]
        ax = fig.add_subplot(gs[0, 0])
        heat(fig, ax, s, "median_gene_rho", f"Genes: agreement across samples ({CCODE[FOCUS]})", "viridis", 0.5, 1.0,
             "{:.2f}", cats, "median per-gene Spearman rho")
        panel_letter(ax, "A", dx=-0.75, dy=1.05)
        ax = fig.add_subplot(gs[0, 1])
        heat(fig, ax, s, "pct_gt2fold", "Mean abundance differs > 2-fold", "magma_r", 0, 100, "{:.0f}", cats, "genes (%)")
        panel_letter(ax, "B", dx=-0.75, dy=1.05)
    if len(tp):
        s = tp[tp.contrast == FOCUS]
        tcols = [c for c in TX_CATEGORY_ORDER if c in set(s.category)]
        ax = fig.add_subplot(gs[1, 0])
        heat(fig, ax, s, "median_gene_rho", "Transcripts: agreement across samples", "viridis", 0.5, 1.0, "{:.2f}",
             tcols, "median rho")
        panel_letter(ax, "C", dx=-0.75, dy=1.08)
        ax = fig.add_subplot(gs[1, 1])
        heat(fig, ax, s, "pct_gene_rho_lt0.7", "Transcripts with rho < 0.7", "magma_r", 0, 100, "{:.0f}", tcols,
             "transcripts (%)")
        panel_letter(ax, "D", dx=-0.75, dy=1.08)
    save(fig, "Fig5")


# =====================================================================================
# Fig 6 - differential expression
# =====================================================================================

DE_CLASSES = ["Protein-coding", "lncRNA", "Pseudogene", "miRNA", "snoRNA/scaRNA", "snRNA", "misc small RNA"]


def de_bars(ax, s, title):
    mc = [m for m in DE_CLASSES if m in set(s.main_category)]
    x = np.arange(len(mc))
    for i, p in enumerate(GENE_PIPELINES):
        r = s[s.pipeline == p].set_index("main_category").reindex(mc)
        xx = x + dodge(4, 0.66)[i]
        ax.bar(xx, r["up"].fillna(0), width=0.16, color=PIPE_COLOURS[p])
        ax.bar(xx, -r["down"].fillna(0), width=0.16, color=PIPE_COLOURS[p], alpha=0.5)
    ax.axhline(0, color="black", lw=0.5)
    ax.set_yscale("symlog", linthresh=10)
    top = max(10, float(np.nanmax(s[["up", "down"]].to_numpy()))) if len(s) else 10
    tk = [t for t in (10, 100, 1000, 10000) if t <= top * 1.5]
    ax.set_yticks([-t for t in tk[::-1]] + [0] + tk)
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, p: fmt_k(abs(v))))
    ax.set_xticks(x); ax.set_xticklabels([CAT_SHORT.get(m, m) for m in mc], rotation=30, ha="right")
    ax.set_ylabel("DE genes (down < 0 < up)")
    ax.set_title(title, fontsize=7)


def fig6():
    dc, jac, cat = T("T_de_counts.tsv"), T("T_de_jaccard.tsv"), T("T_de_cat.tsv")
    fp, cv = T("T_null_fp.tsv"), T("T_precision_cv_summary.tsv")
    fig = plt.figure(figsize=(W, 7.6))
    gs = GridSpec(3, 3, figure=fig, hspace=0.95, wspace=0.75, height_ratios=[1, 1.05, 1])
    fig.legend(handles=pipe_handles(), loc="upper center", ncol=4, bbox_to_anchor=(0.5, 1.0), fontsize=6.5)
    cs = [c for c in DEFOCUS if len(dc) and c in set(dc.contrast)][:2]
    gA = GridSpecFromSubplotSpec(1, 2, subplot_spec=gs[0, :], wspace=0.3)
    for k in range(2):
        ax = fig.add_subplot(gA[k])
        if k < len(cs):
            de_bars(ax, dc[dc.contrast == cs[k]], f"DE genes by RNA class, {CSHORT[cs[k]]}")
        else:
            empty(ax)
        panel_letter(ax, "AB"[k], dx=-0.2)
    # C: Jaccard per pipeline pair x contrast, protein-coding vs lncRNA
    ax = fig.add_subplot(gs[1, 0:2])
    if len(jac):
        cl = [c for c in CONTRASTS if c in set(jac.contrast)]
        pairs = list(dict.fromkeys(zip(jac.pipe_a, jac.pipe_b)))
        cols = [(cls, c) for cls in ("Protein-coding", "lncRNA") for c in cl]
        M = np.full((len(pairs), len(cols)), np.nan)
        for i, (a, b) in enumerate(pairs):
            for j, (cls, c) in enumerate(cols):
                r = jac[(jac.pipe_a == a) & (jac.pipe_b == b) & (jac.rna_class == cls) & (jac.contrast == c)]
                if len(r):
                    M[i, j] = r.jaccard.iloc[0]
        ax.imshow(M, cmap="viridis", vmin=0, vmax=1, aspect="auto")
        for (i, j), v in np.ndenumerate(M):
            if v == v:
                ax.text(j, i, f"{v:.2f}", ha="center", va="center", fontsize=5.5, color="white" if v < 0.55 else "black")
        ax.set_xticks(range(len(cols))); ax.set_xticklabels([CCODE[c] for _, c in cols])
        ax.set_yticks(range(len(pairs))); ax.set_yticklabels([f"{PIPE_SHORT[a]} vs {PIPE_SHORT[b]}" for a, b in pairs],
                                                             fontsize=6)
        ax.axvline(len(cl) - 0.5, color="white", lw=2)
        ax.text((len(cl) - 1) / 2, -0.9, "Protein-coding", ha="center", fontsize=6.5)
        ax.text(len(cl) + (len(cl) - 1) / 2, -0.9, "lncRNA", ha="center", fontsize=6.5)
        ax.set_title("Overlap of DE gene sets (Jaccard index)", pad=12)
        for sp in ax.spines.values():
            sp.set_visible(False)
        ax.tick_params(length=0)
        sm = plt.cm.ScalarMappable(cmap="viridis", norm=plt.Normalize(0, 1))
        cb = fig.colorbar(sm, ax=ax, fraction=0.03, pad=0.01)
        cb.ax.tick_params(labelsize=5.8); cb.outline.set_visible(False)
    else:
        empty(ax)
    panel_letter(ax, "C", dx=-0.2, dy=1.1)
    # D: CAT curves, first DE focus contrast
    ax = fig.add_subplot(gs[1, 2])
    cc = cs[0] if cs else FOCUS
    if len(cat):
        s = cat[cat.contrast == cc]
        for cls, ls in (("Protein-coding", "-"), ("lncRNA", "--")):
            for (a, b), g in s[s.rna_class == cls].groupby(["pipe_a", "pipe_b"]):
                colr = PIPE_COLOURS[b] if a == "STAR-HTSeq" else ("#555555" if a == "STAR-RSEM" else "#A0A0A0")
                ax.plot(g.k, g.concordance, ls=ls, color=colr, lw=0.8)
        ax.set_xscale("log")
        ax.set_xticks([10, 100, 1000]); ax.set_xticklabels(["10", "100", "1k"]); ax.minorticks_off()
        ax.set_xlabel("Top-k genes by p-value")
        ax.set_ylabel("Shared top-k (fraction)")
        ax.set_ylim(0, 1.02)
        ax.set_title(f"Top-rank agreement, {CCODE[cc]}\n(solid PC, dashed lncRNA)", fontsize=6.5)
        h = [Line2D([0], [0], color=PIPE_COLOURS[b], lw=1, label=f"HTSeq vs {PIPE_SHORT[b]}") for b in GENE_PIPELINES[1:]]
        h += [Line2D([0], [0], color="#555555", lw=1, label="RSEM vs Salmon-based"),
              Line2D([0], [0], color="#A0A0A0", lw=1, label="STAR-Sal vs Salmon")]
        ax.legend(handles=h, fontsize=5, loc="lower right")
    else:
        empty(ax)
    panel_letter(ax, "D", dx=-0.45)
    # E: mock comparisons
    ax = fig.add_subplot(gs[2, 0:2])
    if len(fp):
        mc = [m for m in DE_CLASSES if m in set(fp.main_category)]
        for i, p in enumerate(GENE_PIPELINES):
            for j, m in enumerate(mc):
                v = fp[(fp.pipeline == p) & (fp.main_category == m)]["padj_lt"]
                x = j + dodge(4, 0.66)[i]
                ax.scatter(x + jitter(len(v), 3, 0.03), v, s=4, color=PIPE_COLOURS[p], marker=PIPE_MARKERS[p], lw=0, alpha=0.6)
                if len(v):
                    ax.plot([x - 0.07, x + 0.07], [v.mean()] * 2, color="black", lw=0.8)
        ax.set_yscale("symlog", linthresh=1)
        ax.set_ylim(-0.3, max(10, float(fp["padj_lt"].max()) * 1.5))
        ax.yaxis.set_major_formatter(FuncFormatter(lambda v, p: fmt_k(v)))
        ax.set_xticks(range(len(mc))); ax.set_xticklabels([CAT_SHORT.get(m, m) for m in mc], rotation=30, ha="right")
        ax.set_ylabel("Genes with padj < 0.05\n(mock comparison: all false)")
        ns = fp.null_set.iloc[0].split(":")[0]
        ax.set_title(f"False discoveries in {fp['split'].nunique()} random 5-vs-5 splits of {ns}")
    else:
        empty(ax)
    panel_letter(ax, "E", dx=-0.12)
    ax = fig.add_subplot(gs[2, 2])
    if len(cv):
        bins = sorted(set(cv.expr_bin))
        for m, ls in (("Protein-coding", "-"), ("lncRNA", "--")):
            s = cv[cv.main_category == m]
            for p in GENE_PIPELINES:
                r = s[s.pipeline == p].set_index("expr_bin").reindex(bins)
                ax.plot(range(len(bins)), r.median_cv, ls=ls, color=PIPE_COLOURS[p], marker=PIPE_MARKERS[p], ms=2.3, lw=0.8)
        ax.set_xticks(range(len(bins))); ax.set_xticklabels([b.split(" ")[0] for b in bins])
        ax.set_xlabel("Expression quartile")
        ax.set_ylabel("Median CV, same-group\nsamples")
        ax.set_title("Precision (lower is better)\nsolid PC, dashed lncRNA", fontsize=6.5)
    else:
        empty(ax)
    panel_letter(ax, "F", dx=-0.5)
    save(fig, "Fig6")


# =====================================================================================
# Fig 7 - vascular panel and candidates
# =====================================================================================

def fig7():
    vp, cand = T("T_vascular_panel.tsv"), T("T_candidates_ncRNA.tsv")
    fig = plt.figure(figsize=(W, 7.4))
    gs = GridSpec(2, 2, figure=fig, width_ratios=[2.4, 1], height_ratios=[1.4, 1], wspace=0.5, hspace=0.38)
    ax = fig.add_subplot(gs[:, 0])
    vmax = 3
    if len(vp):
        cs = contrasts_in(vp)
        cols = [(c, p) for c in cs for p in GENE_PIPELINES if len(vp[(vp.contrast == c) & (vp.pipeline == p)])]
        order = {"lncRNA": 0, "miRNA": 1, "pseudogene": 2}
        cls_of = vp.drop_duplicates("gene_name").set_index("gene_name")["rna_class"]
        genes = sorted(cls_of.index, key=lambda g: (order.get(cls_of[g], 3), g))
        for j, (c, p) in enumerate(cols):
            s = vp[(vp.contrast == c) & (vp.pipeline == p)].set_index("gene_name")
            for i, g in enumerate(genes):
                if g not in s.index:
                    continue
                r = s.loc[g]
                if not bool(r.detected):
                    ax.scatter(j, i, marker="x", s=8, color="#BDBDBD", lw=0.6)
                    continue
                size = 3 + 5 * min(max(r.mean_log2cpm, 0), 12)
                lfc = r.log2FC if r.log2FC == r.log2FC else 0
                ax.scatter(j, i, s=size, c=[[lfc]], cmap="RdBu_r", vmin=-vmax, vmax=vmax,
                           lw=1.0 if bool(r.de) else 0.3, edgecolors="black" if bool(r.de) else "#9E9E9E")
        ax.set_yticks(range(len(genes))); ax.set_yticklabels(genes, fontsize=6.2, style="italic")
        ax.set_xticks(range(len(cols)))
        ax.set_xticklabels([PIPE_SHORT[p] for c, p in cols], rotation=90, fontsize=5.6)
        for tick, (c, p) in zip(ax.get_xticklabels(), cols):
            tick.set_color(PIPE_COLOURS[p] if p != "STAR-Salmon" else "#2B8CC4")
        ax.set_xlim(-0.6, len(cols) - 0.4); ax.set_ylim(len(genes) - 0.4, -0.6)
        import matplotlib.transforms as mtrans
        tr = mtrans.blended_transform_factory(ax.transData, ax.transAxes)
        for c in cs:
            js = [j for j, (cc, p) in enumerate(cols) if cc == c]
            ax.text(np.mean(js), 1.01, CCODE[c], ha="center", va="bottom", fontsize=6.5, transform=tr)
            if max(js) < len(cols) - 1:
                ax.axvline(max(js) + 0.5, color="#DDDDDD", lw=0.6)
        prev = None
        for i, g in enumerate(genes):
            if prev is not None and cls_of[g] != prev:
                ax.axhline(i - 0.5, color="#DDDDDD", lw=0.6)
            prev = cls_of[g]
        for sp in ("left", "bottom"):
            ax.spines[sp].set_visible(False)
        ax.tick_params(length=0)
    else:
        empty(ax)
    panel_letter(ax, "A", dx=-0.2, dy=1.03)
    ax = fig.add_subplot(gs[0, 1])
    if len(cand):
        cand = cand.copy()
        cand["main"] = cand["category"].map(lambda c: "Pseudogene" if str(c).endswith("pseudogene") else c)
        tab = cand.groupby(["main", "n_pipelines"]).size().unstack(fill_value=0)
        tab = tab.reindex([m for m in MAIN_CATEGORIES if m in tab.index])
        left = np.zeros(len(tab))
        shades = {1: "#F4A582", 2: "#D6D6D6", 3: "#969696", 4: "#252525"}
        for n in sorted(tab.columns):
            ax.barh(range(len(tab)), tab[n], left=left, color=shades.get(n, "#BBBBBB"), height=0.6,
                    label=f"{n} pipeline{'s' if n > 1 else ''}")
            left += tab[n].to_numpy()
        ax.set_yticks(range(len(tab))); ax.set_yticklabels([CAT_SHORT.get(t, t) for t in tab.index])
        ax.invert_yaxis()
        ax.set_xlabel("Candidate disease ncRNAs")
        ax.set_title("Pipelines supporting each candidate")
        ax.legend(fontsize=5.6, loc="lower right")
    else:
        empty(ax, "no candidates")
    panel_letter(ax, "B", dx=-0.55, dy=1.03)
    kx = fig.add_subplot(gs[1, 1]); kx.axis("off")
    cax = kx.inset_axes([0.05, 0.8, 0.85, 0.07])
    sm = plt.cm.ScalarMappable(cmap="RdBu_r", norm=plt.Normalize(-vmax, vmax))
    cb = fig.colorbar(sm, cax=cax, orientation="horizontal")
    cb.set_label("log2 fold change, disease / donor control (A)", fontsize=6)
    cb.ax.tick_params(labelsize=5.8); cb.outline.set_visible(False)
    h = [Line2D([0], [0], marker="o", color="none", markerfacecolor="#CCCCCC", markeredgecolor="#9E9E9E",
                markersize=math.sqrt(3 + 5 * v), label=f"log2 CPM {v}") for v in (2, 6, 10)]
    h += [Line2D([0], [0], marker="o", color="none", markerfacecolor="white", markeredgecolor="black", markeredgewidth=1.0,
                 markersize=6, label="DE (padj < 0.05, |log2FC| > 1)"),
          Line2D([0], [0], marker="x", color="#BDBDBD", lw=0, markersize=4, label="not detected")]
    kx.legend(handles=h, loc="upper left", bbox_to_anchor=(0.0, 0.6), fontsize=5.8, frameon=False)
    save(fig, "Fig7")


# =====================================================================================
# Supporting figures
# =====================================================================================

def figS1():
    """Library quality: STAR, HTSeq read fate, Salmon mapping, strandedness."""
    st, hs, ri, sd = T("T_star_mapping.tsv"), T("T_htseq_special.tsv"), T("T_salmon_runinfo.tsv"), T("T_strandedness.tsv")
    fig, axs = plt.subplots(2, 2, figsize=(W, 5.6), gridspec_kw=dict(wspace=0.4, hspace=0.75))
    ax = axs[0, 0]
    if len(st):
        st = st.sort_values(["dataset", "sample"])
        x = np.arange(len(st)); b = np.zeros(len(st))
        for col, lab, c in (("pct_unique", "unique", "#4D4D4D"), ("pct_multi", "multi-mapped", "#9E9E9E"),
                            ("pct_too_many", "too many loci", "#D9D9D9")):
            ax.bar(x, st[col], bottom=b, color=c, width=0.8, label=lab); b += st[col].to_numpy()
        ax.set_xticks(x); ax.set_xticklabels([short_sid(s) for s in st["sid"]], rotation=90, fontsize=4.8)
        ax.set_ylabel("Input read pairs (%)"); ax.set_title("STAR alignment")
        ax.legend(fontsize=5.5, loc="lower left")
    else:
        empty(ax)
    panel_letter(ax, "A", dx=-0.15)
    ax = axs[0, 1]
    if len(hs):
        hs = hs.set_index("sid").sort_index()
        cols = [c for c in ["assigned", "no_feature", "ambiguous", "alignment_not_unique", "too_low_aQual", "not_aligned"]
                if c in hs]
        cmap = dict(zip(cols, ["#E69F00", "#BDBDBD", "#7F7F7F", "#D55E00", "#3B3B3B", "#E5E5E5"]))
        b = np.zeros(len(hs))
        for c in cols:
            ax.bar(range(len(hs)), 100 * hs[c], bottom=b, color=cmap[c], width=0.8, label=c.replace("_", " "))
            b += 100 * hs[c].to_numpy()
        ax.set_xticks(range(len(hs))); ax.set_xticklabels([short_sid(s) for s in hs.index], rotation=90, fontsize=4.8)
        ax.set_ylabel("Fragments seen by HTSeq (%)"); ax.set_title("HTSeq read fate")
        ax.legend(fontsize=5, loc="lower left")
    else:
        empty(ax)
    panel_letter(ax, "B", dx=-0.15)
    ax = axs[1, 0]
    if len(ri) and "percent_mapped" in ri:
        dss = [d for d in DATASETS if d in set(ri.dataset)]
        for j, ds in enumerate(dss):
            for i, p in enumerate(["STAR-Salmon", "Salmon"]):
                v = ri[(ri.pipeline == p) & (ri.dataset == ds)]["percent_mapped"].astype(float)
                x = j + (-0.15 if i == 0 else 0.15)
                ax.scatter(x + jitter(len(v), 4), v, s=7, color=PIPE_COLOURS[p], marker=PIPE_MARKERS[p], lw=0)
        ax.set_xticks(range(len(dss))); ax.set_xticklabels(dss)
        ax.set_ylabel("Fragments mapped (%)"); ax.set_title("Salmon mapping rate")
        ax.set_ylim(0, 105)
        ax.legend(handles=pipe_handles(["STAR-Salmon", "Salmon"]), fontsize=5.5, loc="lower left")
    else:
        empty(ax)
    panel_letter(ax, "C", dx=-0.15)
    ax = axs[1, 1]
    if len(sd):
        dss = [d for d in DATASETS if d in set(sd.dataset)]
        for j, ds in enumerate(dss):
            for i, (comp, c) in enumerate((("nuclear", "#333333"), ("MT", "#BBBBBB"))):
                v = sd[(sd.dataset == ds) & (sd.compartment == comp)]["fraction_reverse"].dropna() * 100
                ax.scatter(j + (-0.15 if i == 0 else 0.15) + jitter(len(v), 5), v, s=7, color=c, lw=0)
        sal = ri[ri.pipeline == "Salmon"] if len(ri) and "fraction_SR" in ri else pd.DataFrame()
        for j, ds in enumerate(dss):
            v = sal[sal.dataset == ds]["fraction_SR"].dropna() * 100 if len(sal) else []
            if len(v):
                ax.scatter(j + 0.38 + jitter(len(v), 6), v, s=7, color=PIPE_COLOURS["Salmon"], marker="^", lw=0)
        ax.axhline(80, color="#BBBBBB", ls="--", lw=0.5); ax.axhline(50, color="#BBBBBB", ls=":", lw=0.5)
        ax.set_xticks(range(len(dss))); ax.set_xticklabels(dss)
        ax.set_ylim(0, 105)
        ax.set_ylabel("Read 1 antisense to gene (%)")
        ax.set_title("Strandedness: nuclear vs mitochondrial")
        h = [Line2D([0], [0], marker="o", color="none", markerfacecolor=c, markeredgecolor="none", markersize=4, label=l)
             for c, l in (("#333333", "nuclear genes (BAM)"), ("#BBBBBB", "mitochondrial genes (BAM)"))]
        h.append(Line2D([0], [0], marker="^", color="none", markerfacecolor=PIPE_COLOURS["Salmon"], markeredgecolor="none",
                        markersize=4, label="Salmon, all fragments"))
        ax.legend(handles=h, fontsize=5.3, loc="lower left")
    else:
        ie = T("T_rseqc_infer_experiment.tsv")
        sal = ri[ri.pipeline == "Salmon"] if len(ri) and "fraction_SR" in ri else pd.DataFrame()
        dss = [d for d in DATASETS if (len(ie) and d in set(ie.dataset)) or (len(sal) and d in set(sal.dataset))]
        if dss:
            for j, ds in enumerate(dss):
                if len(ie):
                    s_ = ie[ie.dataset == ds]
                    v = 100 * s_["reverse"] / (s_["reverse"] + s_["forward"])
                    ax.scatter(j - 0.15 + jitter(len(v), 5), v, s=7, color="#333333", lw=0)
                if len(sal):
                    v = sal[sal.dataset == ds]["fraction_SR"].dropna() * 100
                    ax.scatter(j + 0.15 + jitter(len(v), 6), v, s=7, color=PIPE_COLOURS["Salmon"], marker="^", lw=0)
            ax.axhline(80, color="#BBBBBB", ls="--", lw=0.5); ax.axhline(50, color="#BBBBBB", ls=":", lw=0.5)
            ax.set_xticks(range(len(dss))); ax.set_xticklabels(dss)
            ax.set_ylim(0, 105)
            ax.set_ylabel("Reverse-stranded fragments (%)")
            ax.set_title("Strandedness, all fragments")
            h = [Line2D([0], [0], marker="o", color="none", markerfacecolor="#333333", markeredgecolor="none",
                        markersize=4, label="RSeQC (STAR alignments)"),
                 Line2D([0], [0], marker="^", color="none", markerfacecolor=PIPE_COLOURS["Salmon"],
                        markeredgecolor="none", markersize=4, label="Salmon library format")]
            ax.legend(handles=h, fontsize=5.3, loc="lower left")
        else:
            empty(ax)
    panel_letter(ax, "D", dx=-0.15)
    save(fig, "S1_Fig")


def figS2():
    """Detection for every category incl. pseudogene subtypes; count rule vs TPM rule; all contrasts."""
    det, tp = T("T_detect_gene.tsv"), T("T_detect_gene_tpm1.tsv")
    cats = [c for c in CATEGORY_ORDER if len(det) and c in set(det.category) and c != "Other"]
    cs = contrasts_in(det)
    if not cs:
        return
    fig, axs = plt.subplots(len(cs), 2, figsize=(W, min(8.6, 1.95 * len(cs) + 0.5)), squeeze=False,
                            gridspec_kw=dict(hspace=1.05, wspace=0.3))
    for r, c in enumerate(cs):
        for k, (df, lab) in enumerate(((det, f"count ≥ {cfg['detect_min_count']}"), (tp, "TPM ≥ 1"))):
            ax = axs[r, k]
            s = df[df.contrast == c] if len(df) else df
            x = np.arange(len(cats))
            for i, p in enumerate(GENE_PIPELINES):
                if not len(s):
                    continue
                v = s[s.pipeline == p].set_index("category").reindex(cats)
                ax.bar(x + dodge(4, 0.66)[i], 100 * v["detected"] / v["annotated"], width=0.16, color=PIPE_COLOURS[p])
            ax.set_xticks(x)
            ax.set_xticklabels([CAT_SHORT.get(c_, c_) for c_ in cats], rotation=50, ha="right", fontsize=5.5)
            ax.set_ylabel("Detected (%)")
            ax.set_title(f"{CSHORT[c]}, {lab}", fontsize=6.5)
    fig.legend(handles=pipe_handles(), loc="upper center", ncol=4, bbox_to_anchor=(0.5, 1.0), fontsize=6.5)
    save(fig, "S2_Fig")


def figS3():
    """Agreement (% genes with rho < 0.7) for every contrast."""
    cp = T("T_conc_gene_pairs.tsv")
    cs = contrasts_in(cp)
    if not cs:
        return
    nr = math.ceil(len(cs) / 2)
    fig, axs = plt.subplots(nr, 2, figsize=(W, 2.7 * nr), squeeze=False, gridspec_kw=dict(wspace=0.75, hspace=0.9))
    for k, c in enumerate(cs):
        ax = axs[k // 2, k % 2]
        s = cp[cp.contrast == c]
        cats = [m for m in MAIN_CATEGORIES if m in set(s.category)]
        heat(fig, ax, s, "pct_gene_rho_lt0.7", f"{CSHORT[c]}: genes with rho < 0.7", "magma_r", 0, 100, "{:.0f}", cats,
             "genes (%)")
    for k in range(len(cs), nr * 2):
        axs[k // 2, k % 2].axis("off")
    save(fig, "S3_Fig")


def figS4():
    """Replication of DE calls across contrasts, per pipeline and RNA class."""
    rp = T("T_de_replication.tsv")
    if not len(rp):
        return
    cc = cfg.get("candidate_contrasts") or CONTRASTS
    pairs = [(d, r) for d, r in rp[["discovery", "replication"]].drop_duplicates().values.tolist() if d in cc and r in cc]
    if not pairs:
        return
    nc = 3
    nr = math.ceil(len(pairs) / nc)
    fig, axs = plt.subplots(nr, nc, figsize=(W, 2.5 * nr + 0.3), squeeze=False, sharey=True,
                            gridspec_kw=dict(wspace=0.15, hspace=0.9))
    classes = ["Protein-coding", "lncRNA", "Pseudogene", "Small RNA"]
    for k, (d, r) in enumerate(pairs):
        ax = axs[k // nc, k % nc]
        s = rp[(rp.discovery == d) & (rp.replication == r)]
        for i, p in enumerate(GENE_PIPELINES):
            v = s[s.pipeline == p].set_index("rna_class").reindex(classes)["pct_replicated_of_de"]
            ax.bar(np.arange(len(classes)) + dodge(4, 0.66)[i], v, width=0.16, color=PIPE_COLOURS[p])
        ax.set_xticks(range(len(classes))); ax.set_xticklabels(classes, rotation=40, ha="right", fontsize=6)
        tag = " (shared controls)" if bool(s.shared_reference.iloc[0]) else ""
        ax.set_title(f"{CCODE[d]} → {CCODE[r]}{tag}", fontsize=6.5)
        if k % nc == 0:
            ax.set_ylabel("DE genes replicated (%)")
    for k in range(len(pairs), nr * nc):
        axs[k // nc, k % nc].axis("off")
    fig.legend(handles=pipe_handles(), loc="upper center", ncol=4, bbox_to_anchor=(0.5, 1.02), fontsize=6.5)
    save(fig, "S4_Fig")


def figS5():
    """Detection features for pseudogenes and protein-coding genes."""
    st = T("T_feat_strata.tsv")
    if not len(st):
        return
    feats = [("context", "Context"), ("tx_bin", "Isoforms"), ("exon_bin", "Exons"), ("len_bin", "Exonic length"),
             ("expr_bin", "Expression")]
    if "mm_bin" in set(st.feature):
        feats.append(("mm_bin", "Multi-mapping share"))
    cats = ["Pseudogene", "Protein-coding"]
    fig, axs = plt.subplots(len(cats), len(feats), figsize=(W, 4.4), squeeze=False, gridspec_kw=dict(hspace=0.95, wspace=0.5))
    for r, m in enumerate(cats):
        for k, (f, lab) in enumerate(feats):
            ax = axs[r, k]
            s = st[(st.contrast == FOCUS) & (st.main_category == m) & (st.feature == f)]
            if not len(s):
                empty(ax); continue
            x = np.arange(len(s))
            ax.bar(x, s.pct_concordant, color="#E3E3E3", width=0.75)
            for i, p in enumerate(GENE_PIPELINES):
                colname = f"pct_detected_{p}"
                if colname in s:
                    ax.scatter(x + dodge(4, 0.5)[i], s[colname], s=6, color=PIPE_COLOURS[p], marker=PIPE_MARKERS[p], lw=0)
            ax.set_xticks(x); ax.set_xticklabels(s.level, rotation=60, ha="right", fontsize=5.3)
            ax.set_ylim(0, 105)
            ax.set_xlabel(lab, fontsize=6.3)
            if k == 0:
                ax.set_ylabel(f"{m}\ndetected (%)")
    fig.legend(handles=pipe_handles(), loc="upper center", ncol=4, bbox_to_anchor=(0.5, 1.0), fontsize=6.5)
    save(fig, "S5_Fig")


def figS6():
    """Per-sample detected genes (>= 10 reads) by class and pipeline."""
    ps = T("T_detect_gene_persample.tsv")
    if not len(ps):
        return
    ps = ps.assign(main=ps.category.map(lambda c: "Pseudogene" if c.endswith("pseudogene") else c))
    ps = ps.groupby(["contrast", "pipeline", "sid", "main"])["ge10"].sum().reset_index()
    cs = contrasts_in(ps)
    fig, axs = plt.subplots(len(cs), 1, figsize=(W, min(8.6, 1.8 * len(cs) + 0.4)), squeeze=False,
                            gridspec_kw=dict(hspace=0.8))
    mc = [m for m in MAIN_CATEGORIES if m in set(ps.main)]
    for r, c in enumerate(cs):
        ax = axs[r, 0]
        for i, p in enumerate(GENE_PIPELINES):
            for j, m in enumerate(mc):
                v = ps[(ps.contrast == c) & (ps.pipeline == p) & (ps.main == m)]["ge10"]
                ax.scatter(j + dodge(4, 0.66)[i] + jitter(len(v), 6, 0.03), v, s=4, color=PIPE_COLOURS[p], lw=0)
        ax.set_yscale("log")
        ax.yaxis.set_major_formatter(FuncFormatter(fmt_k))
        ax.set_xticks(range(len(mc))); ax.set_xticklabels([CAT_SHORT.get(m, m) for m in mc], fontsize=6.3)
        ax.set_ylabel("Genes ≥ 10 reads\nper sample")
        ax.set_title(CSHORT[c], fontsize=7)
    fig.legend(handles=pipe_handles(), loc="upper center", ncol=4, bbox_to_anchor=(0.5, 1.01), fontsize=6.5)
    save(fig, "S6_Fig")


def figS7():
    """GSE202267: mitochondrial rRNA and nuclear depth; composition with and without MT genes."""
    mito, comp = T("T_mito_share.tsv"), T("T_composition.tsv")
    if not len(mito):
        return
    fig, axs = plt.subplots(1, 3, figsize=(W, 2.9), gridspec_kw=dict(wspace=0.6, width_ratios=[1, 1, 1.3]))
    dss = [d for d in DATASETS if d in set(mito.dataset)]
    for k, (col, lab) in enumerate((("pct_mt_rrna", "Mitochondrial rRNA\n(% of assigned fragments)"),
                                    ("nuclear_assigned", "Nuclear assigned\nfragments (millions)"))):
        ax = axs[k]
        for i, p in enumerate(GENE_PIPELINES):
            for j, ds in enumerate(dss):
                v = mito[(mito.pipeline == p) & (mito.dataset == ds)][col].dropna()
                if col == "nuclear_assigned":
                    v = v / 1e6
                ax.scatter(j + dodge(4, 0.6)[i] + jitter(len(v), 7, 0.03), v, s=6, color=PIPE_COLOURS[p],
                           marker=PIPE_MARKERS[p], lw=0)
        ax.set_xticks(range(len(dss))); ax.set_xticklabels(dss, rotation=25, ha="right")
        ax.set_ylabel(lab)
        panel_letter(ax, "AB"[k], dx=-0.4)
    ax = axs[2]
    if len(comp) and "GSE202267" in set(comp.dataset):
        s = comp[comp.dataset == "GSE202267"]
        cats = ["Protein-coding", "lncRNA", "Processed pseudogene", "misc small RNA", "snRNA"]
        for k, (col, mk_fill) in enumerate((("fraction", False), ("fraction_nuclear", True))):
            med = s.groupby(["pipeline", "category"])[col].median().unstack() * 100
            for i, p in enumerate(GENE_PIPELINES):
                if p not in med.index:
                    continue
                v = med.loc[p].reindex(cats).to_numpy()
                y = np.arange(len(cats)) + dodge(4, 0.6)[i]
                ax.scatter(np.where(v > 0, v, np.nan), y, marker=PIPE_MARKERS[p], s=10, lw=0.6,
                           facecolors=PIPE_COLOURS[p] if mk_fill else "none", edgecolors=PIPE_COLOURS[p])
        ax.set_xscale("log")
        ax.set_yticks(range(len(cats))); ax.set_yticklabels([CAT_SHORT.get(c, c) for c in cats])
        ax.invert_yaxis()
        ax.set_xlabel("Share (%): open = all, filled = nuclear only")
        ax.set_title("GSE202267 composition", fontsize=7)
    else:
        empty(ax)
    panel_letter(ax, "C", dx=-0.7)
    fig.legend(handles=pipe_handles(), loc="upper center", ncol=4, bbox_to_anchor=(0.5, 1.06), fontsize=6.5)
    save(fig, "S7_Fig")


def figS8():
    """Multi-mapping control in detail: FC-unique vs HTSeq, multi-mapping share by class, detection."""
    g, vs, dt = T("T_mm_control_gene.tsv.gz"), T("T_mm_control_vs_htseq.tsv"), T("T_mm_control_detect.tsv")
    if not len(g):
        return
    fig, axs = plt.subplots(1, 3, figsize=(W, 2.9), gridspec_kw=dict(wspace=0.6, width_ratios=[1.3, 1, 1.2]))
    ax = axs[0]
    cats = [c for c in CATEGORY_ORDER if c in set(g.category) and c != "Other"]
    data = [g[(g.category == c) & (g.fractional >= 10)]["multimap_share"].dropna() * 100 for c in cats]
    bp = ax.boxplot(data, vert=False, widths=0.6, showfliers=False, patch_artist=True)
    for patch, c in zip(bp["boxes"], cats):
        patch.set_facecolor(CAT_COLOURS.get(c, "#CCCCCC")); patch.set_alpha(0.7); patch.set_linewidth(0.5)
    ax.set_yticks(range(1, len(cats) + 1)); ax.set_yticklabels([CAT_SHORT.get(c, c) for c in cats], fontsize=6)
    ax.invert_yaxis()
    ax.set_xlabel("Signal from multi-mapping\nfragments (% per gene)")
    ax.set_title("Multi-mapping share by class", fontsize=7)
    panel_letter(ax, "A", dx=-0.65)
    ax = axs[1]
    if len(dt):
        s = dt[dt.contrast == FOCUS] if FOCUS in set(dt.contrast) else dt[dt.contrast == dt.contrast.iloc[0]]
        det = T("T_detect_gene.tsv")
        d2 = det[det.contrast == s.contrast.iloc[0]].groupby(["pipeline", "main_category"])["detected"].sum().reset_index()
        allr = pd.concat([d2, s[["pipeline", "main_category", "detected"]]])
        cl = ["snRNA", "misc small RNA", "Pseudogene", "miRNA"]
        pipelines = ["STAR-HTSeq", "FC-unique", "FC-fractional", "STAR-RSEM", "STAR-Salmon", "Salmon"]
        for i, r in enumerate(pipelines):
            v = allr[allr.pipeline == r].set_index("main_category").reindex(cl)["detected"]
            ax.scatter(np.arange(len(cl)) + dodge(len(pipelines), 0.7)[i], v, s=12,
                       color=PIPE_COLOURS.get(r, FC_COLOURS.get(r)), marker=PIPE_MARKERS.get(r, FC_MARKERS.get(r)), lw=0)
        ax.set_xticks(range(len(cl))); ax.set_xticklabels([CAT_SHORT.get(c, c) for c in cl], rotation=35, ha="right")
        ax.set_ylabel("Genes detected")
        ax.set_title(f"Detection ({CCODE[s.contrast.iloc[0]]})", fontsize=7)
    else:
        empty(ax)
    panel_letter(ax, "B", dx=-0.45)
    ax = axs[2]
    mm_panel(ax)
    panel_letter(ax, "C", dx=-0.45)
    if len(vs):
        fig.text(0.02, -0.04, "featureCounts unique vs HTSeq, per dataset: " + "; ".join(
            f"{r.dataset} rho = {r.spearman:.3f}, median ratio {r.median_ratio:.2f}" for r in vs.itertuples()),
            fontsize=5.6, color=GREY)
    save(fig, "S8_Fig")


def graphical_abstract():
    """5:2 landscape summary for NAR Genomics and Bioinformatics (127 x 50 mm minimum)."""
    comp, jac = T("T_composition.tsv"), T("T_de_jaccard.tsv")
    fig = plt.figure(figsize=(7.0, 2.8))
    gs = GridSpec(1, 3, figure=fig, width_ratios=[1.1, 1.2, 1.1], wspace=0.55)
    ax = fig.add_subplot(gs[0]); ax.axis("off"); ax.set_xlim(0, 10); ax.set_ylim(0, 10)
    ax.text(5, 9.3, "Same reads, four pipelines", ha="center", fontsize=9, fontweight="bold")
    for i, p in enumerate(GENE_PIPELINES):
        y = 7.2 - i * 1.9
        ax.add_patch(FancyBboxPatch((1.0, y - 0.65), 8, 1.3, boxstyle="round,pad=0.1", fc=PIPE_COLOURS[p] + "40",
                                    ec=PIPE_COLOURS[p], lw=0.8))
        ax.text(5, y, p, ha="center", va="center", fontsize=8)
    ax = fig.add_subplot(gs[1])
    if len(comp):
        col = "fraction_nuclear" if "fraction_nuclear" in comp else "fraction"
        cats = ["lncRNA", "Transcribed pseudogene", "misc small RNA", "snRNA"]
        med = comp.groupby(["pipeline", "category"])[col].median().unstack() * 100
        for i, p in enumerate(GENE_PIPELINES):
            if p in med.index:
                v = med.loc[p].reindex(cats).to_numpy()
                ax.barh(np.arange(len(cats)) + dodge(4, 0.64)[i], np.where(v > 0, v, np.nan), height=0.16,
                        color=PIPE_COLOURS[p])
        ax.set_xscale("log")
        ax.set_yticks(range(len(cats))); ax.set_yticklabels([CAT_SHORT.get(c, c) for c in cats], fontsize=8)
        ax.invert_yaxis()
        ax.set_xlabel("Share of fragments (%)", fontsize=8)
        ax.set_title("Non-coding RNA signal differs", fontsize=9, fontweight="bold")
    ax = fig.add_subplot(gs[2])
    if len(jac):
        s = jac[jac.rna_class.isin(["Protein-coding", "lncRNA"])]
        m = s.groupby("rna_class")["jaccard"].median().reindex(["Protein-coding", "lncRNA"])
        ax.bar([0, 1], m.to_numpy(), color=[CAT_COLOURS["Protein-coding"], CAT_COLOURS["lncRNA"]], width=0.6)
        ax.set_xticks([0, 1]); ax.set_xticklabels(["Protein-\ncoding", "lncRNA"], fontsize=8)
        ax.set_ylim(0, 1)
        ax.set_ylabel("DE overlap between\npipelines (Jaccard)", fontsize=8)
        ax.set_title("So do DE calls", fontsize=9, fontweight="bold")
    save_plos(fig, FD / "Graphical_abstract")
    plt.close(fig)


def main():
    for f in (fig1, fig2, fig3, fig4, fig5, fig6, fig7, figS1, figS2, figS3, figS4, figS5, figS6, figS7, figS8,
              graphical_abstract):
        try:
            f()
        except Exception as e:  # keep going; report which figure failed
            log.error(f"{f.__name__} failed: {e!r}")
            import traceback
            traceback.print_exc()


if __name__ == "__main__":
    main()
