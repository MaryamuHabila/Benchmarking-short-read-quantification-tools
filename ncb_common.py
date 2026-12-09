"""Shared helpers for the ncbench short-read quantification benchmark.

Every analysis script imports this module. It holds:
  * config loading (one YAML file; path in $NCB_CONFIG or ./config_ncbench.yaml)
  * sample-name harmonisation and group assignment
  * readers for nf-core/rnaseq outputs (HTSeq, STAR-RSEM, STAR-Salmon, Salmon)
  * the RNA-category scheme used everywhere (Ensembl 115 biotypes -> categories)
  * plotting style and a PLOS-compliant TIFF writer

Written for Python >= 3.10, pandas 2.x/3.x, numpy 2.x, matplotlib >= 3.8.
"""
from __future__ import annotations

import glob
import json
import logging
import math
import os
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s",
                    datefmt="%H:%M:%S")
log = logging.getLogger("ncbench")
logging.getLogger("fontTools").setLevel(logging.WARNING)
logging.getLogger("matplotlib").setLevel(logging.WARNING)

# ----------------------------------------------------------------------------
# Pipelines (order = plotting order everywhere)
# ----------------------------------------------------------------------------
GENE_PIPELINES = ["STAR-HTSeq", "STAR-RSEM", "STAR-Salmon", "Salmon"]
TX_PIPELINES = ["STAR-RSEM", "STAR-Salmon", "Salmon"]

# Okabe-Ito colour-blind-safe palette; one colour per pipeline, reused in every panel.
PIPE_COLOURS = {
    "STAR-HTSeq": "#E69F00",   # orange  - genome-based counting
    "STAR-RSEM": "#0072B2",    # blue    - genome alignment projected to transcriptome + EM
    "STAR-Salmon": "#56B4E9",  # sky     - same alignments, Salmon EM
    "Salmon": "#009E73",       # green   - selective alignment to transcriptome (+ genome decoys)
}
PIPE_MARKERS = {"STAR-HTSeq": "s", "STAR-RSEM": "o", "STAR-Salmon": "D", "Salmon": "^"}
PIPE_SHORT = {"STAR-HTSeq": "HTSeq", "STAR-RSEM": "RSEM", "STAR-Salmon": "STAR-Sal", "Salmon": "Salmon"}

# ----------------------------------------------------------------------------
# RNA categories (gene level). Ensembl 115 gene_biotype -> analysis category.
# ----------------------------------------------------------------------------
CATEGORY_ORDER = [
    "Protein-coding", "lncRNA",
    "Processed pseudogene", "Unprocessed pseudogene", "Transcribed pseudogene",
    "miRNA", "snoRNA/scaRNA", "snRNA", "misc small RNA",
    "Mitochondrial", "Other",
]
# Categories shown in the main figures (pseudogenes pooled there; split in supplement)
MAIN_CATEGORIES = ["Protein-coding", "lncRNA", "Pseudogene", "miRNA", "snoRNA/scaRNA", "snRNA", "misc small RNA"]

CAT_COLOURS = {
    "Protein-coding": "#4D4D4D", "lncRNA": "#CC79A7", "Pseudogene": "#D55E00",
    "Processed pseudogene": "#D55E00", "Unprocessed pseudogene": "#F0A070",
    "Transcribed pseudogene": "#A0430A", "miRNA": "#0072B2", "snoRNA/scaRNA": "#56B4E9",
    "snRNA": "#009E73", "misc small RNA": "#F0E442", "Mitochondrial": "#999999", "Other": "#DDDDDD",
}


def biotype_to_category(bt: str) -> str:
    if bt is None or (isinstance(bt, float) and math.isnan(bt)):
        return "Other"
    bt = str(bt)
    if bt == "protein_coding":
        return "Protein-coding"
    if bt in ("lncRNA", "lincRNA", "antisense", "sense_intronic", "sense_overlapping",
              "3prime_overlapping_ncRNA", "bidirectional_promoter_lncRNA", "macro_lncRNA",
              "non_coding", "processed_transcript"):
        return "lncRNA"
    if bt == "miRNA":
        return "miRNA"
    if bt in ("snoRNA", "scaRNA"):
        return "snoRNA/scaRNA"
    if bt == "snRNA":
        return "snRNA"
    if bt in ("misc_RNA", "vault_RNA", "Y_RNA", "ribozyme", "sRNA", "scRNA", "vaultRNA"):
        return "misc small RNA"
    if bt.startswith("Mt_"):
        return "Mitochondrial"
    if bt.startswith("transcribed_") and bt.endswith("pseudogene"):
        return "Transcribed pseudogene"
    if bt in ("processed_pseudogene", "translated_processed_pseudogene"):
        return "Processed pseudogene"
    if bt.endswith("pseudogene") and bt != "rRNA_pseudogene":
        return "Unprocessed pseudogene"
    return "Other"


def main_category(cat: str) -> str:
    return "Pseudogene" if cat.endswith("pseudogene") else cat


# Transcript-level categories (transcript_biotype)
TX_CATEGORY_ORDER = ["Protein-coding", "lncRNA", "Retained intron", "NMD",
                     "CDS not defined", "Pseudogene", "Small RNA", "Other"]


def tx_biotype_to_category(bt: str) -> str:
    bt = str(bt)
    if bt == "protein_coding":
        return "Protein-coding"
    if bt == "lncRNA":
        return "lncRNA"
    if bt == "retained_intron":
        return "Retained intron"
    if bt in ("nonsense_mediated_decay", "non_stop_decay"):
        return "NMD"
    if bt in ("protein_coding_CDS_not_defined", "processed_transcript"):
        return "CDS not defined"
    if bt.endswith("pseudogene"):
        return "Pseudogene"
    if bt in ("miRNA", "snoRNA", "scaRNA", "snRNA", "misc_RNA", "vault_RNA", "ribozyme", "sRNA", "scRNA", "Y_RNA"):
        return "Small RNA"
    return "Other"


TX_CAT_COLOURS = {"Protein-coding": "#4D4D4D", "lncRNA": "#CC79A7", "Retained intron": "#E69F00",
                  "NMD": "#56B4E9", "CDS not defined": "#009E73", "Pseudogene": "#D55E00",
                  "Small RNA": "#0072B2", "Other": "#BBBBBB"}

# ----------------------------------------------------------------------------
# Config
# ----------------------------------------------------------------------------

def load_config(path: str | None = None) -> dict:
    path = path or os.environ.get("NCB_CONFIG") or str(Path(__file__).with_name("config_ncbench.yaml"))
    with open(path) as fh:
        cfg = yaml.safe_load(fh)
    cfg["_config_path"] = path
    if os.environ.get("NCB_OUTDIR"):          # e.g. run 12/13b/15 on a laptop copy of the results
        cfg["outdir"] = os.path.abspath(os.environ["NCB_OUTDIR"])
    cfg.setdefault("threads", 4)
    cfg.setdefault("detect_min_count", 10)
    cfg.setdefault("de_padj", 0.05)
    cfg.setdefault("de_lfc", 1.0)
    cfg.setdefault("null_splits", 20)
    cfg.setdefault("seed", 20261207)
    return cfg


def outdir(cfg: dict, *parts: str) -> Path:
    p = Path(cfg["outdir"]).joinpath(*parts)
    p.mkdir(parents=True, exist_ok=True)
    return p


def tables_dir(cfg):
    return outdir(cfg, "tables")


def figs_dir(cfg):
    return outdir(cfg, "figures")


def cache_dir(cfg):
    return outdir(cfg, "cache")


# ----------------------------------------------------------------------------
# Sample names
# ----------------------------------------------------------------------------
_NORMAL_RE = re.compile(r"(?i)^(?:normal|control|ctrl|donor)[A-Za-z_]*?(\d+)$")
_DISEASE_RE = re.compile(r"(?i)^(?:disease|taad|taa|ad|patient|case)[A-Za-z_]*?(\d+)$")


def harmonise_sample(name: str) -> str | None:
    """Map pipeline-specific sample names onto Normal<n> / Disease<n>.

    NormalTAA1 -> Normal1, Normal1 -> Normal1, TAAD10 -> Disease10, TAA3 -> Disease3,
    Disease4 -> Disease4. Returns None for folder names that are not samples
    (e.g. 'Salmon_quant_foles_noraml4', 'deseq2_qc').
    """
    base = os.path.basename(str(name))
    for suf in (".markdup.sorted.bam", "_counts.txt", ".genes.results", ".isoforms.results",
                ".quant.sf", ".Log.final.out", ".cnt", ".stat"):
        if base.endswith(suf):
            base = base[: -len(suf)]
    m = _NORMAL_RE.match(base)
    if m:
        return f"Normal{int(m.group(1))}"
    m = _DISEASE_RE.match(base)
    if m:
        return f"Disease{int(m.group(1))}"
    return None


def group_of(sample: str) -> str:
    return "Normal" if sample.startswith("Normal") else "Disease"


def sid(dataset: str, sample: str) -> str:
    """Globally unique sample id used in every matrix: GSE147026:Normal1."""
    return f"{dataset}:{sample}"


def strip_version(x: str) -> str:
    x = str(x)
    if x.startswith(("ENSG", "ENST")) and "." in x and "_PAR_Y" not in x:
        return x.split(".")[0]
    return x


# ----------------------------------------------------------------------------
# Annotation tables (written by 01_annotation.py)
# ----------------------------------------------------------------------------

def load_gene_annot(cfg) -> pd.DataFrame:
    p = cache_dir(cfg) / "gene_annotation.tsv.gz"
    if not p.exists():
        sys.exit(f"{p} missing: run 01_annotation.py first")
    g = pd.read_csv(p, sep="\t", index_col=0)
    g["main_category"] = g["category"].map(main_category)
    for c in ("context", "host_gene_id", "host_gene_name"):
        if c in g:
            g[c] = g[c].fillna("")
    return g


def load_tx_annot(cfg) -> pd.DataFrame:
    p = cache_dir(cfg) / "transcript_annotation.tsv.gz"
    if not p.exists():
        sys.exit(f"{p} missing: run 01_annotation.py first")
    return pd.read_csv(p, sep="\t", index_col=0, low_memory=False, dtype={"tsl": str})


# ----------------------------------------------------------------------------
# Quantification matrices (written by 02_load_quant.py)
# ----------------------------------------------------------------------------

def mat_path(cfg, level: str, kind: str, pipeline: str) -> Path:
    return cache_dir(cfg) / f"{level}_{kind}__{pipeline}.tsv.gz"


def load_matrix(cfg, level: str, kind: str, pipeline: str) -> pd.DataFrame | None:
    p = mat_path(cfg, level, kind, pipeline)
    if not p.exists():
        return None
    return pd.read_csv(p, sep="\t", index_col=0)


def samples_for(cfg, dataset: str, group: str | None = None, cols=None) -> list[str]:
    """Sample ids of one dataset (optionally one group) present in `cols`."""
    ds = cfg["datasets"][dataset]
    keep_groups = ds.get("groups", ["Normal", "Disease"])
    out = []
    for c in cols:
        d, s = c.split(":", 1)
        if d != dataset:
            continue
        g = group_of(s)
        if g not in keep_groups:
            continue
        if group and g != group:
            continue
        out.append(c)
    return sorted(out, key=lambda x: (group_of(x.split(":")[1]), int(re.sub(r"\D", "", x.split(":")[1]) or 0)))


def contrast_samples(cfg, cname: str, cols) -> tuple[list[str], list[str]]:
    c = cfg["contrasts"][cname]
    dis = samples_for(cfg, c["disease"][0], c["disease"][1], cols)
    nor = samples_for(cfg, c["normal"][0], c["normal"][1], cols)
    return dis, nor


def available_contrasts(cfg, pipelines=GENE_PIPELINES, level="gene"):
    """Contrasts for which every listed pipeline has >=2 samples in each group."""
    ok = []
    for cname in cfg.get("contrasts", {}):
        good = True
        for p in pipelines:
            m = load_matrix(cfg, level, "counts", p)
            if m is None:
                good = False
                break
            d, n = contrast_samples(cfg, cname, m.columns)
            if len(d) < 2 or len(n) < 2:
                good = False
                break
        if good:
            ok.append(cname)
    return ok


def de_focus_contrasts(cfg) -> list[str]:
    """Contrasts shown in the main DE figure: within-cohort comparisons (no batch confounding)."""
    cs = cfg.get("de_focus_contrasts") or list(cfg["contrasts"])[:2]
    return [c for c in cs if c in cfg["contrasts"]]


def candidate_contrasts(cfg) -> list[str]:
    """Contrasts that count as independent evidence for candidate ncRNAs (no shared disease samples)."""
    cs = cfg.get("candidate_contrasts") or list(cfg["contrasts"])
    return [c for c in cs if c in cfg["contrasts"]]


def bam_dir(cfg, dataset: str):
    d = cfg["datasets"][dataset]
    if d.get("bam_dir"):
        return d["bam_dir"]
    logs = d.get("star_logs") or []
    return str(Path(logs[0]).parent) if logs else None


def detected(mat: pd.DataFrame, samples: list[str], min_count: float, min_samples: int) -> pd.Series:
    return (mat[samples] >= min_count).sum(axis=1) >= min_samples


# ----------------------------------------------------------------------------
# Plot style (PLOS Computational Biology)
#   width 2.63-7.5 in, height <= 8.75 in, 300-600 dpi TIFF, LZW, Arial/Times 8-12 pt
# ----------------------------------------------------------------------------
PLOS_FULL_W = 7.0          # 178 mm: NAR Genomics & Bioinformatics double column; also inside PLOS 2.63-7.5 in
PLOS_ONE_HALF_W = 5.2
PLOS_COL_W = 3.5
PLOS_MAX_H = 8.75          # PLOS limit; NARGAB limit is 230 mm (9.06 in)


def set_style():
    import matplotlib as mpl
    mpl.use("Agg")
    import matplotlib.pyplot as plt  # noqa: F401
    mpl.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Liberation Sans", "Helvetica", "DejaVu Sans"],
        "font.size": 8, "axes.titlesize": 8, "axes.labelsize": 8,
        "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7,
        "axes.titlelocation": "left", "axes.titleweight": "regular",
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
        "xtick.major.size": 2.5, "ytick.major.size": 2.5,
        "xtick.direction": "out", "ytick.direction": "out",
        "legend.frameon": False, "legend.handlelength": 1.2, "legend.borderaxespad": 0.2,
        "lines.linewidth": 1.0, "patch.linewidth": 0.5,
        "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
        "savefig.dpi": 300, "figure.dpi": 100,
    })


def panel_letter(ax, letter, dx=-0.12, dy=1.04, size=10):
    ax.text(dx, dy, letter, transform=ax.transAxes, fontsize=size, fontweight="bold",
            va="bottom", ha="left")


def save_plos(fig, path_noext: Path, dpi: int = 300, also_png: bool = True, max_w: float = PLOS_FULL_W,
              also_pdf: bool = True):
    """Save a journal-ready figure: RGB TIFF (LZW, 300 dpi) + PNG preview + vector PDF.

    One file set satisfies PLOS (2.63-7.5 in wide, <= 8.75 in high, TIFF/EPS, <= 10 MB) and
    NAR Genomics and Bioinformatics (<= 178 mm wide, <= 230 mm high, editable PDF preferred).
    If tick labels push the tight bounding box past `max_w`, the figure is rescaled to fit.
    """
    from PIL import Image
    path_noext = Path(path_noext)
    path_noext.parent.mkdir(parents=True, exist_ok=True)
    png = path_noext.with_suffix(".png")
    fig.savefig(png, dpi=dpi, bbox_inches="tight", pad_inches=0.03, facecolor="white")
    im = Image.open(png).convert("RGB")
    for _ in range(4):  # tight bbox is not linear in figure size: shrink until it fits
        over = im.size[0] / dpi / max_w
        if over <= 1.0:
            break
        if over > 1.06:
            log.warning(f"{path_noext.name}: layout {over*max_w:.2f} in wide; rescaled - consider fixing labels")
        w, h = fig.get_size_inches()
        fig.set_size_inches(w / (over * 1.01), h / (over * 1.01))
        fig.savefig(png, dpi=dpi, bbox_inches="tight", pad_inches=0.03, facecolor="white")
        im = Image.open(png).convert("RGB")
    if also_pdf:
        fig.savefig(path_noext.with_suffix(".pdf"), bbox_inches="tight", pad_inches=0.03, facecolor="white")
    tif = path_noext.with_suffix(".tif")
    im.save(tif, compression="tiff_lzw", dpi=(dpi, dpi))
    im.save(png, dpi=(dpi, dpi))
    w_in, h_in = im.size[0] / dpi, im.size[1] / dpi
    mb = tif.stat().st_size / 1e6
    msg = f"saved {tif.name}: {w_in:.2f} x {h_in:.2f} in ({w_in*25.4:.0f} x {h_in*25.4:.0f} mm), {dpi} dpi, {mb:.1f} MB"
    if w_in > 7.5 + 1e-6 or w_in < 2.63 or h_in > PLOS_MAX_H + 1e-6 or mb > 10:
        log.warning(msg + "  <-- outside PLOS limits (2.63-7.5 in wide, <=8.75 in high, <=10 MB)")
    else:
        log.info(msg)
    if not also_png:
        png.unlink()
    return tif


def pipe_handles(pipes=GENE_PIPELINES):
    from matplotlib.lines import Line2D
    return [Line2D([0], [0], marker=PIPE_MARKERS[p], color="none", markerfacecolor=PIPE_COLOURS[p],
                   markeredgecolor="none", markersize=5, label=p) for p in pipes]


def fmt_k(x, pos=None):
    x = float(x)
    if abs(x) >= 1e6:
        return f"{x/1e6:.1f}M".replace(".0M", "M")
    if abs(x) >= 1e3:
        return f"{x/1e3:.1f}k".replace(".0k", "k")
    return f"{x:g}"


def write_table(df: pd.DataFrame, cfg, name: str, index=False):
    p = tables_dir(cfg) / name
    df.to_csv(p, sep="\t", index=index)
    log.info(f"table -> {p}")
    return p


# ----------------------------------------------------------------------------
# Differential expression (PyDESeq2, Wald test, no LFC shrinkage)
# ----------------------------------------------------------------------------

def run_pydeseq2(counts: pd.DataFrame, disease: list, normal: list, n_cpus: int = 4) -> pd.DataFrame:
    """counts: genes x samples (pre-filtered). Returns DESeq2 results indexed by gene.

    Fractional RSEM/Salmon counts are rounded (as DESeqDataSetFromTximport does).
    Works with PyDESeq2 0.4.x (design_factors) and >=0.5 (design formula).
    """
    import warnings
    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.ds import DeseqStats
    try:
        from pydeseq2.default_inference import DefaultInference
        inference = DefaultInference(n_cpus=n_cpus)
    except Exception:  # noqa: BLE001
        inference = None
    S = list(disease) + list(normal)
    X = counts[S].round().astype(int).T
    meta = pd.DataFrame({"condition": ["Disease"] * len(disease) + ["Normal"] * len(normal)}, index=S)
    kw = dict(counts=X, metadata=meta, refit_cooks=True, quiet=True)
    if inference is not None:
        kw["inference"] = inference
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        try:
            dds = DeseqDataSet(design="~condition", **kw)
        except TypeError:
            dds = DeseqDataSet(design_factors="condition", ref_level=["condition", "Normal"], **kw)
        dds.deseq2()
        skw = dict(contrast=["condition", "Disease", "Normal"], quiet=True)
        if inference is not None:
            skw["inference"] = inference
        st = DeseqStats(dds, **skw)
        st.summary()
    res = st.results_df.copy()
    res.index.name = "gene_id"
    return res
