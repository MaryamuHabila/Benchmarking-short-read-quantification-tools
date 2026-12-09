#!/usr/bin/env python3
"""13b - Extra values for the PLOS ONE text, added to tables/manuscript_numbers.tsv.

Reads only tables/ (no cache, no pipeline folders), so it runs on a laptop copy of the results:
  NCB_OUTDIR=../results python 13b_numbers_extra.py

Adds (existing keys are kept unless listed here):
  N_USED_<ds>_DIS / _NOR, N_USED_<ds>, N_USED_ALL   samples actually loaded for the contrasts
  RSEQC_REV_<ds> (+ _MIN, _MAX)                      RSeQC infer_experiment, % reverse of stranded fragments
  RHO_<cat>_EMPAIRS / _HTPAIRS                       per-gene rho, median over EM-EM / HTSeq-EM pairs
  LT07_<cat>_EMPAIRS / _HTPAIRS                      % genes with rho < 0.7, same split
  MM_DONE                                            yes / no (featureCounts control tables present)
"""
import numpy as np
import pandas as pd

from ncb_common import load_config, log, tables_dir

cfg = load_config()
TD = tables_dir(cfg)
DS = list(cfg["datasets"])
FOCUS = cfg.get("focus_contrast")
EM = ["STAR-RSEM", "STAR-Salmon", "Salmon"]
CK = {"Protein-coding": "PC", "lncRNA": "LNC", "Pseudogene": "PSEUDO", "snRNA": "SNRNA",
      "misc small RNA": "MISC", "miRNA": "MIRNA", "snoRNA/scaRNA": "SNO"}
NEW = {}


def T(name):
    p = TD / name
    if not p.exists() or p.stat().st_size < 2:
        return pd.DataFrame()
    try:
        return pd.read_csv(p, sep="\t", low_memory=False)
    except pd.errors.EmptyDataError:
        return pd.DataFrame()


def put(k, v, kind):
    if v is None or (isinstance(v, float) and not np.isfinite(v)):
        return
    NEW[k] = (f"{int(round(v)):,}" if kind == "int" else f"{v:.1f}" if kind == "pct" else f"{v:.2f}")


# ---- samples actually used ----
sl = T("T_samples_loaded.tsv")
if len(sl):
    used_groups = {ds: set(d.get("groups", ["Normal", "Disease"])) for ds, d in cfg["datasets"].items()}
    tot = 0
    for ds in DS:
        s = sl[sl.dataset == ds]["sample"].drop_duplicates().astype(str)
        dis = int(s.str.startswith("Disease").sum()) if "Disease" in used_groups[ds] else 0
        nor = int(s.str.startswith("Normal").sum()) if "Normal" in used_groups[ds] else 0
        put(f"N_USED_{ds}_DIS", dis, "int"); put(f"N_USED_{ds}_NOR", nor, "int")
        put(f"N_USED_{ds}", dis + nor, "int")
        tot += dis + nor
    put("N_USED_ALL", tot, "int")

# ---- RSeQC infer_experiment (whole library) ----
ie = T("T_rseqc_infer_experiment.tsv")
if len(ie) and {"forward", "reverse"} <= set(ie.columns):
    ie["rev"] = 100 * ie["reverse"] / (ie["reverse"] + ie["forward"])
    for ds in DS:
        v = ie[ie.dataset == ds]["rev"].dropna()
        if len(v):
            put(f"RSEQC_REV_{ds}", v.median(), "pct")
            put(f"RSEQC_REV_{ds}_MIN", v.min(), "pct")
            put(f"RSEQC_REV_{ds}_MAX", v.max(), "pct")

# ---- agreement split by kind of pair ----
cp = T("T_conc_gene_pairs.tsv")
if len(cp):
    s = cp[cp.contrast == FOCUS] if FOCUS in set(cp.contrast) else cp
    for cat, k in CK.items():
        v = s[s.category == cat]
        em = v[v.pipe_a.isin(EM) & v.pipe_b.isin(EM)]
        ht = v[(v.pipe_a == "STAR-HTSeq") | (v.pipe_b == "STAR-HTSeq")]
        if len(em):
            put(f"RHO_{k}_EMPAIRS", em.median_gene_rho.median(), "r")
            put(f"LT07_{k}_EMPAIRS", em["pct_gene_rho_lt0.7"].median(), "pct")
        if len(ht):
            put(f"RHO_{k}_HTPAIRS", ht.median_gene_rho.median(), "r")
            put(f"LT07_{k}_HTPAIRS", ht["pct_gene_rho_lt0.7"].median(), "pct")

mm = TD / "T_mm_control_composition.tsv"
NEW["MM_DONE"] = "yes" if mm.exists() and mm.stat().st_size > 1 else "no"

# ---- merge ----
p = TD / "manuscript_numbers.tsv"
old = pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False)
old = old[~old.key.isin(NEW)]
add = pd.DataFrame({"key": list(NEW), "value": list(NEW.values()), "source": "13b_numbers_extra"})
pd.concat([old, add]).to_csv(p, sep="\t", index=False)
log.info(f"13b: {len(NEW)} values written to {p}")
for k in sorted(NEW):
    log.info(f"  {k} = {NEW[k]}")
