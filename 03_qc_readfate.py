#!/usr/bin/env python3
"""03 — Where do the reads go? Read fate and count composition per pipeline.

Reads:
  STAR  <log>/<sample>.Log.final.out            input pairs, unique, multi, unmapped
  HTSeq __no_feature, __ambiguous, __alignment_not_unique, __too_low_aQual, __not_aligned
  RSEM  <dir>/<sample>.stat/<sample>.cnt         N0 (unalignable), N1 (alignable), N2 (filtered)
  Salmon <sample>/aux_info/meta_info.json       num_processed, num_mapped, decoy fragments
         <sample>/lib_format_counts.json        detected library type (strand check)
         <sample>/cmd_info.json                 index and libType actually used

Outputs (tables/):
  T_star_mapping.tsv      STAR alignment summary per sample
  T_readfate.tsv          fraction of input fragments assigned to annotated genes, per pipeline
  T_htseq_special.tsv     HTSeq unassigned categories as fraction of counted fragments
  T_salmon_runinfo.tsv    Salmon/STAR-Salmon mapping rate, library type, strand-consistency, index
  T_composition.tsv       share of assigned counts per RNA category, per sample and pipeline
"""
import glob
import json
import os
import re

import numpy as np
import pandas as pd

from ncb_common import (load_config, log, harmonise_sample, sid, write_table, load_gene_annot,
                        load_matrix, group_of, cache_dir, GENE_PIPELINES, CATEGORY_ORDER)

STAR_KEYS = {
    "Number of input reads": "input",
    "Uniquely mapped reads number": "unique",
    "Number of reads mapped to multiple loci": "multi",
    "Number of reads mapped to too many loci": "too_many",
    "Number of reads unmapped: too many mismatches": "unmapped_mismatch",
    "Number of reads unmapped: too short": "unmapped_short",
    "Number of reads unmapped: other": "unmapped_other",
    "Number of chimeric reads": "chimeric",
}


def parse_star(f):
    out = {}
    with open(f) as fh:
        for line in fh:
            if "|" not in line:
                continue
            k, v = [x.strip() for x in line.split("|", 1)]
            if k in STAR_KEYS:
                try:
                    out[STAR_KEYS[k]] = float(v.replace("%", ""))
                except ValueError:
                    pass
    return out


def parse_rsem_cnt(f):
    with open(f) as fh:
        a = fh.readline().split()
        b = fh.readline().split()
    N0, N1, N2, Ntot = map(float, a[:4])
    nU, nM, nUn = map(float, b[:3])
    return dict(rsem_unalignable=N0, rsem_alignable=N1, rsem_filtered=N2, rsem_total=Ntot,
                rsem_unique=nU, rsem_multi=nM)


def main():
    cfg = load_config()
    ga = load_gene_annot(cfg)

    # ---------- STAR ----------
    star = []
    for ds, d in cfg["datasets"].items():
        for ld in d.get("star_logs", []):
            for f in glob.glob(os.path.join(ld, "*.Log.final.out")):
                s = harmonise_sample(os.path.basename(f))
                if s is None or group_of(s) not in d.get("groups", ["Normal", "Disease"]):
                    continue
                r = parse_star(f)
                r.update(dataset=ds, sample=s, sid=sid(ds, s))
                star.append(r)
    star = pd.DataFrame(star).drop_duplicates("sid") if star else pd.DataFrame(columns=["sid", "input"])
    if len(star):
        for c in ("unique", "multi", "too_many"):
            star[f"pct_{c}"] = 100 * star[c] / star["input"]
        write_table(star, cfg, "T_star_mapping.tsv")
    inp = star.set_index("sid")["input"] if len(star) else pd.Series(dtype=float)

    # ---------- Salmon run info ----------
    sal = []
    for ds, d in cfg["datasets"].items():
        for pipe in ("STAR-Salmon", "Salmon"):
            for root in d["sources"].get(pipe, []):
                for sd in glob.glob(os.path.join(root, "*")):
                    s = harmonise_sample(os.path.basename(sd))
                    if s is None or not os.path.isdir(sd):
                        continue
                    if group_of(s) not in d.get("groups", ["Normal", "Disease"]):
                        continue
                    r = dict(dataset=ds, sample=s, sid=sid(ds, s), pipeline=pipe)
                    mi = os.path.join(sd, "aux_info", "meta_info.json")
                    if os.path.exists(mi):
                        m = json.load(open(mi))
                        for k in ("num_processed", "num_mapped", "percent_mapped", "num_decoy_fragments",
                                  "num_dovetail_fragments", "num_fragments_filtered_vm",
                                  "num_alignments_below_threshold_for_mapped_fragments_vm",
                                  "salmon_version", "library_types", "frag_length_mean", "frag_length_sd"):
                            if k in m:
                                r[k] = m[k] if not isinstance(m[k], list) else ",".join(map(str, m[k]))
                    lf = os.path.join(sd, "lib_format_counts.json")
                    if os.path.exists(lf):
                        m = json.load(open(lf))
                        r["expected_format"] = m.get("expected_format")
                        r["compatible_fragment_ratio"] = m.get("compatible_fragment_ratio")
                        r["strand_mapping_bias"] = m.get("strand_mapping_bias")
                        # paired-end keys ISF/ISR/OSF/... ; single-end SF/SR
                        sr = sum(float(v) for k2, v in m.items() if re.fullmatch(r"[IOM]?SR", k2))
                        sf = sum(float(v) for k2, v in m.items() if re.fullmatch(r"[IOM]?SF", k2))
                        r["fraction_SR"] = sr / (sr + sf) if (sr + sf) else np.nan
                    ci = os.path.join(sd, "cmd_info.json")
                    if os.path.exists(ci):
                        m = json.load(open(ci))
                        r["index"] = m.get("index", "")
                        r["libType"] = m.get("libType", "")
                        r["seqBias"] = "seqBias" in m
                        r["gcBias"] = "gcBias" in m
                    sal.append(r)
    sal = pd.DataFrame(sal)
    if len(sal):
        write_table(sal, cfg, "T_salmon_runinfo.tsv")
        if "fraction_SR" in sal:
            bad = sal[sal["fraction_SR"] < 0.8]
            if len(bad):
                log.warning("Salmon strand check: <80% of compatible fragments are reverse-stranded in:\n"
                            + bad[["dataset", "sample", "pipeline", "fraction_SR"]].to_string())

    # ---------- HTSeq specials ----------
    hs_p = cache_dir(cfg) / "htseq_special.tsv.gz"
    hs = pd.read_csv(hs_p, sep="\t", index_col=0) if hs_p.exists() else None
    fate = []
    gc = {p: load_matrix(cfg, "gene", "counts", p) for p in GENE_PIPELINES}
    if hs is not None and gc["STAR-HTSeq"] is not None:
        assigned = gc["STAR-HTSeq"].sum()
        hs2 = hs.copy()
        hs2.columns = [c.replace("__", "") for c in hs2.columns]
        hs2["assigned"] = assigned.reindex(hs2.index)
        tot = hs2.sum(axis=1)
        frac = hs2.div(tot, axis=0)
        frac.index.name = "sid"
        write_table(frac.reset_index(), cfg, "T_htseq_special.tsv")

    # ---------- Fraction of input fragments assigned to genes ----------
    for p, m in gc.items():
        if m is None:
            continue
        a = m.sum()
        for k, v in a.items():
            ds, s = k.split(":")
            denom = inp.get(k, np.nan)
            if p == "Salmon" and len(sal):
                row = sal[(sal["sid"] == k) & (sal["pipeline"] == "Salmon")]
                if len(row) and "num_processed" in row:
                    denom = float(row["num_processed"].iloc[0])
            fate.append(dict(dataset=ds, sample=s, sid=k, pipeline=p, assigned=v, input=denom,
                             frac_assigned=v / denom if denom and denom == denom else np.nan))
    fate = pd.DataFrame(fate)
    write_table(fate, cfg, "T_readfate.tsv")

    # ---------- composition ----------
    # fraction: share of all assigned fragments; fraction_nuclear: share after removing genes on the
    # mitochondrial genome (MT rRNA, tRNA and the 13 MT mRNAs), so that cohorts with incomplete
    # depletion of mitochondrial rRNA can be compared with the others.
    comp, mito = [], []
    cat = ga["category"]
    on_mt = ga["chrom"].astype(str).isin(["MT", "chrM"])
    for p, m in gc.items():
        if m is None:
            continue
        mcat = cat.reindex(m.index)
        by = m.groupby(mcat).sum()
        frac = by / by.sum()
        nuc = m[~on_mt.reindex(m.index).fillna(False).to_numpy()]
        byn = nuc.groupby(cat.reindex(nuc.index)).sum()
        fracn = byn / byn.sum()
        for c in frac.index:
            for k in frac.columns:
                ds, s = k.split(":")
                comp.append(dict(dataset=ds, sample=s, sid=k, pipeline=p, category=c,
                                 fraction=frac.loc[c, k], counts=by.loc[c, k],
                                 fraction_nuclear=fracn.loc[c, k] if c in fracn.index else np.nan))
        tot = m.sum()
        mt_all = m[on_mt.reindex(m.index).fillna(False).to_numpy()].sum()
        mt_rrna = m[ga["gene_biotype"].reindex(m.index).eq("Mt_rRNA").to_numpy()].sum()
        for k in m.columns:
            ds, s = k.split(":")
            mito.append(dict(dataset=ds, sample=s, sid=k, pipeline=p, assigned=tot[k],
                             pct_mt_genome=100 * mt_all[k] / tot[k] if tot[k] else np.nan,
                             pct_mt_rrna=100 * mt_rrna[k] / tot[k] if tot[k] else np.nan,
                             nuclear_assigned=tot[k] - mt_all[k]))
    write_table(pd.DataFrame(comp), cfg, "T_composition.tsv")
    write_table(pd.DataFrame(mito), cfg, "T_mito_share.tsv")

    # ---------- RSeQC infer_experiment written by nf-core (if present) ----------
    ie = []
    for ds, d in cfg["datasets"].items():
        roots = [os.path.dirname(x.rstrip("/")) for x in d.get("star_logs", [])]
        for r in roots:
            for f in glob.glob(os.path.join(r, "rseqc", "infer_experiment", "*.txt")):
                s = harmonise_sample(os.path.basename(f).split(".")[0])
                if s is None:
                    continue
                txt = open(f).read()
                v = dict(dataset=ds, sample=s, sid=sid(ds, s), file=f)
                m1 = re.search(r'"1\+\+,1--,2\+-,2-\+": ([0-9.]+)', txt)
                m2 = re.search(r'"1\+-,1-\+,2\+\+,2--": ([0-9.]+)', txt)
                mf = re.search(r"failed to determine: ([0-9.]+)", txt)
                if m1 and m2:
                    v.update(forward=float(m1.group(1)), reverse=float(m2.group(1)),
                             undetermined=float(mf.group(1)) if mf else np.nan)
                    ie.append(v)
    if ie:
        write_table(pd.DataFrame(ie).drop_duplicates("sid"), cfg, "T_rseqc_infer_experiment.tsv")


if __name__ == "__main__":
    main()
