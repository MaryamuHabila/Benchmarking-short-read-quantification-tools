#!/usr/bin/env python3
"""00d - Library strandedness from the STAR BAMs, nuclear genes and mitochondrial genome separately.

Why: nf-core/rnaseq reported "8/8 samples failed strandedness check" for GSE202267. Its check
pools every read. In GSE202267 about 70% of assigned fragments are mitochondrial rRNA, and the
mitochondrial genome is transcribed from both strands, so a pooled check can fail even when
the nuclear library is correctly reverse-stranded. This script tells the two apart.

Method: for each BAM, uniquely aligned (NH=1), properly paired, primary read 1 alignments are
sampled from every nuclear chromosome and from MT. Each read is placed in a 1 kb genome bin
that is covered by gene bodies (protein-coding, lncRNA, mitochondrial) of one strand only.
fraction_reverse = share of read 1 alignments on the strand opposite the gene (dUTP / ISR).
Verdict per sample: >= 0.80 reverse, <= 0.20 forward, 0.40-0.60 unstranded, otherwise mixed.

Output: tables/T_strandedness.tsv (one row per BAM and compartment) and a printed summary.
Needs pysam (pip install pysam) and cache/gene_annotation.tsv.gz from 01_annotation.py.
Runtime: about 1 min per BAM.
"""
import glob
import os
import sys

import numpy as np
import pandas as pd

from ncb_common import (load_config, log, load_gene_annot, write_table, harmonise_sample, sid, bam_dir)

BIN = 1000
N_NUCLEAR_PER_CHROM = 15000
N_MT = 60000


def strand_bins(ga):
    keep = ga[ga["category"].isin(["Protein-coding", "lncRNA", "Mitochondrial"]) | (ga["chrom"].astype(str) == "MT")]
    bins = {}
    for chrom, g in keep.groupby(keep["chrom"].astype(str)):
        n = int(g["end"].max() // BIN) + 2
        a = np.zeros(n, dtype=np.int8)
        for st, en, sd in zip(g["start"].to_numpy() // BIN, g["end"].to_numpy() // BIN, g["strand"].to_numpy()):
            a[st:en + 1] |= (1 if sd == "+" else 2)
        bins[chrom] = a
    return bins


def sample_bam(path, bins, pysam):
    bam = pysam.AlignmentFile(path, "rb")
    refs = set(bam.references)
    out = {"nuclear": [0, 0], "MT": [0, 0]}   # [reverse, forward]
    for chrom, a in bins.items():
        ref = chrom if chrom in refs else ("chr" + chrom if "chr" + chrom in refs else
                                           ("chrM" if chrom == "MT" and "chrM" in refs else None))
        if ref is None:
            continue
        comp = "MT" if chrom == "MT" else "nuclear"
        if comp == "nuclear" and not (chrom.isdigit() or chrom in ("X", "Y")):
            continue
        cap = N_MT if comp == "MT" else N_NUCLEAR_PER_CHROM
        n = 0
        for r in bam.fetch(ref):
            if r.is_secondary or r.is_supplementary or r.is_unmapped or not r.is_read1 or not r.is_proper_pair:
                continue
            if r.has_tag("NH") and r.get_tag("NH") != 1:
                continue
            b = r.reference_start // BIN
            if b >= len(a) or a[b] not in (1, 2):
                continue
            gene_plus = a[b] == 1
            reverse = (gene_plus and r.is_reverse) or ((not gene_plus) and not r.is_reverse)
            out[comp][0 if reverse else 1] += 1
            n += 1
            if n >= cap:
                break
    bam.close()
    return out


def verdict(f):
    if f != f:
        return "no reads"
    if f >= 0.8:
        return "reverse"
    if f <= 0.2:
        return "forward"
    if 0.4 <= f <= 0.6:
        return "unstranded"
    return "mixed"


def main():
    try:
        import pysam
    except ImportError:
        sys.exit("pysam missing: pip install pysam  (inside the ncbench environment)")
    cfg = load_config()
    ga = load_gene_annot(cfg)
    bins = strand_bins(ga)
    rows = []
    for ds in cfg["datasets"]:
        d = bam_dir(cfg, ds)
        if not d or not os.path.isdir(d):
            log.warning(f"{ds}: BAM folder not found ({d})")
            continue
        for f in sorted(glob.glob(os.path.join(d, "*.markdup.sorted.bam"))):
            s = harmonise_sample(os.path.basename(f))
            if s is None:
                continue
            res = sample_bam(f, bins, pysam)
            for comp, (rv, fw) in res.items():
                tot = rv + fw
                fr = rv / tot if tot else np.nan
                rows.append(dict(dataset=ds, sample=s, sid=sid(ds, s), compartment=comp, reads=tot,
                                 fraction_reverse=fr, verdict=verdict(fr), bam=f))
            log.info(f"{ds} {s}: nuclear {res['nuclear']}, MT {res['MT']}")
    tab = pd.DataFrame(rows)
    write_table(tab, cfg, "T_strandedness.tsv")
    if len(tab):
        summ = tab.pivot_table(index=["dataset", "sample"], columns="compartment", values="fraction_reverse").round(3)
        print("\nfraction of read 1 alignments antisense to the gene (1 = reverse-stranded, 0.5 = unstranded)")
        print(summ.to_string())
        nuc = tab[tab.compartment == "nuclear"]
        bad = nuc[nuc.verdict != "reverse"]
        if len(bad):
            print("\nWARNING: nuclear reads are NOT reverse-stranded in:\n" + bad[["dataset", "sample", "fraction_reverse",
                                                                                   "verdict"]].to_string(index=False))
            print("All four pipelines were run as 'reverse'. Re-run those samples with strandedness 'auto' "
                  "before using them in the benchmark.")
        else:
            print("\nAll nuclear libraries are reverse-stranded: the stranded settings used by every pipeline are correct.")


if __name__ == "__main__":
    main()
