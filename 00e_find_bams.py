#!/usr/bin/env python3
"""00e - Find the STAR BAMs of each cohort and point the config at them.

  python 00e_find_bams.py            # report only
  python 00e_find_bams.py --apply    # update config_ncbench.yaml (a backup .bak is written first)

Searches each cohort's project folder (e.g. TAA_4vs4/) for *.markdup.sorted.bam outside nf-core
work/ folders, and reports every folder with the samples it holds. With --apply:
  * bam_dir  -> the folder holding the most samples (both groups preferred)
  * for a cohort whose current STAR-Salmon folder lacks samples that the BAM folder has
    (GSE202267 controls), STAR-Salmon and star_logs move to that run, and STAR-HTSeq output goes to
    a new folder inside it, so all samples of the cohort come from one STAR run.
"""
import os
import shutil
import sys
from collections import defaultdict

import yaml

from ncb_common import load_config, harmonise_sample, group_of

CHAPTER = "14th_May_2026_Final_Bioinformatics_chapter"


def project_root(paths):
    for p in paths:
        parts = p.split(os.sep)
        if CHAPTER in parts:
            i = parts.index(CHAPTER)
            return os.sep.join(parts[:i + 2])
    return os.path.commonpath(paths)


def main():
    cfg = load_config()
    raw = yaml.safe_load(open(cfg["_config_path"]))
    changed = False
    for ds, d in cfg["datasets"].items():
        srcs = [x for v in d["sources"].values() for x in v]
        root = project_root(srcs)
        found = defaultdict(set)
        for dp, dn, fn in os.walk(root, followlinks=False):
            dn[:] = [x for x in dn if x not in ("work", ".nextflow")]
            for f in fn:
                if f.endswith(".markdup.sorted.bam"):
                    s = harmonise_sample(f)
                    full = os.path.join(dp, f)
                    if s and os.path.exists(full):          # skips broken symlinks
                        found[dp].add(s)
        print(f"== {ds}  (searched {root})")
        if not found:
            print("   no BAMs found - strand check and featureCounts will skip this cohort")
            continue
        for dp, ss in sorted(found.items(), key=lambda x: -len(x[1])):
            g = defaultdict(int)
            for s in ss:
                g[group_of(s)] += 1
            print(f"   {len(ss):2d} BAMs ({', '.join(f'{k} {v}' for k, v in sorted(g.items()))})  {dp}")
        best = max(found, key=lambda k: (len({group_of(s) for s in found[k]}), len(found[k])))
        if "--apply" not in sys.argv:
            continue
        if raw["datasets"][ds].get("bam_dir") != best:
            raw["datasets"][ds]["bam_dir"] = best
            changed = True
            print(f"   bam_dir -> {best}")
        # same-run rule: if the BAM folder holds samples the STAR-Salmon folder lacks, use that run
        cur = d["sources"].get("STAR-Salmon", [None])[0]
        cur_s = set()
        if cur and os.path.isdir(cur):
            for x in os.listdir(cur):
                s = harmonise_sample(x)
                if s and (os.path.exists(os.path.join(cur, x, "quant.sf")) or
                          os.path.exists(os.path.join(cur, x, f"{x}.quant.sf"))):
                    cur_s.add(s)
        wanted = {s for s in found[best] if group_of(s) in d.get("groups", ["Normal", "Disease"])}
        if cur != best and not wanted <= cur_s:
            new_ht = os.path.join(best, "HTSeq_geneid_ncbench")
            raw["datasets"][ds]["sources"]["STAR-Salmon"] = [best]
            raw["datasets"][ds]["star_logs"] = [os.path.join(best, "log")]
            raw["datasets"][ds]["sources"]["STAR-HTSeq"] = [new_ht]
            changed = True
            print(f"   STAR-Salmon -> {best}\n   star_logs   -> {best}/log\n   STAR-HTSeq  -> {new_ht} "
                  f"(run: nohup bash 00b_htseq_missing.sh {ds} > 00b.out 2>&1 &)")
    if changed:
        p = cfg["_config_path"]
        shutil.copy(p, p + ".bak")
        yaml.safe_dump(raw, open(p, "w"), sort_keys=False)
        print(f"\nconfig updated ({p}; previous version in {p}.bak)")
    elif "--apply" in sys.argv:
        print("\nconfig already up to date")


if __name__ == "__main__":
    main()
