#!/usr/bin/env python3
"""00a - Check every input path before the long run. Prints, per dataset, pipeline and group,
how many samples were found, and stops (exit 1) if a configured folder is missing.

  python 00a_preflight.py
"""
import glob
import os
import sys

from ncb_common import load_config, harmonise_sample, group_of, bam_dir

PATTERNS = {"STAR-HTSeq": "*_counts.txt", "STAR-RSEM": "*.genes.results", "STAR-Salmon": "*/quant.sf",
            "Salmon": "*/quant.sf"}


def main():
    cfg = load_config()
    bad = False
    print(f"config: {cfg['_config_path']}\noutdir: {cfg['outdir']}\n")
    if not os.path.exists(cfg["gtf"]):
        print(f"MISSING GTF {cfg['gtf']}"); bad = True
    for ds, d in cfg["datasets"].items():
        print(f"== {ds}  (groups used: {', '.join(d.get('groups', []))})")
        for p, dirs in d["sources"].items():
            for dd in dirs:
                if not os.path.isdir(dd):
                    print(f"  {p:12s} MISSING FOLDER {dd}"); bad = True; continue
                files = glob.glob(os.path.join(dd, PATTERNS[p])) + (glob.glob(os.path.join(dd, "*/*.quant.sf"))
                                                                     if "Salmon" in p else [])
                found = {}
                incomplete = []
                for f in files:
                    name = os.path.basename(os.path.dirname(f)) if "Salmon" in p else os.path.basename(f)
                    s = harmonise_sample(name)
                    if s is None or group_of(s) not in d.get("groups", ["Normal", "Disease"]):
                        continue
                    if p == "STAR-HTSeq" and "__alignment_not_unique" not in open(f).read()[-2000:]:
                        incomplete.append(s)
                        continue
                    found.setdefault(group_of(s), set()).add(s)
                txt = ", ".join(f"{g}: {len(v)}" for g, v in sorted(found.items())) or "none"
                print(f"  {p:12s} {txt}" + (f"   INCOMPLETE: {', '.join(sorted(incomplete))}" if incomplete else ""))
        b = bam_dir(cfg, ds)
        nb = len(glob.glob(os.path.join(b, "*.markdup.sorted.bam"))) if b and os.path.isdir(b) else 0
        print(f"  {'BAMs':12s} {nb} in {b}")
    fc = cfg.get("featurecounts") or {}
    print("\nfeatureCounts control: " + ", ".join(
        f"{ds} {'ready' if all(os.path.exists(v) for v in f.values()) else 'not run'}" for ds, f in fc.items()))
    print("\nContrasts:")
    for c, v in cfg["contrasts"].items():
        print(f"  {c}: {v['disease']} vs {v['normal']}")
    if bad:
        sys.exit("\npreflight found missing inputs (above)")
    print("\npreflight OK")


if __name__ == "__main__":
    main()
