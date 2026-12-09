#!/bin/bash
# 00c - multi-mapping control: featureCounts on the same STAR BAMs, unique-only and -M --fraction.
#   nohup bash 00c_featurecounts_multimap.sh > 00c.out 2>&1 &
# BAM folders = bam_dir of each cohort in config_ncbench.yaml (set by 00e_find_bams.py --apply).
# Output paths = featurecounts: in the config. Cohorts without BAMs are skipped, not fatal.
set -uo pipefail
shopt -s nullglob
cd "$(dirname "$0")"
CFG=${NCB_CONFIG:-config_ncbench.yaml}
command -v featureCounts >/dev/null || { echo "featureCounts not found: conda install -c bioconda subread"; exit 1; }
GTF=$(python -c "import yaml;print(yaml.safe_load(open('$CFG'))['gtf'])")
python -c "
import yaml; c=yaml.safe_load(open('$CFG'))
for ds,d in c['datasets'].items():
    f=c.get('featurecounts',{}).get(ds)
    if f: print(ds, d.get('bam_dir',''), f['unique'], f['fractional'])" |
while read -r DS BAMDIR FU FF; do
  BB=("$BAMDIR"/*.markdup.sorted.bam)
  if [ ${#BB[@]} -eq 0 ]; then echo "== $DS: no BAMs in $BAMDIR - skipped"; continue; fi
  mkdir -p "$(dirname "$FU")"
  echo "== $DS: ${#BB[@]} BAMs  $(date +%T)"
  [ -s "$FU" ] || featureCounts -T 8 -p --countReadPairs -s 2 -t exon -g gene_id -a "$GTF" \
        -o "$FU" "${BB[@]}" 2> "${FU%.txt}.log" || echo "   unique run FAILED - see ${FU%.txt}.log"
  [ -s "$FF" ] || featureCounts -T 8 -p --countReadPairs -s 2 -t exon -g gene_id -M --fraction -a "$GTF" \
        -o "$FF" "${BB[@]}" 2> "${FF%.txt}.log" || echo "   fractional run FAILED - see ${FF%.txt}.log"
done
echo "done $(date +%T)"
