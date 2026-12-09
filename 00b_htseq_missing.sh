#!/bin/bash
# 00b - HTSeq counts for every BAM of one cohort that has no complete count file.
#   nohup bash 00b_htseq_missing.sh GSE202267 > 00b.out 2>&1 &
# BAM folder = bam_dir in config_ncbench.yaml; output = the cohort's STAR-HTSeq folder in the config.
# Settings as HTSeq_geneid_Counts.sh: -s reverse, union, exon, gene_id, -r pos.
# A complete file ends with the __ counters; one without __alignment_not_unique is redone.
set -euo pipefail
shopt -s nullglob
cd "$(dirname "$0")"
DS=${1:-GSE202267}
CFG=${NCB_CONFIG:-config_ncbench.yaml}
read -r GTF BAMDIR OUT < <(python -c "
import yaml; c=yaml.safe_load(open('$CFG')); d=c['datasets']['$DS']
print(c['gtf'], d['bam_dir'], d['sources']['STAR-HTSeq'][0])")
mkdir -p "$OUT"
rm -f -- "$OUT/*_counts.txt.tmp" "$OUT/*_htseq.log"      # debris from the earlier run (literal '*' names)
BAMS=("$BAMDIR"/*.markdup.sorted.bam)
[ ${#BAMS[@]} -gt 0 ] || { echo "no *.markdup.sorted.bam in $BAMDIR - run: python 00e_find_bams.py"; exit 1; }
echo "$DS: ${#BAMS[@]} BAMs in $BAMDIR -> $OUT"
complete() { [ -s "$1" ] && grep -q "^__alignment_not_unique" "$1"; }
for BAM in "${BAMS[@]}"; do
  S=$(basename "$BAM" .markdup.sorted.bam)
  F="$OUT/${S}_counts.txt"
  if complete "$F"; then echo "$S complete"; continue; fi
  rm -f -- "$F"
  echo "HTSeq $S  $(date +%T)"
  ( htseq-count -f bam -r pos -s reverse --mode=union -t exon -i gene_id \
      "$BAM" "$GTF" > "$F.tmp" 2> "$OUT/${S}_htseq.log" && mv "$F.tmp" "$F" ) &
done
wait
echo "== check $(date +%T)"
for F in "$OUT"/*_counts.txt; do
  complete "$F" && echo "OK   $(basename "$F")  $(grep -v '^__' "$F" | awk '{s+=$2} END{print s}') assigned" \
                || echo "FAIL $(basename "$F")  (see ${F%_counts.txt}_htseq.log)"
done
