#!/usr/bin/env bash
# Build the final PLOS ONE package from a results folder.
#   NCB_OUTDIR=../results bash run_plosone.sh
set -euo pipefail
cd "$(dirname "$0")"
python3 12_figures.py          # figures from tables/
python3 13b_numbers_extra.py   # extra values in manuscript_numbers.tsv
python3 15_plosone.py          # submission/PLOSONE_final/
python3 16_release.py          # FINAL_PACKAGE/
OUT="${NCB_OUTDIR:-$(python3 -c 'from ncb_common import load_config; print(load_config()["outdir"])')}"
( cd "$OUT" && rm -f FINAL_PACKAGE.zip && zip -qr FINAL_PACKAGE.zip FINAL_PACKAGE )
echo "done: $OUT/FINAL_PACKAGE/  (read README_START_HERE.md)   and   $OUT/FINAL_PACKAGE.zip"
