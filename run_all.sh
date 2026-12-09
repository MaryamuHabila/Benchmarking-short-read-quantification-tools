#!/bin/bash
# Run the whole benchmark.   conda activate ncbench; bash run_all.sh [first_step]
#   bash run_all.sh          everything (about 1.5-2 h; step 09 is the longest)
#   bash run_all.sh 08       restart from DE
#   bash run_all.sh 12       redraw figures and recompute the quoted values only
# Output: $outdir/{tables,figures,cache,logs,submission}
set -euo pipefail
cd "$(dirname "$0")"
export NCB_CONFIG=${NCB_CONFIG:-config_ncbench.yaml}
OUTDIR=$(python3 -c "import yaml;print(yaml.safe_load(open('$NCB_CONFIG'))['outdir'])")
mkdir -p "$OUTDIR/logs"
START=${1:-00}
STEPS="00a_preflight 01_annotation 00d_strand_check 02_load_quant 03_qc_readfate 04_detection
       05_discordance_features 05b_multimap_control 06_concordance 07_isoforms 08_de 09_null_precision
       10_de_consistency 11_vascular_panel 12_figures 13_numbers 13b_numbers_extra"
for S in $STEPS; do
  N=${S:0:2}
  # 00a/00d always run with a full run; with a later start they are skipped
  if [[ "$START" != "00" && "$N" < "$START" ]]; then continue; fi
  if [[ "$START" != "00" && "$N" == "00" ]]; then continue; fi
  echo "== $S  $(date +%T)"
  python3 "$S.py" 2>&1 | tee "$OUTDIR/logs/$S.log"
done
python3 -c "import sys, pandas, numpy, scipy, matplotlib, pydeseq2; print('python', sys.version.split()[0], 'pandas', pandas.__version__, 'numpy', numpy.__version__, 'scipy', scipy.__version__, 'matplotlib', matplotlib.__version__, 'pydeseq2', pydeseq2.__version__)" > "$OUTDIR/logs/versions.txt"
(htseq-count --version 2>/dev/null | head -1 | sed 's/^/htseq /'; featureCounts -v 2>&1 | grep -o 'v[0-9.]*' | head -1 | sed 's/^/featurecounts /') >> "$OUTDIR/logs/versions.txt" || true
python3 13_numbers.py > /dev/null 2>&1 && python3 13b_numbers_extra.py > /dev/null 2>&1 || true   # pick up versions.txt
echo "done: figures in $OUTDIR/figures, tables in $OUTDIR/tables; next: NCB_OUTDIR=$OUTDIR bash run_plosone.sh"
