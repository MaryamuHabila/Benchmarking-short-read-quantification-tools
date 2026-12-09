# Benchmarking-short-read-quantification-tools

Code for:

> Usman MH, Dunn-Davies H, Mitic T. The choice of RNA-seq quantification method changes which non-coding RNAs are detected and called differentially expressed in human thoracic aortic disease. Submitted to PLOS ONE.

Archived with the processed data at Zenodo: https://doi.org/10.5281/zenodo.24991793

## What it does

The scripts take the output folders of [nf-core/rnaseq](https://nf-co.re/rnaseq) 3.22.2 (GRCh38, Ensembl 115)
for three public human aortic RNA-seq cohorts (GEO GSE147026, GSE153434 and GSE202267) and compare four
quantification methods: STAR-HTSeq, STAR-RSEM, STAR-Salmon and Salmon. They produce every table, figure and value
in the paper, and build the PLOS ONE manuscript.

## Running

1. Run nf-core/rnaseq for each cohort; set the paths in `config_ncbench.yaml`.
2. `bash run_all.sh 01` runs steps 01–14 (00a–00e are optional checks that need indexed BAM files).
3. `NCB_OUTDIR=<results folder> bash run_plosone.sh` redraws the figures, writes the manuscript and the package.

`python tests/make_mock.py /tmp/ncb_mock` builds a small simulated data set; then
`NCB_CONFIG=/tmp/ncb_mock/config_mock.yaml bash run_all.sh 01` runs the whole pipeline on it in minutes.

| Script | Purpose |
|---|---|
| 01_annotation.py | RNA categories, gene and transcript features from the Ensembl GTF |
| 02_load_quant.py | gene and transcript count/TPM matrices for each quantification method |
| 03_qc_readfate.py | STAR, HTSeq, Salmon and RSeQC summaries; mitochondrial share |
| 04_detection.py | detected genes and transcripts per method and contrast |
| 05_discordance_features.py | detection agreement by exon number, isoforms, expression, host gene |
| 05b_multimap_control.py | featureCounts unique vs fractional control (needs 00c) |
| 06_concordance.py | per-gene and per-transcript agreement between methods |
| 07_isoforms.py | dominant isoform agreement |
| 08_de.py | PyDESeq2 for every method and contrast |
| 09_null_precision.py | false discoveries in random 5 vs 5 splits; coefficient of variation |
| 10_de_consistency.py | Jaccard index, fold-change correlation, concordance at the top |
| 11_vascular_panel.py | published vascular non-coding RNAs |
| 12_figures.py | Fig 1–7 and S1–S7 Fig |
| 13_numbers.py, 13b_numbers_extra.py | every value quoted in the text |
| 15_plosone.py | PLOS ONE manuscript, supporting tables and checks |
| 16_release.py | final package (PLOS upload, GitHub, Zenodo, results) |

## Requirements

Python 3.11; pandas, numpy, scipy, matplotlib, pyyaml, pydeseq2 0.5.4, pysam, pillow, openpyxl, python-docx
(`environment.yml`).

## Licence

MIT. Please cite the paper and the Zenodo record (https://doi.org/10.5281/zenodo.24991793).
