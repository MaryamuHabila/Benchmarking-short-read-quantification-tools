#!/usr/bin/env python3
"""16 - Assemble the final package: PLOS ONE upload, GitHub repository, Zenodo deposit, results.

  NCB_OUTDIR=../results python3 16_release.py      (run after 15_plosone.py; run_plosone.sh does both)

Writes <outdir>/FINAL_PACKAGE/:
  README_START_HERE.md
  1_PLOS_ONE_upload/        exactly the files to upload to Editorial Manager
  2_GITHUB_Benchmarking-short-read-quantification-tools/   repository contents (+ .zip of the same)
  3_ZENODO_upload.zip       code, tables, figures, count matrices, manuscript sources (DOI 10.5281/zenodo.24991793)
  4_FOR_READING/            review copy with figures, CHECKS.md, SUBMISSION_GUIDE.md (not for upload)
  5_RESULTS/                figures, tables and logs of the analysis
"""
import json
import shutil
import zipfile
from pathlib import Path

from ncb_common import load_config, log, outdir, tables_dir, figs_dir

HERE = Path(__file__).resolve().parent
cfg = load_config()
OUT = Path(cfg["outdir"])
PKG = OUT / "FINAL_PACKAGE"
SUB = OUT / "submission" / "PLOSONE_final"
REPO = "Benchmarking-short-read-quantification-tools"
GH_URL = f"https://github.com/MaryamuHabila/{REPO}"
DOI = "10.5281/zenodo.24991793"
PAPER = ("The choice of RNA-seq quantification method changes which non-coding RNAs are detected and called "
         "differentially expressed in human thoracic aortic disease")
AUTHORS = ["Usman, Maryamu Habila", "Dunn-Davies, Hywel", "Mitic, Tijana"]
AFFIL = ("Institute of Neuroscience and Cardiovascular Research, University of Edinburgh, "
         "47 Little France Crescent, Edinburgh EH16 4TJ, United Kingdom")

if not SUB.exists():
    raise SystemExit(f"{SUB} not found - run 15_plosone.py first")
if PKG.exists():
    shutil.rmtree(PKG)
PKG.mkdir(parents=True)


def zipdir(folder, zpath, root_name):
    with zipfile.ZipFile(zpath, "w", zipfile.ZIP_DEFLATED) as z:
        for p in sorted(folder.rglob("*")):
            if p.is_file():
                z.write(p, f"{root_name}/{p.relative_to(folder)}")


# ---------------------------------------------------------------- 1. PLOS ONE upload
up = PKG / "1_PLOS_ONE_upload"
up.mkdir()
for name in ("manuscript_PLOSONE.docx", "cover_letter.docx"):
    shutil.copy2(SUB / name, up / name)
for p in sorted((SUB / "figures").glob("Fig*.tif")):
    shutil.copy2(p, up / p.name)
for p in sorted((SUB / "supporting").glob("S*")):
    shutil.copy2(p, up / p.name)

# ---------------------------------------------------------------- 4. for reading
rd = PKG / "4_FOR_READING"
rd.mkdir()
for name in ("manuscript_PLOSONE_review_copy.docx", "manuscript_PLOSONE.md", "CHECKS.md", "SUBMISSION_GUIDE.md"):
    if (SUB / name).exists():
        shutil.copy2(SUB / name, rd / name)

# ---------------------------------------------------------------- 5. results
rs = PKG / "5_RESULTS"
for sub, src in (("figures", figs_dir(cfg)), ("tables", tables_dir(cfg)), ("logs", OUT / "logs")):
    if src.exists():
        shutil.copytree(src, rs / sub)
if (OUT / "matrices").exists():
    shutil.copytree(OUT / "matrices", rs / "matrices")

# ---------------------------------------------------------------- 2. GitHub repository
gh = PKG / f"2_GITHUB_{REPO}"
gh.mkdir()
for f in sorted(HERE.glob("*.py")) + sorted(HERE.glob("*.sh")) + [HERE / "config_ncbench.yaml"]:
    shutil.copy2(f, gh / f.name)
# only the PLOS ONE manuscript sources go public; the private submission notes and older drafts stay out
if (HERE / "manuscripts" / "plosone").exists():
    shutil.copytree(HERE / "manuscripts" / "plosone", gh / "manuscripts" / "plosone",
                    ignore=shutil.ignore_patterns("submission_form.md", "__pycache__"))
if (HERE / "tests").exists():
    shutil.copytree(HERE / "tests", gh / "tests", ignore=shutil.ignore_patterns("__pycache__", "*.pyc"))
for old in ("14_manuscripts.py",):
    if (gh / old).exists():
        (gh / old).unlink()

readme = f"""# {REPO}

Code for:

> Usman MH, Dunn-Davies H, Mitic T. {PAPER}. Submitted to PLOS ONE.

Archived with the processed data at Zenodo: https://doi.org/{DOI}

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

MIT. Please cite the paper and the Zenodo record (https://doi.org/{DOI}).
"""
(gh / "README.md").write_text(readme)
(gh / "LICENSE").write_text("""MIT License

Copyright (c) 2026 Maryamu Habila Usman, Hywel Dunn-Davies, Tijana Mitic

Permission is hereby granted, free of charge, to any person obtaining a copy of this software and associated
documentation files (the "Software"), to deal in the Software without restriction, including without limitation
the rights to use, copy, modify, merge, publish, distribute, sublicense, and/or sell copies of the Software, and
to permit persons to whom the Software is furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all copies or substantial portions of
the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO
THE WARRANTIES OF MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT,
TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
""")
(gh / "CITATION.cff").write_text(f"""cff-version: 1.2.0
message: "If you use this code, please cite it as below."
title: "{REPO}"
authors:
  - family-names: Usman
    given-names: Maryamu Habila
    affiliation: University of Edinburgh
  - family-names: Dunn-Davies
    given-names: Hywel
    affiliation: University of Edinburgh
  - family-names: Mitic
    given-names: Tijana
    affiliation: University of Edinburgh
version: 1.0.0
doi: {DOI}
license: MIT
repository-code: "{GH_URL}"
""")
(gh / ".zenodo.json").write_text(json.dumps({
    "title": f"Code and processed data for: {PAPER}", "upload_type": "dataset", "license": "cc-by-4.0",
    "creators": [{"name": a, "affiliation": AFFIL} for a in AUTHORS],
    "keywords": ["RNA-seq", "quantification", "benchmark", "lncRNA", "small RNA", "aorta", "nf-core"],
}, indent=2) + "\n")
(gh / "environment.yml").write_text("""name: benchmarking-quant
channels: [conda-forge, bioconda]
dependencies:
  - python=3.11
  - pandas=2.3
  - numpy
  - scipy
  - matplotlib
  - pyyaml
  - pysam
  - pillow
  - openpyxl
  - pip
  - pip:
      - pydeseq2==0.5.4
      - python-docx
""")
(gh / ".gitignore").write_text("__pycache__/\n*.pyc\n*.out\n.DS_Store\nresults/\ncache/\n")
zipdir(gh, PKG / f"2_GITHUB_{REPO}.zip", REPO)

# ---------------------------------------------------------------- 3. Zenodo deposit
zroot = "Benchmarking-short-read-quantification-data"
n_mat = len(list((OUT / "matrices").glob("*.tsv.gz"))) if (OUT / "matrices").exists() else 0
zreadme = f"""# Code and processed data for: {PAPER}

Usman MH, Dunn-Davies H, Mitic T. {AFFIL}.
DOI: https://doi.org/{DOI}   Code: {GH_URL}   Licence: CC BY 4.0 (data), MIT (code).

Three public human aortic RNA-seq cohorts (GEO GSE147026, GSE153434, GSE202267; 22 samples used) were processed
with nf-core/rnaseq 3.22.2 (GRCh38, Ensembl 115) and quantified in four ways: STAR-HTSeq, STAR-RSEM,
STAR-Salmon and Salmon.

## Folders

- `code/` – all analysis scripts, configuration and manuscript sources (same as the GitHub repository).
- `matrices/` – gene and transcript count and TPM matrices for every quantification method (gene_counts__<method>.tsv.gz,
  gene_tpm__<method>.tsv.gz, tx_counts__<method>.tsv.gz, tx_tpm__<method>.tsv.gz); rows are Ensembl IDs, columns are
  samples (cohort:sample).{'' if n_mat else ' [not included in this build]'}
- `tables/` – every summary table behind the figures (T_*.tsv), differential expression results for every gene,
  method and contrast (T_de_all_*.tsv.gz), and manuscript_numbers.tsv (each value quoted in the paper with its
  source table).
- `figures/` – Fig 1–7 and S1–S7 Fig as TIFF (300 dpi) and vector PDF.
- `supporting_tables/` – S1–S7 Tables as submitted to PLOS ONE.
- `logs/` – logs of the analysis run and software versions.

Contrasts: C1 acute aortic dissection (GSE147026) vs GSE147026 donor aorta; C2 type A aortic dissection
(GSE153434) vs the same donors; C3 thoracic aortic aneurysm (GSE202267) vs the same donors.
"""
zpath = PKG / "3_ZENODO_upload.zip"
with zipfile.ZipFile(zpath, "w", zipfile.ZIP_DEFLATED) as z:
    z.writestr(f"{zroot}/README.md", zreadme)
    for p in sorted(gh.rglob("*")):
        if p.is_file():
            z.write(p, f"{zroot}/code/{p.relative_to(gh)}")
    for p in sorted(tables_dir(cfg).glob("*")):
        z.write(p, f"{zroot}/tables/{p.name}")
    for p in sorted(figs_dir(cfg).glob("*")):
        if p.suffix in (".tif", ".pdf") and p.stem != "Graphical_abstract":
            z.write(p, f"{zroot}/figures/{p.name}")
    for p in sorted((SUB / "supporting").glob("S*_Table.xlsx")):
        z.write(p, f"{zroot}/supporting_tables/{p.name}")
    if (OUT / "logs").exists():
        for p in sorted((OUT / "logs").glob("*")):
            z.write(p, f"{zroot}/logs/{p.name}")
    if n_mat:
        for p in sorted((OUT / "matrices").glob("*.tsv.gz")):
            z.write(p, f"{zroot}/matrices/{p.name}")
(PKG / "3_ZENODO_README.md").write_text(zreadme)

# ---------------------------------------------------------------- start-here note
checks = (SUB / "CHECKS.md").read_text() if (SUB / "CHECKS.md").exists() else ""
todo = []
for line in checks.split("## Placeholders still in square brackets")[-1].split("##")[0].splitlines():
    if line.startswith("- ["):
        todo.append(line)
(PKG / "README_START_HERE.md").write_text(f"""# FINAL PACKAGE – {PAPER}

| Folder / file | What it is | Where it goes |
|---|---|---|
| 1_PLOS_ONE_upload/ | manuscript, cover letter, Fig1–7.tif, S1–S7 Fig, S1–S7 Table | Editorial Manager, Attach Files |
| 2_GITHUB_{REPO}/ (and .zip) | code repository | {GH_URL} |
| 3_ZENODO_upload.zip | code + tables + figures + matrices + logs | Zenodo record https://doi.org/{DOI} |
| 4_FOR_READING/ | review copy with figures, checks, step-by-step submission guide | you and co-authors only |
| 5_RESULTS/ | all figures, tables and logs of the analysis | your records |

Count matrices included in the Zenodo zip: {n_mat} files{'' if n_mat else ' - copy results/matrices from the server and rebuild (see SUBMISSION_GUIDE.md, section C)'}.

Still to fill (code/manuscripts/plosone/declarations.yaml, then `NCB_OUTDIR=../results bash run_plosone.sh`):
{chr(10).join(todo) if todo else 'nothing'}
""")
log.info(f"final package: {PKG}")
log.info(f"  Zenodo zip {zpath.stat().st_size / 1e6:.1f} MB, {n_mat} count matrices; placeholders left: {len(todo)}")
