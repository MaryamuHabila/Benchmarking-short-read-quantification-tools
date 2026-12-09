#!/usr/bin/env python3
"""14 - Build the three submission packages from one set of manuscript parts.

  python 14_manuscripts.py            # numbers from tables/manuscript_numbers.tsv
  python 14_manuscripts.py --draft    # leave ⟦KEY⟧ markers visible (read the text before data exist)

For each journal (PLOS Computational Biology, PLOS ONE, NAR Genomics and Bioinformatics) writes
<outdir>/submission/<JOURNAL>/:
  manuscript_<JOURNAL>.md / .docx   section order, citation style, figure naming, caption and
                                    alt-text placement as each journal asks
  figures/                          renamed figure files (PLOS: Fig1.tif, S1_Fig.tif;
                                    NARGAB: Figure1.pdf/.tif, Graphical_abstract.tif)
  supporting/                       supporting tables (xlsx if openpyxl is present, else tsv)
  CHECKS.md                         word counts, unfilled values, wording lint, and a test of every
                                    data-dependent claim in the text against the numbers
"""
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pandas as pd
import yaml

from ncb_common import load_config, log, tables_dir, figs_dir, outdir

HERE = Path(__file__).resolve().parent
PARTS = HERE / "manuscripts" / "parts"
DRAFT = "--draft" in sys.argv
JOURNALS = {
    "PLOSCB": dict(name="PLOS Computational Biology", order=["intro", "results", "discussion", "methods"],
                   cite="square", fig="Fig {n}", sfig="S{n} Fig", stab="S{n} Table", embed=False, summary=True,
                   linenumbers=True, double=True),
    "PLOSONE": dict(name="PLOS ONE", order=["intro", "methods", "results", "discussion"], cite="square", fig="Fig {n}",
                    sfig="S{n} Fig", stab="S{n} Table", embed=False, summary=False, linenumbers=True, double=True),
    "NARGAB": dict(name="NAR Genomics and Bioinformatics", order=["intro", "methods", "results", "discussion"],
                   cite="round", fig="Figure {n}", sfig="Supplementary Figure S{n}", stab="Supplementary Table S{n}",
                   embed=True, summary=False, linenumbers=False, double=False),
}
# words and phrases that mark text as generated or as promotional; benchmark papers avoid them
LINT = ["delve", "crucial", "landscape", "pivotal", "underscore", "highlight", "leverag", "intricate", "tapestry",
        "shed light", "paramount", "seamless", "harness", "realm", "comprehensive", "robust", "notably", "furthermore",
        "moreover", "novel", "state-of-the-art", "cutting-edge", "groundbreaking", "unprecedented", "showcase",
        "in conclusion", "it is worth noting", "plays a key role", "a myriad", "game-chang", "paradigm"]

# Every sentence whose wording depends on the direction of a result, with the test that must hold.
CLAIMS = [
    ("snRNA share lower with STAR-HTSeq than EM routes (Results, abstracts, titles)",
     "COMP_CLEAN_SNRNA_HTSEQ < COMP_CLEAN_SNRNA_EMMIN"),
    ("misc small RNA lower with STAR-HTSeq", "COMP_CLEAN_MISC_HTSEQ < COMP_CLEAN_MISC_EMMIN"),
    ("transcribed pseudogenes lower with STAR-HTSeq", "COMP_CLEAN_TPSEUDO_HTSEQ < COMP_CLEAN_TPSEUDO_EMMIN"),
    ("miRNA higher with STAR-HTSeq ('reverse pattern')", "COMP_CLEAN_MIRNA_HTSEQ > COMP_CLEAN_MIRNA_EMMAX"),
    ("'up to two orders of magnitude' (Results) / 'hundred-fold' (author summary)", "COMP_CLEAN_SNRNA_FOLD >= 30"),
    ("lncRNA share similar in clean cohorts", "abs(COMP_CLEAN_LNC_HTSEQ - COMP_CLEAN_LNC_EMMIN) / COMP_CLEAN_LNC_EMMIN < 0.25"),
    ("GSE202267 has lowest unique alignment", "UNIQ_GSE202267 < UNIQ_GSE147026 and UNIQ_GSE202267 < UNIQ_GSE153434"),
    ("GSE202267 mitochondrial share mostly rRNA", "MTRRNA_GSE202267 > 0.8 * MTPCT_GSE202267"),
    ("GSE202267 nuclear libraries reverse-stranded ('stranded settings correct')", "STRAND_NUC_GSE202267_MIN >= 80"),
    ("mitochondrial reads explain failed check (MT fraction well below nuclear)", "STRAND_MT_GSE202267 < STRAND_NUC_GSE202267 - 10"),
    ("assignment gap wider in GSE202267",
     "abs(ASSIGN_GSE202267_STARSAL - ASSIGN_GSE202267_HTSEQ) > abs(ASSIGN_GSE147026_STARSAL - ASSIGN_GSE147026_HTSEQ)"),
    ("detection spread larger for lncRNA than protein-coding", "DET_FOCUS_LNC_SPREADPCT > DET_FOCUS_PC_SPREADPCT"),
    ("detection spread larger for snRNA than lncRNA ('larger again')", "DET_FOCUS_SNRNA_SPREADPCT > DET_FOCUS_LNC_SPREADPCT"),
    ("mono-exonic lncRNAs agree less than >=5 exons", "FEAT_LNC_EXON1 < FEAT_LNC_EXON5"),
    ("single-isoform lncRNAs agree less than >=4 isoforms", "FEAT_LNC_TX1 < FEAT_LNC_TX4"),
    ("agreement rises with expression", "FEAT_LNC_EXPRLOW < FEAT_LNC_EXPRHIGH"),
    ("intragenic miRNA: HTSeq detects more than Salmon", "SMALL_MIRNA_SAME_HTSEQ > SMALL_MIRNA_SAME_SALMON"),
    ("intragenic snRNA: order reversed", "SMALL_SNRNA_SAME_HTSEQ < SMALL_SNRNA_SAME_SALMON"),
    ("small RNAs 'followed their host genes' (abstracts)", "HOSTRHO_ALL >= 0.3"),
    ("featureCounts unique reproduces HTSeq", "FCU_HTSEQ_RHO_MIN >= 0.95"),
    ("fractional featureCounts moves snRNA into EM range ('reproduced most of the gap')",
     "COMP_CLEAN_SNRNA_FCF >= 0.5 * COMP_CLEAN_SNRNA_EMMIN"),
    ("lncRNA abundance agreement below protein-coding", "RHO_LNC_MED < RHO_PC_MED"),
    ("pseudogene 2-fold differences mainly HTSeq pairs", "FOLD2_PSEUDO_HTPAIRS > FOLD2_PSEUDO_EMPAIRS"),
    ("transcript-level agreement lower than gene-level", "TXRHO_PC_MED < RHO_PC_MED"),
    ("DE lncRNA overlap below protein-coding", "JAC_LNC_MED < JAC_PC_MED"),
    ("DE lncRNA overlap lowest for pairs with STAR-HTSeq", "JAC_LNC_HTPAIRS < JAC_LNC_EMPAIRS"),
    ("some published vascular ncRNAs DE by some routes only", "PANEL_DE_DISCORDANT_N >= 1"),
    ("protein-coding routes 'agreed closely'", "RHO_PC_MED >= 0.9 and DET_FOCUS_PC_SPREADPCT < 10"),
]


def load_numbers():
    p = tables_dir(cfg) / "manuscript_numbers.tsv"
    if not p.exists() or DRAFT:
        return {}
    t = pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False)
    return dict(zip(t.key, t.value))


def as_float(v):
    try:
        return float(str(v).replace(",", ""))
    except ValueError:
        return None


def conditional(text, journal, nums):
    def keep(cond):
        if "=" in cond:
            k, v = cond.split("=", 1)
            return nums.get(k.strip(), "yes" if DRAFT and v.strip() == "yes" else "") == v.strip()
        return journal in [c.strip() for c in cond.split(",")]
    pat = re.compile(r"<!--IF ([^>]+?)-->(.*?)<!--ENDIF-->", re.S)
    return pat.sub(lambda m: m.group(2) if keep(m.group(1)) else "", text)


def fill(text, nums, missing):
    def rep(m):
        k = m.group(1)
        if k in nums and nums[k] != "n.a.":
            return nums[k]
        missing.add(k)
        return f"⟦{k}⟧"
    return re.sub(r"\{\{([A-Z0-9_]+)\}\}", rep, text)


def cite(text, style, refs, order):
    def rep(m):
        keys = [k.strip().lstrip("@") for k in m.group(1).split(";")]
        nums = []
        for k in keys:
            if k not in refs:
                log.warning(f"unknown reference key {k}")
                continue
            if k not in order:
                order.append(k)
            nums.append(order.index(k) + 1)
        nums = sorted(set(nums))
        parts, i = [], 0
        while i < len(nums):          # compress runs: 3,4,5 -> 3-5
            j = i
            while j + 1 < len(nums) and nums[j + 1] == nums[j] + 1:
                j += 1
            parts.append(f"{nums[i]}–{nums[j]}" if j - i >= 2 else ",".join(map(str, nums[i:j + 1])))
            i = j + 1
        s = ",".join(parts)
        return f"[{s}]" if style == "square" else f"({s})"
    return re.sub(r"\[(@[^\]]+)\]", rep, text)


def rename_figs(text, J):
    if J["fig"] == "Fig {n}":
        return text
    text = re.sub(r"\bS(\d+) Fig\b", lambda m: J["sfig"].format(n=m.group(1)), text)
    text = re.sub(r"\bS(\d+) Table\b", lambda m: J["stab"].format(n=m.group(1)), text)
    text = re.sub(r"\bFig (\d+)", lambda m: f"Figure {m.group(1)}", text)
    return text


def table1(nums):
    rows = ["**Table 1. Cohorts and sequencing summary.** Values are medians over samples; mitochondrial share is "
            "the percentage of fragments assigned to genes that fall on the mitochondrial genome (median over routes).", "",
            "| Cohort | Condition | Samples (disease / reference) | Read pairs (millions) | Uniquely aligned (%) | "
            "Mitochondrial share (%) | Fragment length (nt) | Used in |",
            "|---|---|---|---|---|---|---|---|"]
    info = {"GSE147026": ("Acute type A dissection; donor aorta", "C1; donors are the reference for C1-C3"),
            "GSE153434": ("Type A dissection", "C2, mock comparisons, precision"),
            "GSE202267": ("Thoracic aortic aneurysm", "C3")}
    for ds, (cond, used) in info.items():
        g = lambda k: nums.get(f"{k}_{ds}", f"⟦{k}_{ds}⟧")  # noqa: E731
        rows.append(f"| {ds} | {cond} | {nums.get(f'N_{ds}_DIS', '⟦⟧')} / {nums.get(f'N_{ds}_NOR', '⟦⟧')} | "
                    f"{g('READS')} | {g('UNIQ')} | {g('MTPCT')} | {g('FRAGLEN')} | {used} |")
    return "\n".join(rows)


def figure_block(n, cap, J, nums, missing, figdir_rel):
    title, legend = fill(cap["title"], nums, missing), fill(cap["legend"], nums, missing)
    label = J["fig"].format(n=n)
    out = []
    if J["embed"] and not DRAFT:
        out.append(f"![]({figdir_rel}/Figure{n}.png){{width=100%}}")
    elif J["embed"]:
        out.append(f"*[Figure {n} (Figure{n}.pdf) embedded here]*")
    out.append(f"**{label}. {title}** {legend}")
    if J["embed"]:
        out.append(f"Alt text: {fill(cap['alt'], nums, missing)}")
    else:
        out.append(f"*[Figure file: Fig{n}.tif — insert the figure here at revision only; at first submission "
                   f"PLOS accepts the figure inside a single PDF.]*")
    return "\n\n".join(out)


def to_docx(md, docx, J):
    try:
        subprocess.run(["pandoc", str(md), "-o", str(docx), "--resource-path", str(md.parent)], check=True,
                       capture_output=True)
    except (FileNotFoundError, subprocess.CalledProcessError) as e:
        log.warning(f"pandoc unavailable ({e.__class__.__name__}); only the .md was written. "
                    f"On a laptop: pandoc {md.name} -o {docx.name}")
        return False
    try:
        import docx as dx
        from docx.oxml.ns import qn
        from docx.oxml import OxmlElement
        from docx.shared import Pt
        d = dx.Document(str(docx))
        for st in ("Normal", "Body Text", "First Paragraph"):
            if st in [s.name for s in d.styles]:
                d.styles[st].font.name = "Arial"
                d.styles[st].font.size = Pt(11)
                if J["double"]:
                    d.styles[st].paragraph_format.line_spacing = 2.0
        for sec in d.sections:
            if J["linenumbers"]:
                ln = OxmlElement("w:lnNumType")
                ln.set(qn("w:countBy"), "1")
                ln.set(qn("w:restart"), "continuous")
                sec._sectPr.append(ln)
            fp = sec.footer.paragraphs[0] if sec.footer.paragraphs else sec.footer.add_paragraph()
            r = fp.add_run()
            for t, txt in (("begin", None), (None, "PAGE"), ("end", None)):
                if t:
                    el = OxmlElement("w:fldChar"); el.set(qn("w:fldCharType"), t); r._r.append(el)
                else:
                    el = OxmlElement("w:instrText"); el.text = txt; r._r.append(el)
        d.save(str(docx))
    except Exception as e:  # noqa: BLE001
        log.warning(f"docx styling skipped: {e}")
    return True


def supporting_tables(dest, J):
    td = tables_dir(cfg)
    dest.mkdir(parents=True, exist_ok=True)
    spec = {
        1: ["T_pipeline_specific_gene.tsv"],
        2: ["T_annotation_summary_genes.tsv", "T_annotation_summary_transcripts.tsv", "T_annotation_context.tsv"],
        3: ["T_star_mapping.tsv", "T_htseq_special.tsv", "T_salmon_runinfo.tsv", "T_mito_share.tsv", "T_strandedness.tsv"],
        4: ["T_candidates_ncRNA.tsv"],
        5: ["T_vascular_panel.tsv", "T_vascular_panel_missing.tsv"],
        6: sorted(p.name for p in td.glob("T_de_all_*.tsv.gz")),
        7: ["manuscript_numbers.tsv"],
    }
    try:
        import openpyxl  # noqa: F401
        xl = True
    except ImportError:
        xl = False
    for n, files in spec.items():
        name = J["stab"].format(n=n).replace(" ", "_")
        frames = {f.replace(".tsv.gz", "").replace(".tsv", "")[:31]: pd.read_csv(td / f, sep="\t", low_memory=False)
                  for f in files if (td / f).exists()}
        if not frames:
            continue
        if xl:
            with pd.ExcelWriter(dest / f"{name}.xlsx") as w:
                for sh, df in frames.items():
                    df.head(1_000_000).to_excel(w, sheet_name=sh, index=False)
        else:
            for sh, df in frames.items():
                df.to_csv(dest / f"{name}__{sh}.tsv", sep="\t", index=False)


def build(jkey, nums):
    J = JOURNALS[jkey]
    front = yaml.safe_load(open(PARTS / "front.yaml"))[jkey]
    decl = yaml.safe_load(open(PARTS / "declarations.yaml"))
    caps = yaml.safe_load(open(PARTS / "captions.yaml"))
    refs = yaml.safe_load(open(PARTS / "references.yaml"))
    sec = {k: (PARTS / f"{f}.md").read_text() for k, f in
           (("intro", "introduction"), ("results", "results"), ("methods", "methods"), ("discussion", "discussion"))}
    dest = outdir(cfg, "submission", jkey)
    figrel = "figures"
    missing = set()

    body = "\n\n".join(sec[k] for k in J["order"])
    if jkey != "PLOSCB":   # PLOS CB uses "Materials and methods" at the end; others before Results
        body = body.replace("## Materials and methods", "## Materials and methods")
    body = conditional(body, jkey, nums)
    body = body.replace("<!--TABLE 1-->", table1(nums))
    body = body.replace("<!--TABLE 2-->", (PARTS / "table2.md").read_text())
    for n in range(1, 8):
        body = body.replace(f"<!--FIG {n}-->", figure_block(n, caps["main"][n], J, nums, missing, figrel))
    body = fill(body, nums, missing)
    body = rename_figs(body, J)

    head = [f"# {fill(front['title'], nums, missing)}", "",
            f"**Short title:** {front['short_title']}  ", f"**Article type:** {front['article_type']}", "",
            decl["authors"], "", decl["affiliations"], "", decl["corresponding"], ""]
    head += ["## Abstract", "", fill(front["abstract"], nums, missing), ""]
    if J["summary"]:
        head += ["## Author summary", "", fill(front["author_summary"], nums, missing), ""]
    if jkey == "NARGAB":
        head += ["*Graphical abstract: file Graphical_abstract.tif (5:2), uploaded separately.*", ""]
    tail = []
    if jkey == "NARGAB":
        tail += ["## Data availability", "",
                 "All sequencing data are public in the Gene Expression Omnibus (GSE147026, GSE153434, GSE202267). "
                 f"The code that produces every table and figure is available at {decl['code_repo']} under the "
                 f"{decl['license']} licence and archived at Zenodo (https://doi.org/{decl['zenodo_doi']}), together with "
                 "the gene-level count matrices of every route, the configuration file and the command used "
                 "(`bash run_all.sh`).", "",
                 "## Supplementary data", "", "Supplementary Data are available at NARGAB Online.", "",
                 "## Acknowledgements", "", decl["acknowledgments"], "", decl["ai_use"], "",
                 "## Author contributions", "", decl["contributions"], "",
                 "## Funding", "", decl["funding"], "",
                 "## Conflict of interest", "", "None declared.", ""]
    else:
        tail += ["## Acknowledgments", "", decl["acknowledgments"], "", decl["ai_use"], "",
                 "*Data and code availability (entered in the submission form): sequencing data, GEO GSE147026, "
                 f"GSE153434 and GSE202267; code at {decl['code_repo']} (archived, https://doi.org/{decl['zenodo_doi']}); "
                 "count matrices and every table in S1–S7 Tables. Funding and competing interests are entered in "
                 "the submission form only.*", ""]
    text = "\n".join(head) + "\n" + body + "\n\n" + fill("\n".join(tail), nums, missing)
    order = []
    text = cite(text, J["cite"], refs, order)
    reflist = ["## References", ""] + [f"{i}. {refs[k]}" for i, k in enumerate(order, 1)]
    text += "\n" + "\n".join(reflist) + "\n"
    supp = ["", "## Supporting information" if jkey != "NARGAB" else "## Supplementary material captions", ""]
    for k, v in caps["supplementary"].items():
        n = re.search(r"\d+", k).group()
        lab = (J["sfig"] if "Fig" in k else J["stab"]).format(n=n)
        supp.append(f"**{lab}.** {fill(v, nums, missing)}")
        supp.append("")
    text += "\n".join(supp)

    if DRAFT:
        dest = outdir(cfg, "submission_draft", jkey)
    md = dest / f"manuscript_{jkey}.md"
    md.write_text(text)
    fd = dest / "figures"
    if DRAFT:
        to_docx(md, dest / f"manuscript_{jkey}.docx", J)
        checks(jkey, text, front, nums, missing, dest)
        return
    fd.mkdir(exist_ok=True)
    src = figs_dir(cfg)
    for f in src.glob("*"):
        stem = f.stem
        if jkey == "NARGAB":
            new = re.sub(r"^Fig(\d+)$", r"Figure\1", stem)
            new = re.sub(r"^S(\d+)_Fig$", r"Supplementary_Figure_S\1", new)
        else:
            new = stem
            if stem == "Graphical_abstract":
                continue
        shutil.copy2(f, fd / f"{new}{f.suffix}")
    supporting_tables(dest / "supporting", J)
    to_docx(md, dest / f"manuscript_{jkey}.docx", J)
    checks(jkey, text, front, nums, missing, dest)
    log.info(f"{J['name']}: {md}")


def checks(jkey, text, front, nums, missing, dest):
    out = [f"# Checks for {JOURNALS[jkey]['name']}", ""]
    abs_words = len(re.sub(r"⟦[^⟧]*⟧", "x", fill(front["abstract"], nums, set())).split())
    lim = 200 if jkey == "NARGAB" else 300
    out.append(f"- Abstract: {abs_words} words (limit {lim}) {'OK' if abs_words <= lim else 'TOO LONG'}")
    if jkey == "PLOSCB":
        w = len(front["author_summary"].split())
        out.append(f"- Author summary: {w} words (150-200) {'OK' if 150 <= w <= 200 else 'ADJUST'}")
    out.append(f"- Title: {len(front['title'])} characters (PLOS limit 200)")
    out.append(f"- Short title: {len(front['short_title'])} characters (PLOS limit 70)")
    out.append(f"- Main text words: {len(text.split()):,}")
    out.append("")
    out.append(f"## Values not filled ({len(missing)})")
    out.append(", ".join(sorted(missing)) if missing else "none")
    out.append("")
    low = text.lower()
    hits = [w for w in LINT if w in low]
    out.append("## Wording lint")
    out.append(", ".join(hits) + "  <- rephrase" if hits else "none")
    out.append("")
    out.append("## Data-dependent claims (FAIL = edit the sentence before submitting)")
    env = {k: as_float(v) for k, v in nums.items() if as_float(v) is not None}
    for desc, expr in CLAIMS:
        keys = re.findall(r"[A-Z][A-Z0-9_]+", expr)
        if not all(k in env for k in keys):
            out.append(f"- [ ] NOT TESTED (value missing): {desc}")
            continue
        try:
            ok = bool(eval(expr, {"abs": abs}, env))
        except Exception:  # noqa: BLE001
            ok = False
        out.append(f"- [{'x' if ok else ' '}] {'PASS' if ok else 'FAIL'}: {desc}   `{expr}`")
    (dest / "CHECKS.md").write_text("\n".join(out) + "\n")


cfg = load_config()


def main():
    nums = load_numbers()
    for j in JOURNALS:
        build(j, nums)
    log.info(f"submission packages in {outdir(cfg, 'submission')}")


if __name__ == "__main__":
    main()
