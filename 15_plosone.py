#!/usr/bin/env python3
"""15 - Build the PLOS ONE submission from manuscripts/plosone/ and the real numbers.

  NCB_OUTDIR=../results python 15_plosone.py          # on a laptop copy of the results
  python 15_plosone.py                                 # on the server (outdir from the config)

Writes <outdir>/submission/PLOSONE_final/:
  manuscript_PLOSONE.docx            the file to upload: title page, abstract, Introduction, Materials and
                                     methods, Results, Discussion, Conclusions, Acknowledgments, References,
                                     Supporting information captions. Double spaced, continuous line numbers,
                                     page numbers. Each figure caption sits directly after the paragraph that
                                     first cites the figure; Tables 1 and 2 are editable Word tables placed
                                     the same way. No figure images (PLOS uploads figures separately).
  manuscript_PLOSONE_review_copy.docx  the same text with each figure image under its caption, for reading
                                     and for co-authors. Do not upload this one.
  manuscript_PLOSONE.md              plain-text version of the same manuscript
  figures/Fig1.tif ... Fig7.tif      main figures, checked against PLOS limits
  supporting/S1_Fig.tif ..., S1_Table.xlsx ...
  cover_letter.docx                  one page, to edit and sign
  submission_form.md                 text for the fields PLOS asks for in the online form
  CHECKS.md                          what to fix before upload: unfilled values, placeholders, word counts,
                                     figure order and file checks, and every wording choice the numbers made

Wording that depends on a result is written in the parts as
  <!--IF expr-->text<!--ELIF expr-->text<!--ELSE-->text<!--ENDIF-->     (nesting allowed)
where expr is Python over the values in manuscript_numbers.tsv (has("KEY") tests presence). A missing
value makes the test false, so the text falls back to the neutral wording.
"""
import re
import shutil
import sys
from pathlib import Path

import pandas as pd
import yaml

from ncb_common import load_config, log, tables_dir, figs_dir, outdir

HERE = Path(__file__).resolve().parent
PARTS = HERE / "manuscripts" / "plosone"
cfg = load_config()
DEST = outdir(cfg, "submission", "PLOSONE_final")
FIG_RE = re.compile(r"(?<![A-Za-z0-9])Figs? (\d+)")          # "Fig 3", "Fig 3A"; not "S3 Fig"
TAB_RE = re.compile(r"(?<!S\d )(?<!S\d\d )\bTables? (\d+)")
LINT = ["delve", "crucial", "landscape", "pivotal", "underscore", "highlight", "leverag", "intricate", "tapestry",
        "shed light", "paramount", "seamless", "harness", "realm", "comprehensive", "robust", "notably",
        "furthermore", "moreover", "novel", "state-of-the-art", "cutting-edge", "groundbreaking", "unprecedented",
        "showcase", "in conclusion", "it is worth noting", "plays a key role", "a myriad", "game-chang", "paradigm",
        "data not shown", "unpublished", "route"]
# GEO facts checked against the GEO records (Dec 2026)
COHORTS = {
    "GSE147026": dict(geo="8 (4 acute AD, 4 donor)", cond="Acute aortic dissection; healthy donor aorta",
                      tissue="Aortic media", platform="NovaSeq 6000", used="C1; donors are the controls for C1–C3"),
    "GSE153434": dict(geo="20 (10 type A AD, 10 CABG control)", cond="Stanford type A aortic dissection",
                      tissue="Ascending aorta", platform="HiSeq X Ten", used="C2; mock comparisons; precision"),
    "GSE202267": dict(geo="12 (4 TAA, 4 AAA, 4 control)", cond="Thoracic aortic aneurysm", tissue="Aorta",
                      platform="NovaSeq 6000", used="C3"),
}
DECISIONS = []      # (condition, result) for CHECKS.md
# Statements the text makes in words; each must hold in the numbers (checked on every build).
STORY = [
    ("Protein-coding genes take most nuclear signal in every pipeline", "COMP_CLEAN_PC_HTSEQ > 50 and COMP_CLEAN_PC_EMMIN > 50"),
    ("lncRNA share close across pipelines", "abs(COMP_CLEAN_LNC_HTSEQ - COMP_CLEAN_LNC_EMMIN) / COMP_CLEAN_LNC_EMMIN < 0.25"),
    ("snRNA: more than a hundred-fold lower with STAR-HTSeq", "COMP_CLEAN_SNRNA_FOLD >= 100 and COMP_CLEAN_SNRNA_HTSEQ < COMP_CLEAN_SNRNA_EMMIN"),
    ("misc small RNA and transcribed pseudogenes lower with STAR-HTSeq", "COMP_CLEAN_MISC_HTSEQ < COMP_CLEAN_MISC_EMMIN and COMP_CLEAN_TPSEUDO_HTSEQ < COMP_CLEAN_TPSEUDO_EMMIN"),
    ("miRNA higher with STAR-HTSeq", "COMP_CLEAN_MIRNA_HTSEQ > COMP_CLEAN_MIRNA_EMMAX"),
    ("GSE202267 lowest unique alignment, mostly mitochondrial", "UNIQ_GSE202267 < min(UNIQ_GSE147026, UNIQ_GSE153434) and MTPCT_GSE202267 > 50"),
    ("assignment gap wider in GSE202267", "abs(ASSIGN_GSE202267_STARSAL - ASSIGN_GSE202267_HTSEQ) > abs(ASSIGN_GSE147026_STARSAL - ASSIGN_GSE147026_HTSEQ)"),
    ("detection spread grows from protein-coding to lncRNA", "DET_FOCUS_LNC_SPREADPCT > DET_FOCUS_PC_SPREADPCT"),
    ("lncRNA features: exons, isoforms, expression", "FEAT_LNC_EXON1 < FEAT_LNC_EXON5 and FEAT_LNC_TX1 < FEAT_LNC_TX4 and FEAT_LNC_EXPRLOW < FEAT_LNC_EXPRHIGH"),
    ("intragenic miRNA: HTSeq detects more than Salmon", "SMALL_MIRNA_SAME_HTSEQ > SMALL_MIRNA_SAME_SALMON"),
    ("small RNA vs host correlation weak", "HOSTRHO_ALL < 0.3"),
    ("lncRNA abundance agreement as good as protein-coding", "RHO_LNC_MED >= RHO_PC_MED - 0.02"),
    ("pseudogene two-fold differences mainly in HTSeq pairs", "FOLD2_PSEUDO_HTPAIRS > FOLD2_PSEUDO_EMPAIRS"),
    ("transcript-level agreement similar to gene level (EM pairs)", "abs(TXRHO_PC_MED - RHO_PC_EMPAIRS) <= 0.05"),
    ("DE lncRNA overlap below protein-coding", "JAC_LNC_MED < JAC_PC_MED"),
    ("DE lncRNA overlap lowest with STAR-HTSeq", "JAC_LNC_HTPAIRS < JAC_LNC_EMPAIRS"),
    ("published panel genes DE by some pipelines only", "PANEL_DE_DISCORDANT_N >= 1"),
    ("protein-coding genes differ least (detection and correlation vs snRNA)", "DET_FOCUS_PC_SPREADPCT < DET_FOCUS_SNRNA_SPREADPCT and RHO_PC_MED > RHO_SNRNA_MED"),
]


# --------------------------------------------------------------------------------------------- numbers
def load_numbers():
    p = tables_dir(cfg) / "manuscript_numbers.tsv"
    if not p.exists():
        sys.exit(f"{p} not found - run 13_numbers.py and 13b_numbers_extra.py first")
    t = pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False)
    nums = {k: v for k, v in zip(t.key, t.value) if v not in ("", "n.a.", "nan")}
    decl = yaml.safe_load(open(PARTS / "declarations.yaml"))
    nums.setdefault("CODE_REPO", decl.get("code_repo", "[code repository URL]"))
    nums.setdefault("CODE_DOI", "https://doi.org/" + decl.get("zenodo_doi", "[Zenodo DOI]"))
    nums.setdefault("DATA_DOI", decl.get("data_doi", "[data DOI]"))
    m = re.search(r"[\w.+-]+@[\w-]+(?:\.[\w-]+)+", str(decl.get("corresponding", "")))
    nums.setdefault("EMAIL", decl.get("email") or (m.group(0) if m else "[e-mail]"))
    # tidy values for prose
    if "VER_NFCORE" in nums:
        nums["VER_NFCORE"] = re.sub(r"^v?(\d+\.\d+\.\d+).*$", r"\1", nums["VER_NFCORE"])
    if "VER_STAR" in nums:
        nums["VER_STAR"] = "2.7.10a"       # one version stated in the text, as chosen by the authors
    for k in ("PANEL_DET_DISCORDANT", "PANEL_DE_DISCORDANT", "PANEL_MISSING", "CAND_EXAMPLES"):
        if k in nums:
            items = [x.strip() for x in nums[k].split(",") if x.strip()]
            if k == "PANEL_MISSING":
                items = sorted(items)
            nums[k] = items[0] if len(items) == 1 else ", ".join(items[:-1]) + " and " + items[-1]
    if "N_USED_GSE153434_DIS" in nums and "N_USED_GSE147026_NOR" in nums:
        nums.setdefault("N_C2_TOTAL", str(int(float(nums["N_USED_GSE153434_DIS"])) + int(float(nums["N_USED_GSE147026_NOR"]))))
    import datetime
    nums.setdefault("TODAY", datetime.date.today().strftime("%d %B %Y").lstrip("0"))
    return nums


def as_num(v):
    try:
        return float(str(v).replace(",", ""))
    except ValueError:
        return v


def evaluate(expr, nums):
    env = {k: as_num(v) for k, v in nums.items()}
    env.update(has=lambda k: k in nums, abs=abs, max=max, min=min)
    try:
        ok = bool(eval(expr, {"__builtins__": {}}, env))
    except NameError as e:
        ok = False
        expr = f"{expr}   [value missing: {e}]"
    except Exception as e:  # noqa: BLE001
        ok = False
        expr = f"{expr}   [error: {e}]"
    DECISIONS.append((expr, ok))
    return ok


TOK = re.compile(r"<!--(IF|ELIF) (.+?)-->|<!--(ELSE|ENDIF)-->", re.S)


def conditional(text, nums):
    """Resolve nested IF/ELIF/ELSE/ENDIF blocks."""
    out, pos = [], 0
    while True:
        m = TOK.search(text, pos)
        if not m:
            out.append(text[pos:])
            return "".join(out)
        if m.group(1) != "IF":
            raise ValueError(f"unexpected {m.group(0)} near: {text[max(0, m.start()-80):m.start()]!r}")
        out.append(text[pos:m.start()])
        # collect branches of this block, respecting nesting
        branches, cond, start, depth, i = [], m.group(2), m.end(), 0, m.end()
        while True:
            n = TOK.search(text, i)
            if not n:
                raise ValueError(f"unclosed IF: {cond}")
            kind = n.group(1) or n.group(3)
            if kind == "IF":
                depth += 1
            elif kind == "ENDIF" and depth:
                depth -= 1
            elif depth == 0 and kind in ("ELIF", "ELSE", "ENDIF"):
                branches.append((cond, text[start:n.start()]))
                if kind == "ENDIF":
                    pos = n.end()
                    break
                cond, start = (n.group(2) if kind == "ELIF" else "True"), n.end()
            i = n.end()
        for c, body in branches:
            if c == "True" or evaluate(c, nums):
                out.append(conditional(body, nums))
                break


def fill(text, nums, missing):
    def rep(m):
        k = m.group(1)
        if k in nums:
            v = nums[k]
            return "\u2212" + v[1:] if re.fullmatch(r"-\d[\d.,]*", v) else v   # typographic minus
        missing.add(k)
        return f"⟦{k}⟧"
    return re.sub(r"\{\{([A-Z0-9_]+)\}\}", rep, text)


def resolve(text, nums, missing):
    out = fill(conditional(text, nums), nums, missing)
    return re.sub(r"(?<![\d.])(\d[\d.,]*)–\1(?![\d.])", r"\1", out)      # "0.011–0.011" -> "0.011"


# --------------------------------------------------------------------------------------------- blocks
def md_blocks(md):
    """Very small markdown reader: headings, paragraphs, pipe tables, <!--TABLE n--> markers."""
    blocks = []
    for chunk in re.split(r"\n\s*\n", md.strip()):
        chunk = chunk.strip()
        if not chunk:
            continue
        m = re.fullmatch(r"<!--TABLE (\d+)-->", chunk)
        if m:
            blocks.append(("tablemark", int(m.group(1))))
            continue
        if re.fullmatch(r"<!--.*?-->", chunk, re.S):
            continue
        if chunk.startswith("#"):
            level = len(chunk) - len(chunk.lstrip("#"))
            blocks.append((f"h{level}", chunk.lstrip("#").strip()))
            continue
        lines = chunk.splitlines()
        if all(ln.strip().startswith("|") for ln in lines if ln.strip()):
            rows = [[c.strip() for c in ln.strip().strip("|").split("|")] for ln in lines
                    if not re.fullmatch(r"\|?\s*:?-{2,}.*", ln.strip())]
            blocks.append(("table", None, rows, None))
            continue
        blocks.append(("p", " ".join(ln.strip() for ln in lines)))
    return blocks


def table1(nums):
    g = lambda k: nums.get(k, f"⟦{k}⟧")  # noqa: E731
    rows = [["Cohort", "Tissue", "Condition", "Platform", "Libraries in GEO", "Used here (disease / control)",
             "Read pairs (millions)", "Uniquely aligned (%)", "Mitochondrial share (%)", "Fragment length (nt)",
             "Used in"]]
    for ds, c in COHORTS.items():
        rows.append([ds, c["tissue"], c["cond"], c["platform"], c["geo"],
                     f"{g(f'N_USED_{ds}_DIS')} / {g(f'N_USED_{ds}_NOR') if g(f'N_USED_{ds}_NOR') != '0' else '–'}", g(f"READS_{ds}"), g(f"UNIQ_{ds}"),
                     g(f"MTPCT_{ds}"), g(f"FRAGLEN_{ds}"), c["used"]])
    title = "Table 1. Cohorts and sequencing summary."
    legend = ("Values are medians over the samples used. Mitochondrial share, percentage of fragments assigned to "
              "genes that fall on the mitochondrial genome (median over samples and pipelines). AD, aortic dissection; "
              "AAA, abdominal aortic aneurysm; CABG, coronary artery bypass grafting; TAA, thoracic aortic aneurysm.")
    return ("table", title, rows, legend)


def table2():
    md = (PARTS / "table2.md").read_text().strip()
    lines = md.splitlines()
    title = re.sub(r"\*\*", "", lines[0]).strip()
    body = [ln for ln in lines[1:] if ln.strip()]
    rows = [[c.strip() for c in ln.strip().strip("|").split("|")] for ln in body
            if not re.fullmatch(r"\|?\s*:?-{2,}.*", ln.strip())]
    return ("table", title, rows, None)


def figure_caption(n, caps, nums, missing):
    c = caps["main"][n]
    title = " ".join(resolve(c["title"], nums, missing).split())
    legend = " ".join(resolve(c["legend"], nums, missing).split())
    return ("figcap", n, title, legend)


def place_floats(body, floats_fig, floats_tab, problems):
    """Insert each caption/table directly after the paragraph that first cites it (PLOS read order)."""
    first_fig, first_tab, order = {}, {}, []
    for i, b in enumerate(body):
        if b[0] not in ("p",):
            continue
        for m in FIG_RE.finditer(b[1]):
            n = int(m.group(1))
            if n not in first_fig:
                first_fig[n] = i
                order.append(n)
        for m in TAB_RE.finditer(b[1]):
            n = int(m.group(1))
            first_tab.setdefault(n, i)
    if order != sorted(order):
        problems.append(f"Figures are first cited in the order {order}; PLOS asks for ascending order.")
    for n in floats_fig:
        if n not in first_fig:
            problems.append(f"Fig {n} is never cited in the text.")
    after = {}
    for n, i in first_tab.items():
        if n in floats_tab:
            after.setdefault(i, []).append(floats_tab[n])
    for n, i in first_fig.items():
        if n in floats_fig:
            after.setdefault(i, []).append(floats_fig[n])
    out = []
    for i, b in enumerate(body):
        if b[0] == "tablemark":
            continue
        out.append(b)
        out.extend(after.get(i, []))
    return out


def cite(blocks, refs):
    order = []

    def rep(m):
        keys = [k.strip().lstrip("@") for k in m.group(1).split(";")]
        ns = []
        for k in keys:
            if k not in refs:
                log.warning(f"unknown reference key {k}")
                continue
            if k not in order:
                order.append(k)
            ns.append(order.index(k) + 1)
        ns = sorted(set(ns))
        parts, i = [], 0
        while i < len(ns):
            j = i
            while j + 1 < len(ns) and ns[j + 1] == ns[j] + 1:
                j += 1
            parts.append(f"{ns[i]}–{ns[j]}" if j - i >= 2 else ",".join(map(str, ns[i:j + 1])))
            i = j + 1
        return "[" + ",".join(parts) + "]"

    pat = re.compile(r"\[(@[^\]]+)\]")
    new = []
    for b in blocks:
        if b[0] == "p":
            b = ("p", pat.sub(rep, b[1]))
        elif b[0] == "figcap":
            b = ("figcap", b[1], pat.sub(rep, b[2]), pat.sub(rep, b[3]))
        elif b[0] == "table":
            b = ("table", b[1], [[pat.sub(rep, c) for c in r] for r in b[2]], b[3] and pat.sub(rep, b[3]))
        new.append(b)
    return new, order


# --------------------------------------------------------------------------------------------- docx
INLINE = re.compile(r"(\*\*.+?\*\*|\*[^*\s][^*]*?\*|`[^`]+`|\^[^^]+\^)")


def add_runs(par, text, bold=False):
    from docx.shared import Pt
    text = text.replace("\\*", "∗")
    for tok in INLINE.split(text):
        if not tok:
            continue
        if tok.startswith("**") and tok.endswith("**"):
            add_runs(par, tok[2:-2], bold=True)
            continue
        r = par.add_run()
        if tok.startswith("`") and tok.endswith("`"):
            r.text = tok[1:-1]
            r.font.name = "Courier New"
            r.font.size = Pt(10)
        elif tok.startswith("^") and tok.endswith("^") and len(tok) > 2:
            r.text = tok[1:-1].replace("\u2217", "*")
            r.font.superscript = True
        elif tok.startswith("*") and tok.endswith("*") and len(tok) > 2:
            r.text = tok[1:-1]
            r.italic = True
        else:
            r.text = tok.replace("∗", "*")
        if bold:
            r.bold = True


def write_docx(path, front, blocks, refs_text, supp, decl, nums, missing, figdir=None):
    import docx
    from docx.enum.text import WD_ALIGN_PARAGRAPH
    from docx.oxml import OxmlElement
    from docx.oxml.ns import qn
    from docx.shared import Pt, Inches

    d = docx.Document()
    st = d.styles["Normal"]
    st.font.name = "Times New Roman"
    st.element.rPr.rFonts.set(qn("w:eastAsia"), "Times New Roman")
    st.font.size = Pt(12)
    st.paragraph_format.line_spacing = 2.0
    st.paragraph_format.space_after = Pt(0)
    for lvl, size in ((1, 16), (2, 13), (3, 12)):
        h = d.styles[f"Heading {lvl}"]
        h.font.name = "Times New Roman"
        h.element.rPr.rFonts.set(qn("w:eastAsia"), "Times New Roman")
        h.font.size = Pt(size)
        h.font.bold = True
        h.font.italic = False
        h.font.color.rgb = None
        rf = h.element.rPr.rFonts
        for att in ("w:asciiTheme", "w:hAnsiTheme", "w:eastAsiaTheme", "w:cstheme"):
            rf.attrib.pop(qn(att), None)
        rf.set(qn("w:ascii"), "Times New Roman"); rf.set(qn("w:hAnsi"), "Times New Roman")
        h.paragraph_format.line_spacing = 2.0
        h.paragraph_format.space_before = Pt(12)
        h.paragraph_format.space_after = Pt(0)
    sec = d.sections[0]
    sec.left_margin = sec.right_margin = sec.top_margin = sec.bottom_margin = Inches(1)
    ln = OxmlElement("w:lnNumType")
    ln.set(qn("w:countBy"), "1")
    ln.set(qn("w:restart"), "continuous")
    ln.set(qn("w:distance"), "360")
    sec._sectPr.append(ln)
    fp = sec.footer.paragraphs[0]
    fp.alignment = WD_ALIGN_PARAGRAPH.CENTER
    r = fp.add_run()
    for kind, txt in (("begin", None), (None, "PAGE"), ("end", None)):
        el = OxmlElement("w:fldChar" if kind else "w:instrText")
        if kind:
            el.set(qn("w:fldCharType"), kind)
        else:
            el.set(qn("xml:space"), "preserve")
            el.text = txt
        r._r.append(el)

    # title page
    p = d.add_paragraph()
    add_runs(p, resolve(front["title"], nums, missing), bold=True)
    p.runs[0].font.size = Pt(16) if p.runs else None
    p = d.add_paragraph()
    add_runs(p, "Short title: " + front["short_title"])
    d.add_paragraph()
    for key in ("authors", "affiliations"):
        p = d.add_paragraph()
        add_runs(p, decl[key])
    d.add_paragraph()
    p = d.add_paragraph()
    add_runs(p, fill(decl["corresponding"], nums, missing))
    d.add_page_break()

    d.add_heading("Abstract", level=1)
    p = d.add_paragraph()
    add_runs(p, " ".join(resolve(front["abstract"], nums, missing).split()))

    for b in blocks:
        if b[0] in ("h1", "h2", "h3"):
            d.add_heading(b[1], level=int(b[0][1]))
        elif b[0] == "p":
            add_runs(d.add_paragraph(), b[1])
        elif b[0] == "figcap":
            _, n, title, legend = b
            p = d.add_paragraph()
            add_runs(p, f"**Fig {n}. {title}** {legend}")
            if figdir is not None:
                png = Path(figdir) / f"Fig{n}.png"
                if png.exists():
                    d.add_picture(str(png), width=Inches(6.5))
        elif b[0] == "table":
            _, title, rows, legend = b
            p = d.add_paragraph()
            add_runs(p, f"**{title}**")
            t = d.add_table(rows=len(rows), cols=len(rows[0]))
            t.style = "Table Grid"
            for i, row in enumerate(rows):
                for j, cell in enumerate(row):
                    c = t.cell(i, j)
                    c.paragraphs[0].paragraph_format.line_spacing = 1.0
                    add_runs(c.paragraphs[0], cell, bold=(i == 0))
                    for run in c.paragraphs[0].runs:
                        run.font.size = Pt(9)
            if legend:
                p = d.add_paragraph()
                add_runs(p, legend)
            else:
                d.add_paragraph()

    d.add_heading("Acknowledgments", level=1)
    add_runs(d.add_paragraph(), decl["acknowledgments"])
    if decl.get("ai_use"):
        add_runs(d.add_paragraph(), decl["ai_use"])
    d.add_heading("References", level=1)
    for i, ref in enumerate(refs_text, 1):
        p = d.add_paragraph()
        add_runs(p, f"{i}. {ref}")
    d.add_heading("Supporting information", level=1)
    for lab, cap in supp:
        p = d.add_paragraph()
        head, _, rest = cap.partition(". ")
        add_runs(p, f"**{lab}. {head}.** {rest}" if rest else f"**{lab}. {head}**")
    d.save(str(path))


# --------------------------------------------------------------------------------------------- files
def check_tiff(path):
    from PIL import Image
    im = Image.open(path)
    w, h = im.size
    dpi = float(im.info.get("dpi", (0, 0))[0])
    mb = path.stat().st_size / 1e6
    issues = []
    if not (789 <= w <= 2250):
        issues.append(f"width {w} px (789–2250)")
    if h > 2625:
        issues.append(f"height {h} px (> 2625)")
    if not (299 <= round(dpi) <= 600):
        issues.append(f"{dpi:.0f} dpi (300–600)")
    if mb > 10:
        issues.append(f"{mb:.1f} MB (> 10)")
    if im.mode not in ("RGB", "L"):
        issues.append(f"mode {im.mode} (RGB, no alpha)")
    if im.info.get("compression") not in ("tiff_lzw",):
        issues.append(f"compression {im.info.get('compression')} (LZW)")
    return f"{path.name}: {w} x {h} px, {dpi:.0f} dpi, {mb:.1f} MB, {im.mode}" + (
        "  <-- " + "; ".join(issues) if issues else "  OK")


def supporting_tables(dest):
    td = tables_dir(cfg)
    spec = {
        1: ["T_pipeline_specific_gene.tsv"],
        2: ["T_annotation_summary_genes.tsv", "T_annotation_summary_transcripts.tsv", "T_annotation_context.tsv"],
        3: ["T_star_mapping.tsv", "T_htseq_special.tsv", "T_salmon_runinfo.tsv", "T_mito_share.tsv",
            "T_rseqc_infer_experiment.tsv", "T_strandedness.tsv"],
        4: ["T_candidates_ncRNA.tsv"],
        5: ["T_vascular_panel.tsv", "T_vascular_panel_missing.tsv"],
        6: sorted(p.name for p in td.glob("T_de_all_*.tsv.gz")),
        7: ["manuscript_numbers.tsv"],
    }
    made = []
    for n, files in spec.items():
        frames = {}
        for f in files:
            p = td / f
            if p.exists() and p.stat().st_size > 1:
                try:
                    frames[f.replace(".tsv.gz", "").replace(".tsv", "")[:31]] = pd.read_csv(p, sep="\t",
                                                                                              low_memory=False)
                except pd.errors.EmptyDataError:
                    pass
        if frames:
            out = dest / f"S{n}_Table.xlsx"
            with pd.ExcelWriter(out) as w:
                for sh, df in frames.items():
                    df.head(1_048_000).to_excel(w, sheet_name=sh, index=False)
            made.append(out.name)
    return made


def cover_letter(path, front, nums, decl, missing):
    import docx
    from docx.shared import Pt, Inches
    d = docx.Document()
    d.styles["Normal"].font.name = "Times New Roman"
    d.styles["Normal"].font.size = Pt(11)
    for s in d.sections:
        s.left_margin = s.right_margin = s.top_margin = s.bottom_margin = Inches(0.9)
    text = (PARTS / "cover_letter.md").read_text()
    text = resolve(text.replace("{{TITLE}}", front["title"]), nums, missing)
    for para in re.split(r"\n\s*\n", text.strip()):
        lines = [l.strip() for l in para.strip().split("\n") if l.strip()]
        par = d.add_paragraph()
        if len(lines) > 1 and all(len(l) < 100 for l in lines):        # address or signature block
            for i, l in enumerate(lines):
                add_runs(par, l)
                if i < len(lines) - 1:
                    par.add_run().add_break()
        else:
            add_runs(par, " ".join(para.split()))
    d.save(str(path))
    return text


# --------------------------------------------------------------------------------------------- main
def main():
    nums = load_numbers()
    missing = set()
    front = yaml.safe_load(open(PARTS / "front.yaml"))
    decl = yaml.safe_load(open(PARTS / "declarations.yaml"))
    caps = yaml.safe_load(open(PARTS / "captions.yaml"))
    refs = yaml.safe_load(open(PARTS / "references.yaml"))

    md = "\n\n".join(resolve((PARTS / f"{f}.md").read_text(), nums, missing)
                     for f in ("introduction", "methods", "results", "discussion"))
    body = md_blocks(md)
    figs = {n: figure_caption(n, caps, nums, missing) for n in caps["main"]}
    tabs = {1: table1(nums), 2: table2()}
    problems = []
    blocks = place_floats(body, figs, tabs, problems)
    blocks, order = cite(blocks, refs)
    refs_text = [refs[k] for k in order]
    unused = [k for k in refs if k not in order]

    supp = []
    for k, v in caps["supplementary"].items():
        cap = " ".join(resolve(v, nums, missing).split())
        if not cap:
            continue
        num = re.search(r"\d+", k).group()
        supp.append((f"S{num} {'Fig' if 'Fig' in k else 'Table'}", cap))

    # ---------------- files
    if DEST.exists():
        shutil.rmtree(DEST)
    (DEST / "figures").mkdir(parents=True)
    (DEST / "supporting").mkdir()
    fd = figs_dir(cfg)
    fig_report = []
    for n in sorted(caps["main"]):
        src = fd / f"Fig{n}.tif"
        if src.exists():
            shutil.copy2(src, DEST / "figures" / src.name)
            fig_report.append(check_tiff(DEST / "figures" / src.name))
        else:
            fig_report.append(f"Fig{n}.tif: MISSING in {fd}")
    for lab, _ in supp:
        if lab.endswith("Fig"):
            src = fd / f"{lab.replace(' ', '_')}.tif"
            if src.exists():
                shutil.copy2(src, DEST / "supporting" / src.name)
            else:
                fig_report.append(f"{src.name}: MISSING (caption kept; remove it or make the figure)")
    tables_made = supporting_tables(DEST / "supporting")
    for lab, _ in supp:
        if lab.endswith("Table") and f"{lab.replace(' ', '_')}.xlsx" not in tables_made:
            fig_report.append(f"{lab.replace(' ', '_')}.xlsx: no source table found")

    write_docx(DEST / "manuscript_PLOSONE.docx", front, blocks, refs_text, supp, decl, nums, missing)
    write_docx(DEST / "manuscript_PLOSONE_review_copy.docx", front, blocks, refs_text, supp, decl, nums, missing,
               figdir=fd)
    cover_text = ""
    if (PARTS / "cover_letter.md").exists():
        cover_text = cover_letter(DEST / "cover_letter.docx", front, nums, decl, missing)
    if (PARTS / "submission_form.md").exists():
        guide = (PARTS / "submission_form.md").read_text()
        for k, v in (("{{TITLE}}", front["title"]), ("{{SHORT_TITLE}}", front["short_title"]),
                     ("{{KEYWORDS}}", front.get("keywords", ""))):
            guide = guide.replace(k, v)
        (DEST / "SUBMISSION_GUIDE.md").write_text(guide)

    # markdown copy
    lines = [f"# {front['title']}", "", f"Short title: {front['short_title']}", "", "## Abstract", "",
             " ".join(resolve(front["abstract"], nums, set()).split()), ""]
    for b in blocks:
        if b[0][0] == "h":
            lines += ["#" * int(b[0][1]) + " " + b[1], ""]
        elif b[0] == "p":
            lines += [b[1], ""]
        elif b[0] == "figcap":
            lines += [f"**Fig {b[1]}. {b[2]}** {b[3]}", ""]
        elif b[0] == "table":
            lines += [f"**{b[1]}**", "", "| " + " | ".join(b[2][0]) + " |",
                      "|" + "---|" * len(b[2][0])] + ["| " + " | ".join(r) + " |" for r in b[2][1:]] + [""]
            if b[3]:
                lines += [b[3], ""]
    lines += ["## References", ""] + [f"{i}. {r}" for i, r in enumerate(refs_text, 1)]
    lines += ["", "## Supporting information", ""] + [f"**{lab}.** {cap}" for lab, cap in supp]
    full = "\n".join(lines)
    (DEST / "manuscript_PLOSONE.md").write_text(full + "\n")

    # ---------------- checks
    abstract = " ".join(resolve(front["abstract"], nums, set()).split())
    words_abs = len(abstract.split())
    body_words = sum(len(b[1].split()) for b in blocks if b[0] == "p")
    placeholders = sorted(set(re.findall(r"\[(?!\d)[^\[\]]{2,120}\]", full + " " + cover_text + " " + " ".join(map(str, decl.values())))))
    placeholders = [p for p in placeholders if not re.fullmatch(r"\[\d[\d,–]*\]", p)]
    placeholders = [p for p in placeholders if p not in ("[software]", "[Preprint]", "[Internet]")]
    low = full.lower()
    lint = [w for w in LINT if re.search(r"\b" + re.escape(w), low)]
    out = ["# PLOS ONE checks", "",
           f"- Title: {len(front['title'])} characters (limit 250) {'OK' if len(front['title']) <= 250 else 'TOO LONG'}",
           f"- Short title: {len(front['short_title'])} characters (limit 100) "
           f"{'OK' if len(front['short_title']) <= 100 else 'TOO LONG'}",
           f"- Abstract: {words_abs} words (limit 300) {'OK' if words_abs <= 300 else 'TOO LONG'}; "
           f"citations in abstract: {'none' if '[@' not in front['abstract'] else 'REMOVE'}",
           f"- Main text: {body_words:,} words in paragraphs; references: {len(refs_text)}",
           ""]
    long_titles = [n for n, b in figs.items() if len(b[2].split()) > 15]
    out.append("- Figure caption titles over 15 words: " + (", ".join(f"Fig {n}" for n in long_titles) or "none"))
    out += ["", "## Statements in the text checked against the numbers"]
    n_before = len(DECISIONS)
    for desc, expr in STORY:
        ok = evaluate(expr, nums)
        out.append(f"- {'PASS' if ok else 'FAIL - rewrite this sentence'}: {desc}   `{DECISIONS[-1][0]}`")
    del DECISIONS[n_before:]
    out += ["", f"## Values not filled ({len(missing)})", ", ".join(sorted(missing)) or "none", "",
            "## Placeholders still in square brackets (fill in declarations.yaml)",
            "\n".join(f"- {p}" for p in placeholders) or "none", "",
            "## Wording lint", ", ".join(lint) or "none", "",
            "## Figure order and placement", "\n".join(problems) or "Figures first cited in ascending order; "
            "every caption sits after the paragraph that first cites it.", "",
            "## Figure files (PLOS: TIFF, 789–2250 px wide, <= 2625 px high, 300–600 dpi, < 10 MB, RGB, LZW)",
            "\n".join(f"- {r}" for r in fig_report), "",
            "Text inside the figures is set at 5–8 pt; PLOS asks for 8–12 pt Arial at final size. PLOS waives "
            "figure formatting until provisional acceptance, so this can wait until then.", "",
            "## References not cited (left out of the list)", ", ".join(unused) or "none", "",
            "## Wording chosen by the numbers (TRUE = first wording used)"]
    seen = set()
    for expr, ok in DECISIONS:
        if expr in seen:
            continue
        seen.add(expr)
        out.append(f"- {'TRUE ' if ok else 'false'}  `{expr}`")
    (DEST / "CHECKS.md").write_text("\n".join(out) + "\n")
    log.info(f"PLOS ONE package: {DEST}")
    log.info(f"abstract {words_abs} words; {len(missing)} values missing; {len(placeholders)} placeholders; "
             f"{len(problems)} placement problems")


if __name__ == "__main__":
    main()
