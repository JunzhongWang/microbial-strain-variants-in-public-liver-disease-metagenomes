#!/usr/bin/env python3
"""Build the merged Supplementary Materials PDF, v4 (2026-12-24 revision).
cover -> Figures S1-S7 -> Supplementary Note S1 -> Tables S1-S32.
Figures are rasterised from docs/revision_v4/figures/figS*.pdf; tables from
docs/revision_v4/tables/ with fall-through to docs/submission/tables/.
Usage: build_supplementary_pdf_v4.py OUT.pdf
"""
import os
import re
import sys

import fitz  # pymupdf
import openpyxl
from reportlab.lib import colors
from reportlab.lib.pagesizes import landscape, letter
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.enums import TA_LEFT
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen import canvas as rl_canvas
from reportlab.platypus import (BaseDocTemplate, Frame, Image, KeepTogether,
                                NextPageTemplate, PageBreak, PageTemplate,
                                Paragraph, Spacer, Table, TableStyle)
from reportlab.platypus.paragraph import Paragraph as RLParagraph

# 2026-12-26 (v11): derived by scripts/v11/derive_supp_builder_v11.py
# TOC, figure loop list and 32 table blocks reordered/relabelled per
# scripts/v11/renumber_map_20261226.tsv (frozen old->new map).

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import build_submission_pdf as B  # fonts already registered there

# v5 (2026-12-25): paths and version tag can be overridden for later revisions;
# defaults reproduce the v4 build exactly.
REV = os.environ.get("M3A_REV", "revision_v4")
MS_NAME = os.environ.get("M3A_MS", "M3A_manuscript_v4_mSystems_20261224.md")
NOTE_NAME = os.environ.get("M3A_NOTE", "Supplementary_Note_S1_v4.md")
VER_TAG = os.environ.get("M3A_VER_TAG", "v4, 2026-12-24")
FIG_DIR = os.path.join(ROOT, "docs", REV, "figures")
TAB_DIR = os.path.join(ROOT, "docs", REV, "tables")
TAB_DIR_OLD = os.path.join(ROOT, "docs", "submission", "tables")
MS = os.path.join(ROOT, "docs", REV, MS_NAME)
MS_FALLBACK = MS


def TP(name):
    p = os.path.join(TAB_DIR, name)
    return p if os.path.exists(p) else os.path.join(TAB_DIR_OLD, name)
TMP = "/tmp/m3_supp_tmp"
os.makedirs(TMP, exist_ok=True)

PAGE_W, PAGE_H = letter
PAGE_LW, PAGE_LH = landscape(letter)  # 792 x 612
PORT = (60, 60, 54, 54)          # left, right, top, bottom -> text width 492
LAND = (36, 36, 44, 46)          # text width 720
PW, LW = PAGE_W - PORT[0] - PORT[1], PAGE_LW - LAND[0] - LAND[1]


def st(name, size, leading, **kw):
    kw.setdefault("fontName", "DejaVuSerif")
    kw.setdefault("alignment", TA_LEFT)
    return ParagraphStyle(name, fontSize=size, leading=leading, **kw)


ST = {
    "h1": st("h1", 16, 20, fontName="DejaVuSerif-Bold", spaceAfter=8),
    "h2": st("h2", 11.5, 15, fontName="DejaVuSerif-Bold", spaceBefore=2, spaceAfter=5),
    "h3": st("h3", 9.6, 12.5, fontName="DejaVuSerif-Bold", spaceBefore=6, spaceAfter=3),
    "body": st("body", 9.6, 12.6, spaceAfter=5),
    "cap": st("cap", 8.4, 10.8, spaceAfter=8),
    "cell": st("cell", 6.4, 7.8),
    "cellh": st("cellh", 6.4, 7.8, fontName="DejaVuSerif-Bold"),
}


class FooterCanvas(rl_canvas.Canvas):
    def __init__(self, *a, **k):
        rl_canvas.Canvas.__init__(self, *a, **k)
        self._saved = []

    def showPage(self):
        self._saved.append(dict(self.__dict__))
        self._startPage()

    def save(self):
        n = len(self._saved)
        for state in self._saved:
            self.__dict__.update(state)
            self.saveState()
            self.setFont("DejaVuSerif", 8.4)
            self.setFillColor(colors.black)
            self.drawCentredString(self._pagesize[0] / 2.0, 24, "Page %d of %d" % (self._pageNumber, n))
            self.restoreState()
            rl_canvas.Canvas.showPage(self)
        rl_canvas.Canvas.save(self)


def strip_md(t):
    # tags are dropped here: this helper is used for width measurement / plain text
    t = re.sub(r"</?(?:sup|sub)>", "", str(t))
    t = re.sub(r"`([^`]+)`", r"\1", t)
    t = t.replace("**", "").replace("*", "")
    return t


def rich_cell(t):
    """Render a table cell as ReportLab markup: strip markdown emphasis as before,
    but keep <sup>/<sub> as true <super>/<sub> tags and escape bare XML chars."""
    t = re.sub(r"`([^`]+)`", r"\1", str(t))
    t = t.replace("**", "").replace("*", "")
    stash = []

    def _keep(m):
        stash.append((m.group(1), m.group(2)))
        return "\x06%d\x06" % (len(stash) - 1)

    t = re.sub(r"<(sup|sub)>(.*?)</\1>", _keep, t)
    t = t.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")

    def _restore(m):
        kind, inner = stash[int(m.group(1))]
        tag = "super" if kind == "sup" else "sub"
        return "<%s>%s</%s>" % (tag, inner, tag)

    return re.sub(r"\x06(\d+)\x06", _restore, t)


def load_legends():
    out = {}
    for path in (MS_FALLBACK, MS):
        if not os.path.exists(path):
            continue
        md = B.clean_markdown(open(path, encoding="utf-8").read())
        blocks = B.parse_blocks(md)
        for kind, val in blocks:
            if kind == "bullets":
                for it in val:
                    m = re.match(r"\*\*((?:Figure|Table)\s+S?\d+)\.\*\*", it.strip())
                    if m:
                        out[m.group(1)] = it.strip()
    return out


def fig_flowable(pdf_path, caption, max_w, max_h):
    d = fitz.open(pdf_path)
    r = d[0].rect
    png = os.path.join(TMP, os.path.basename(pdf_path) + ".png")
    pix = d[0].get_pixmap(dpi=230)
    pix.save(png)
    w_pt, h_pt = r.width, r.height
    scale = min(max_w / w_pt, max_h / h_pt, 1.0)
    img = Image(png, width=w_pt * scale, height=h_pt * scale)
    return [Spacer(1, 6), img, Spacer(1, 10),
            RLParagraph(B.inline(caption), ST["cap"])]


def hdr_rich(h):
    """Header text with statistical p/P tokens rendered as italic capital P."""
    h = str(h).replace("_", " ")
    h = re.sub(r"(?<![A-Za-z])p(?![A-Za-z])", "\x01", h)
    h = re.sub(r"(?<![A-Za-z])P(?=\s*(?:[<>=≤≥]\s*[.\d]|\s+\d))", "\x01", h)
    h = h.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
    return h.replace("\x01", "<i>P</i>")


def make_grid(headers, rows, total_w, para=False, font_size=6.4, col_scale=None, header_bg=None, col_min=None, col_widths=None):
    ncol = len(headers)
    pad = 6.0

    def sw(t, bold=False):
        return pdfmetrics.stringWidth(strip_md(str(t)), "DejaVuSerif-Bold" if bold else "DejaVuSerif", font_size)

    minw, desw = [], []
    hdr = [str(h).replace("_", " ") for h in headers]
    for j in range(ncol):
        h = hdr[j]
        cells = [("" if j >= len(r) or r[j] is None else str(r[j])) for r in rows]
        # no mid-word break: width of the widest token in the header ...
        htoks = [w for w in strip_md(h).split() if w]
        mw = max([sw(w, True) for w in htoks] + [sw(h, True) * 0.45])
        # ... and in the data (so numbers such as 1.339e-06 never wrap)
        dtok = 0.0
        for c in cells:
            for w in str(c).split():
                dtok = max(dtok, sw(w))
        mw = max(mw, min(dtok, 58.0)) + pad
        dw = max([sw(h, True)] + [sw(c) for c in cells]) + pad
        minw.append(mw)
        # cap the appetite of long free-text columns so they cannot starve numeric ones
        desw.append(min(dw, 0.30 * total_w) if para else dw)
    if col_min:
        for j, wv in col_min.items():
            minw[j] = max(minw[j], wv)
            desw[j] = max(desw[j], minw[j])
    if sum(minw) > total_w:
        k = total_w / sum(minw)
        minw = [m * k for m in minw]
    extra = total_w - sum(minw)
    wants = [max(0.0, d - m) for d, m in zip(desw, minw)]
    if sum(wants) <= 0:
        widths = [m * total_w / sum(minw) for m in minw]
    else:
        widths = [m + extra * w / sum(wants) for m, w in zip(minw, wants)]
    if col_widths is not None:
        assert len(col_widths) == ncol
        widths = [w * total_w / sum(col_widths) for w in col_widths]
    data = []
    cellh_st = ParagraphStyle("cellhc", parent=ST["cellh"], fontSize=font_size, leading=font_size * 1.22)
    if para:
        cell_st = ParagraphStyle("cellc", parent=ST["cell"], fontSize=font_size, leading=font_size * 1.22)
        data.append([RLParagraph(hdr_rich(strip_md(str(h))), cellh_st) for h in hdr])
        for r in rows:
            data.append([RLParagraph(rich_cell("" if c is None else str(c)), cell_st) for c in r])
    else:
        data.append([RLParagraph(hdr_rich(h), cellh_st) for h in hdr])
        for r in rows:
            data.append(["" if c is None else str(c) for c in r])
    t = Table(data, colWidths=widths, repeatRows=1)
    style = [
        ("VALIGN", (0, 0), (-1, -1), "TOP"),
        ("LEFTPADDING", (0, 0), (-1, -1), 2.5),
        ("RIGHTPADDING", (0, 0), (-1, -1), 2.5),
        ("TOPPADDING", (0, 0), (-1, -1), 1.8),
        ("BOTTOMPADDING", (0, 0), (-1, -1), 1.8),
        ("LINEABOVE", (0, 0), (-1, 0), 0.8, colors.black),
        ("LINEBELOW", (0, 0), (-1, 0), 0.5, colors.black),
        ("LINEBELOW", (0, -1), (-1, -1), 0.8, colors.black),
        ("INNERGRID", (0, 0), (-1, -1), 0.2, colors.HexColor("#b8b8b8")),
    ]
    if header_bg:
        style.append(("BACKGROUND", (0, 0), (-1, 0), header_bg))
    if not para:
        style += [("FONTNAME", (0, 0), (-1, 0), "DejaVuSerif-Bold"),
                  ("FONTNAME", (0, 1), (-1, -1), "DejaVuSerif"),
                  ("FONTSIZE", (0, 0), (-1, -1), font_size),
                  ("LEADING", (0, 0), (-1, -1), font_size * 1.22)]
    t.setStyle(TableStyle(style))
    return t


def fmt_rows(rows, specs):
    """specs: {col_index: (kind, fmt)}; kind 'f' float with fmt, 'p' p-value, 'raw'."""
    out = []
    for r in rows:
        r = list(r)
        for j, (kind, f) in specs.items():
            if j >= len(r):
                continue
            try:
                x = float(r[j])
            except (TypeError, ValueError):
                continue
            if kind == 'f':
                r[j] = f % x
            elif kind == 'p':
                r[j] = ('%.2e' % x) if x < 0.001 else ('%.3f' % x)
        out.append(r)
    return out



def pretty_cell(c):
    if c is None:
        return ""
    if isinstance(c, bool):
        return str(c)
    if isinstance(c, (int,)):
        return str(c)
    if isinstance(c, float):
        if c != c:
            return ""
        if abs(c - round(c)) < 1e-9:
            return str(int(round(c)))
        if c != 0 and abs(c) < 1e-3:
            return "%.2e" % c
        return "%.4g" % c
    return str(c)


def fmt_sheet(vals):
    return [[pretty_cell(c) for c in r] for r in vals]


def blank_nan(rows, toks=("nan", "NaN", "None", "")):
    out = []
    for r in rows:
        out.append(["" if str(c).strip() in toks else c for c in r])
    return out

def tsv(path):
    lines = [l.rstrip("\n").split("\t") for l in open(path, encoding="utf-8") if l.strip()]
    return lines[0], lines[1:]


def main():
    out = sys.argv[1]
    legends = load_legends()
    story = []

    # ---------------- cover (portrait)
    story.append(Spacer(1, 120))
    story.append(RLParagraph("Supplementary Materials", ST["h1"]))
    story.append(Spacer(1, 10))
    story.append(RLParagraph(
        "<b>A detectability boundary for 3×-called microbial strain variants "
        "in public liver disease metagenomes</b>", ST["body"]))
    story.append(Spacer(1, 6))
    story.append(RLParagraph(
        "Jing Zhang, Xiaoya Huang, Man Liang, Xiangyu Chen, Zhaozhao Zhao, Chuan Cheng, "
        "Tiantian Pan, Junzhong Wang", ST["body"]))
    story.append(Spacer(1, 26))
    toc = [
        "Figure S1. Site-level QQ plots (Qin, Loomba, EPoS)",
        "Figure S2. Initial Loomba site-level LMM: per-block QQ diagnostics",
        "Figure S3. *P*-value distributions: species-level permutation *P* and site-level LMM *P*",
        "Figure S4. Species-inclusion threshold sensitivity (EPoS and Qin)",
        "Figure S5. Planning curve, sensitivity layers and equivalence bounds",
        "Figure S6. The first-run selection-bias incident",
        "Figure S7. Analysis workflow and decision chain",
        "Supplementary Note S1. How to read the null: exclusions, planning and exploratory boundaries",
        "Table S1. Calibration and overdispersion of the Poisson callability model against the read-share proxy",
        "Table S2. Orthogonal read-share abundance proxy and callability in Qin",
        "Table S3. Case status and callability at comparable abundance (Qin, 237 primary runs, 553 species)",
        "Table S4. Case\u2013status effect on callability at comparable abundance in EPoS (all 170 genotyped samples and the 155 HiSeq 2500 subset; 683 species)",
        "Table S5. Site-level association results: Qin, EPoS, Loomba, and the superseded first-run Qin analysis",
        "Table S6. Breadth-stratified Loomba site-level LMM block summary (3 blocks)",
        "Table S7. Initial Loomba site-level LMM block diagnostics (15 blocks; carrier gate)",
        "Table S8. Loomba sensitivity analyses (initial carrier-gate run) in blocks 103681, 102506 and 102321",
        "Table S9. Label-permutation calibration of the initial Loomba block-level LMM",
        "Table S10. Per-species callability and testability details for the three cohorts",
        "Table S11. Cross-cohort replication: Qin top-8 candidates, pairwise concordance, cohort summary",
        "Table S12. Abundance-level positive control in Qin (237 unique subjects)",
        "Table S13. Summary of the supplementary analyses (titration, covariate stratification, Loomba 20,000 permutations, EPoS batch test, EPoS site-level LMM, Qin technical structure, split-half, Discovery/Validation)",
        "Table S14. Qin run-level versus unique-subject sensitivity (27-block legacy probe)",
        "Table S15. Semi-synthetic Monte Carlo check of the detectability boundary \u03b480",
        "Table S16. Positive-control titration detection counts at *P* < 0.05, 0.01 and 0.001 (three cohorts)",
        "Table S17. Three-cohort random-effects meta-analysis of signed allele-frequency difference",
        "Table S18. Shared-site signed difference \u0394_s across cohorts (site-level concordance)",
        "Table S19. Linkage-disequilibrium-thinned shared-site concordance of \u0394_s across cohorts",
        "Table S20. Species-inclusion threshold sensitivity",
        "Table S21. Coverage-threshold sensitivity of the Qin species-level permutation test",
        "Table S22. Intermediate-dosage call fraction as a genotype-error proxy (102438, 102057)",
        "Table S23. Sensitivity layers across the three cohorts",
        "Table S24. Matching-scheme sensitivity (1:2, 1:3, caliper 0.10/0.50 SD)",
        "Table S25. Empirical-Bayes shrinkage of species-level signed delta",
        "Table S26. Disease-severity association in Qin (exploratory)",
        "Table S27. Taxonomy of the 73 shared species and the eight Qin nominal species",
        "Table S28. Annotation of species 102057 (Bonferroni- and BH-significant candidate)",
        "Table S29. Functional annotation of the 102057 candidate locus",
        "Table S30. Linkage disequilibrium among the top candidate sites (101378, 102580, 103694, 102057)",
        "Table S31. Minimum reporting items for strain-level case-control claims",
        "Table S32. Reproducibility manifest (versions, seeds, parameters, checksums, commands)",
        "Supplementary table number map (Table_number_map.tsv)",
    ]
    for x in toc:
        story.append(RLParagraph(B.inline(x), st("toc", 9.2, 13, leftIndent=10, firstLineIndent=-10)))
    story.append(Spacer(1, 20))
    story.append(RLParagraph(
        "Figure and table legends are given in the main text. All figures and tables are "
        "reproduced from the analysis repository under the release tag given in Data "
        "availability (Table S32 lists the archived commands, parameters and checksums).",
        st("note", 8.4, 11, textColor=colors.HexColor("#555555"))))

    # ---------------- Supplementary figures (ordered by first citation in main text;
    # file names match the displayed S numbers)
    story.append(PageBreak())
    story.append(RLParagraph("Supplementary Figures", ST["h2"]))
    for fn, lab, mh in [
        ("figS1_qq.pdf", "Figure S1", 330),            # QQ plots
        ("figS2_loomba_qq_blocks.pdf", "Figure S2", 545),  # diagnostic: Loomba per-block QQ
        ("figS3_pdist.pdf", "Figure S3", 330),         # p-value distributions
        ("figS4_threshold.pdf", "Figure S4", 230),     # threshold sensitivity
        ("figS5_sensitivity.pdf", "Figure S5", 340),   # planning / layers / equivalence
        ("figS6_incident.pdf", "Figure S6", 300),     # v1 selection-bias incident
        ("figS7_workflow.pdf", "Figure S7", 545),      # analysis workflow
    ]:
        story += fig_flowable(os.path.join(FIG_DIR, fn), legends[lab], PW, mh)
        story.append(PageBreak())

    # ---------------- Supplementary Note S1 (portrait)
    note_path = os.path.join(ROOT, "docs", REV, NOTE_NAME)
    if os.path.exists(note_path):
        for ln in open(note_path, encoding="utf-8").read().split("\n"):
            t = ln.rstrip()
            if not t.strip():
                continue
            if t.startswith("### "):
                story.append(RLParagraph(B.inline(t[4:]), st("nh3", 9.1, 11.6, fontName="DejaVuSerif-Bold",
                                                             spaceBefore=5, spaceAfter=1.5)))
            elif t.startswith("## "):
                story.append(RLParagraph(B.inline(t[3:]), st("nh2", 10.8, 13.5, fontName="DejaVuSerif-Bold",
                                                             spaceBefore=6, spaceAfter=3)))
            elif t.startswith("# "):
                story.append(RLParagraph(B.inline(t[2:]), st("nh1", 14, 17, fontName="DejaVuSerif-Bold", spaceAfter=5)))
            elif t.startswith("- "):
                story.append(RLParagraph(B.inline("\u2022 " + t[2:]), st("nb", 7.8, 9.5, leftIndent=10,
                                                                           firstLineIndent=-10, spaceAfter=2.5)))
            else:
                story.append(RLParagraph(B.inline(t), st("nbody", 7.8, 9.5, spaceAfter=3)))

    # ---------------- tables (landscape)
    story.append(NextPageTemplate("land"))
    story.append(PageBreak())
    story.append(RLParagraph("Supplementary Tables", ST["h2"]))

    def tsv_subset(path, cols):
        import csv
        with open(path, encoding="utf-8") as f:
            r = list(csv.DictReader(f, delimiter="\t"))
        return cols, [[row.get(c, "") for c in cols] for row in r]

    def tab_head(new_lab, title, first=False):
        if not first:
            story.append(PageBreak())
        story.append(RLParagraph("Table %s. %s" % (new_lab, B.inline(title)), ST["h3"]))
        story.append(RLParagraph(B.inline(legends[f"Table {new_lab}"].replace(f"**Table {new_lab}.** ", "")), ST["cap"]))

    # ---- tables ordered by first citation in the main text (v11, 2026-12-26: S1-S32 ascending)
    # Table S1: Calibration and overdispersion of the Poisson callability model against the read-share proxy ...
    tab_head("S1", "Calibration and overdispersion of the Poisson callability model against the read-share proxy (Qin, 237 primary runs, 799 species; deciles D1-D10 of mean read share; dispersion index is the squared deviation of the observed callable fraction from the Poisson prediction divided by the binomial sampling variance at n = 237, summarized by median).", first=True)
    h28, rows28 = tsv(TP("Table_S28_readshare_fit_v4.tsv"))
    hdr28 = ["decile", "species", "read share med (%)", "obs callable med", "pred med", "obs/pred med", "dispersion med"]
    rows28 = fmt_rows(rows28, {2: ("f", "%.3g"), 3: ("f", "%.3g"), 4: ("f", "%.3g"), 5: ("f", "%.3g"), 6: ("f", "%.3g")})
    story.append(make_grid(hdr28, rows28, LW, para=False, font_size=6.8))

    # Table S2: Orthogonal read-share abundance proxy and callability in Qin.
    tab_head("S2", "Orthogonal read-share abundance proxy and callability in Qin.")
    h19, rows19 = tsv(TP("Table_S19_readshare_callability.tsv"))
    rows19 = fmt_rows(rows19, {2: ("f", "%.1f"), 3: ("f", "%.3f"), 4: ("f", "%.3g"),
                               5: ("f", "%.3g")})
    story.append(make_grid(h19, rows19, LW, para=False, font_size=5.6))

    # Table S3: Case status and callability at comparable abundance (Qin, 237 primary runs, 553 species; quas...
    tab_head("S3", "Case status and callability at comparable abundance (Qin, 237 primary runs, 553 species; quasi-binomial GLM with log10 read share and log10 total assigned reads; sample-level dispersion).")
    h30, rows30 = tsv(TP("Table_S30_case_callability_v4.tsv"))
    hdr30 = ["species", "eligible sites", "samples with reads", "OR case", "p", "q (BH)", "phi",
             "OR per 10x share", "OR case (spline)", "p (spline)"]
    story.append(make_grid(hdr30, rows30, LW, para=False, font_size=5.8))

    # Table S4: Case\u2013status effect on callability at comparable abundance in EPoS (all 170 genotyped sam...
    tab_head("S4", "Case\u2013status effect on callability at comparable abundance in EPoS (all 170 genotyped samples and the 155 HiSeq 2500 subset; 683 species with \u226550 eligible sites and reads in \u226530 samples; quasi-binomial GLM with log10 read share and log10 total assigned reads; sample-level dispersion).")
    h31, rows31 = tsv(TP("Table_S31_epos_case_callability_v4.tsv"))
    hdr31 = ["species", "sites all", "samples all", "cases all", "controls all", "OR case all", "P all", "BH q all",
             "phi all", "OR per 10x all", "spline OR all", "spline P all", "spline q all",
             "samples HiSeq", "cases HiSeq", "controls HiSeq", "OR case HiSeq", "P HiSeq", "BH q HiSeq",
             "phi HiSeq", "OR per 10x HiSeq"]
    rows31 = blank_nan(rows31)
    story.append(make_grid(hdr31, rows31, LW, para=True, font_size=5.4))

    # Table S5: Site-level association results.
    tab_head("S5", "Site-level association results.")
    h, rows = tsv(TP("Table_S1_site_level_summary_v4.tsv"))
    story.append(make_grid(h, rows, LW, para=True, font_size=6.4))

    # Table S6: Breadth-stratified Loomba site-level LMM block summary (3 blocks).
    tab_head("S6", "Breadth-stratified Loomba site-level LMM block summary (3 blocks).")
    h25, rows25 = tsv(TP("Table_S25_loomba_breadth_blocks_v4.tsv"))
    hdr25 = ["species", "n", "cases", "controls", "sites", "min p", "p<.05 obs", "expected",
             "lambda", "trim lambda"]
    rows25 = fmt_rows(rows25, {5: ("f", "%.3g"), 7: ("f", "%.1f"), 8: ("f", "%.2f"), 9: ("f", "%.2f")})
    story.append(make_grid(hdr25, rows25, LW, para=False, font_size=6.6))

    # Table S7: Initial Loomba site-level LMM block diagnostics (15 blocks; mean coverage >=10x carrier gate).
    tab_head("S7", "Initial Loomba site-level LMM block diagnostics (15 blocks; mean coverage >=10x carrier gate).")
    h22, rows22 = tsv(TP("Table_S22_loomba_block_diag_v4.tsv"))
    rows22 = fmt_rows(rows22, {3: ("f", "%.3f"), 4: ("f", "%.3f"), 5: ("f", "%.3f"),
                               6: ("f", "%.3f"), 7: ("f", "%.1f"), 8: ("f", "%.3f"),
                               9: ("f", "%.2f"), 10: ("f", "%.2f"), 12: ("f", "%.1f"),
                               13: ("f", "%.1f"), 15: ("f", "%.1f"), 16: ("f", "%.3g"),
                               17: ("f", "%.3f"), 18: ("f", "%.3f")})
    story.append(make_grid(h22, rows22, LW, para=False, font_size=5.5))

    # Table S8: Loomba sensitivity analyses (initial carrier-gate run) in blocks 103681, 102506 and 102321.
    tab_head("S8", "Loomba sensitivity analyses (initial carrier-gate run) in blocks 103681, 102506 and 102321.")
    h23, rows23 = tsv(TP("Table_S23_loomba_sensitivity_v4.tsv"))
    rows23 = fmt_rows(rows23, {4: ("f", "%.1f"), 5: ("f", "%.3g"), 6: ("f", "%.3f"),
                               7: ("f", "%.3f"), 8: ("f", "%.3f")})
    story.append(make_grid(h23, rows23, LW, para=True, font_size=6.0))

    # Table S9: Label-permutation calibration of the initial Loomba block-level LMM (carrier-gate run).
    tab_head("S9", "Label-permutation calibration of the initial Loomba block-level LMM (carrier-gate run).")
    h24, rows24 = tsv(TP("Table_S24_loomba_permutation_v4.tsv"))
    idx24 = [h24.index(c) for c in ["species", "n_perm", "n05_obs", "n05_null_median", "n05_null_q025",
                                    "n05_null_q975", "n05_emp_p", "min_p_obs", "min_p_null_median",
                                    "min_p_emp_p", "lambda_obs", "lambda_null_median", "lambda_null_q025",
                                    "lambda_null_q975", "lambda_emp_p", "lambda_trim_obs",
                                    "lambda_trim_null_median", "lambda_trim_emp_p"]]
    hdr24 = ["species", "n perm", "p<.05 obs", "p<.05 null med", "2.5%", "97.5%", "P(obs)",
             "min p obs", "min p null med", "P(obs)", "lambda obs", "lambda null med", "2.5%",
             "97.5%", "P(obs)", "trim lambda", "trim null med", "P(obs)"]
    rows24 = [[r[i] for i in idx24] for r in rows24]
    rows24 = fmt_rows(rows24, {3: ("f", "%.1f"), 4: ("f", "%.0f"), 5: ("f", "%.0f"), 6: ("f", "%.3f"),
                               7: ("f", "%.3g"), 8: ("f", "%.3g"), 9: ("f", "%.3f"), 10: ("f", "%.3f"),
                               11: ("f", "%.2f"), 12: ("f", "%.2f"), 13: ("f", "%.2f"), 14: ("f", "%.3f"),
                               15: ("f", "%.2f"), 16: ("f", "%.2f"), 17: ("f", "%.3f")})
    story.append(make_grid(hdr24, rows24, LW, para=False, font_size=5.7))

    # Table S10: Per-species callability and testability details (three cohorts).
    tab_head("S10", "Per-species callability and testability details (three cohorts).")
    h, rows = tsv(TP("Table_S2_per_species_three_cohorts_v4.tsv"))
    story.append(make_grid(h, rows, LW, para=False, font_size=6.0, col_min={2: 111.0}))

    # Table S11: Cross-cohort replication.
    tab_head("S11", "Cross-cohort replication.")
    wb = openpyxl.load_workbook(TP("Table_S3_cross_cohort_replication.xlsx"), data_only=True)
    sheet_titles = {
        "A_Qin_top8_vs_replication": "A. Qin top-8 candidate species tested in EPoS and Loomba.",
        "B_pairwise_concordance": "B. Pairwise concordance across cohorts (shared species, Spearman \u03c1, top-ten overlap).",
        "C_cohort_summary": "C. Per-cohort nominal-excess summary (all three cohorts at 20,000 permutations).",
    }
    for name in wb.sheetnames:
        ws = wb[name]
        vals = [[("" if c is None else c) for c in r] for r in ws.iter_rows(values_only=True)]
        vals = [r for r in vals if any(str(c).strip() for c in r)]
        if not vals:
            continue
        vals = fmt_sheet(vals)
        story.append(RLParagraph(sheet_titles.get(name, name), st("sub", 8.8, 12, spaceBefore=8, spaceAfter=3)))
        story.append(make_grid(vals[0], vals[1:], LW, para=True, font_size=6.6))
        story.append(Spacer(1, 6))

    # Table S12: Abundance-level positive control in Qin (237 unique subjects).
    s17 = TP("Table_S17_abundance_positive_control_qin.tsv")
    if os.path.exists(s17):
        tab_head("S12", "Abundance-level positive control in Qin (237 unique subjects).")
        h17, rows17 = tsv(s17)
        story.append(make_grid(h17, rows17, LW, para=False, font_size=5.8))

    # Table S13: Summary of the supplementary analyses.
    tab_head("S13", "Summary of the supplementary analyses.")
    h4, rows4 = tsv(TP("Table_S4_extra_analyses.tsv"))
    story.append(make_grid(h4, rows4, LW, para=True, font_size=6.4))

    # Table S14: Qin run-level versus unique-subject sensitivity (27-block legacy probe).
    s16 = TP("Table_S16_qin_unique_sample_sensitivity.tsv")
    if os.path.exists(s16):
        tab_head("S14", "Qin run-level versus unique-subject sensitivity (27-block legacy probe).")
        h16, rows16 = tsv(s16)
        story.append(make_grid(h16, rows16, LW, para=False, font_size=6.2))

    # Table S15: Semi-synthetic Monte Carlo check of the detectability boundary \u03b480.
    tab_head("S15", "Semi-synthetic Monte Carlo check of the detectability boundary \u03b480.")
    h20, rows20 = tsv(TP("Table_S20_d80_mc_v4.tsv"))
    rows20 = fmt_rows(rows20, {2: ("f", "%.4f"), 3: ("f", "%.4f"), 4: ("f", "%.4f"),
                               5: ("f", "%.4f"), 6: ("f", "%.3f"), 7: ("f", "%.4f"),
                               8: ("f", "%.3f")})
    story.append(make_grid(h20, rows20, LW, para=False, font_size=5.9))

    # Table S16: Positive-control titration detection counts (species 102438, matched design; 11 injected-site...
    tab_head("S16", "Positive-control titration detection counts (species 102438, matched design; 11 injected-site levels x 20 draws per cohort; draws detected at *P* < 0.05, *P* < 0.01 and *P* < 0.001).")
    h29, rows29 = tsv(TP("Table_S29_titration_counts_v4.tsv"))
    story.append(make_grid(h29, rows29, LW, para=False, font_size=6.0))

    # Table S17: Three-cohort random-effects meta-analysis of signed \u03b4.
    tab_head("S17", "Three-cohort random-effects meta-analysis of signed \u03b4.")
    h7m, rows7m = tsv_subset(TP("Table_S7_meta_three_cohort_v4.tsv"),
                             ["species", "k", "cohorts", "re", "ci_lo", "ci_hi", "p_re", "q_re", "I2", "same_sign"])
    h7m = ["species", "k", "cohorts", "pooled delta", "CI low", "CI high", "p", "q BH", "I2", "same sign"]
    rows7m = fmt_rows(rows7m, {3: ("f", "%.4f"), 4: ("f", "%.4f"), 5: ("f", "%.4f"),
                               6: ("p", None), 7: ("p", None), 8: ("f", "%.1f")})
    story.append(make_grid(h7m, rows7m, LW, para=False, font_size=6.6))

    # Table S18: Shared-site signed difference \u0394_s across cohorts.
    tab_head("S18", "Shared-site signed difference \u0394_s across cohorts.")
    h18, rows18 = tsv(TP("Table_S18_shared_site_ds.tsv"))
    rows18 = fmt_rows(rows18, {4: ("f", "%.3f"), 5: ("f", "%.3f"), 6: ("p", None)})
    story.append(make_grid(h18, rows18, LW, para=True, font_size=6.2))

    # Table S19: Linkage-disequilibrium-thinned shared-site concordance of \u0394_s across cohorts (108 specie...
    tab_head("S19", "Linkage-disequilibrium-thinned shared-site concordance of \u0394_s across cohorts (108 species\u2013pair combinations with \u226530 shared sites; one site per non-overlapping 5-kb or 10-kb window; window-permutation *P* and BH q, window-bootstrap 95% CI).")
    h32, rows32 = tsv(TP("Table_S32_ds_ld_thin_v4.tsv"))
    hdr32 = ["pair", "species", "n shared", "rho site", "p site", "q site", "n 5kb", "rho 5kb", "p perm 5kb", "q 5kb",
             "lo 5kb", "hi 5kb", "n 10kb", "rho 10kb", "p perm 10kb", "q 10kb", "lo 10kb", "hi 10kb"]
    story.append(make_grid(hdr32, rows32, LW, para=False, font_size=5.4))

    # Table S20: Species-inclusion threshold sensitivity.
    tab_head("S20", "Species-inclusion threshold sensitivity.")
    h10, rows10 = tsv(TP("Table_S10_threshold_sensitivity_v4.tsv"))
    rows10 = fmt_rows(rows10, {4: ("f", "%.2f"), 5: ("p", None), 6: ("f", "%.2e"), 8: ("p", None),
                               10: ("f", "%.2f"), 11: ("f", "%.2f")})
    story.append(make_grid(h10, rows10, LW, para=True, font_size=6.2))

    # Table S21: Coverage-threshold sensitivity of the Qin species-level permutation test (31 canonical specie...
    tab_head("S21", "Coverage-threshold sensitivity of the Qin species-level permutation test (31 canonical species; pairs restricted to both members at species mean coverage >=5x or >=10x).")
    h26, rows26 = tsv(TP("Table_S26_coverage_gate_v4.tsv"))
    rows26 = fmt_rows(rows26, {7: ("f", "%.5f"), 8: ("f", "%.5f")})
    story.append(make_grid(h26, rows26, LW, para=False, font_size=5.8))

    # Table S22: Intermediate-dosage (0.2 < dosage < 0.8) call fraction as a genotype-error proxy by species m...
    tab_head("S22", "Intermediate-dosage (0.2 < dosage < 0.8) call fraction as a genotype-error proxy by species mean-coverage bin (Qin).")
    h27, rows27 = tsv(TP("Table_S27_intermediate_dosage_v4.tsv"))
    rows27 = fmt_rows(rows27, {5: ("f", "%.4f")})
    story.append(make_grid(h27, rows27, LW, para=False, font_size=7.4))

    # Table S23: Sensitivity layers across the three cohorts.
    tab_head("S23", "Sensitivity layers across the three cohorts.")
    h11, rows11 = tsv_subset(TP("Table_S9a_robustness_summary.tsv"),
                             ["cohort", "layer", "description", "n_species_evaluated", "n_nominal_p05",
                              "n_Bonferroni", "spearman_rho_vs_baseline", "spearman_rho_ci_low",
                              "spearman_rho_ci_high", "max_abs_dp", "median_abs_dp",
                              "n_baseline_nominal_retained"])
    story.append(RLParagraph("A. Summary per cohort and layer.", st("sub", 8.8, 12, spaceBefore=4, spaceAfter=3)))
    story.append(make_grid(h11, rows11, LW, para=True, font_size=5.9))
    story.append(Spacer(1, 8))
    h11b, rows11b = tsv(TP("Table_S9b_robustness_candidates.tsv"))
    story.append(RLParagraph(B.inline("B. Candidate species under each layer (*P*; number of sites in parentheses per layer header)."),
                             st("sub", 8.8, 12, spaceBefore=6, spaceAfter=3)))
    story.append(make_grid(h11b, rows11b, LW, para=False, font_size=6.4))

    # Table S24: Matching-scheme sensitivity.
    s14 = TP("Table_S14_matching_sensitivity.tsv")
    if os.path.exists(s14):
        tab_head("S24", "Matching-scheme sensitivity.")
        h12, rows12 = tsv(s14)
        h12 = ["cohort", "config", "controls per case", "caliper SD", "n species", "min pairs",
               "median pairs", "max pairs", "nominal p<0.05", "Bonferroni", "rho vs baseline",
               "retained", "lost", "gained", "P 102057", "P 102580", "P 100271", "P 103694",
               "P 102545", "P 101378", "P 100041", "P 101300"]
        rows12 = fmt_rows(rows12, {4: ("f", "%.0f"), 5: ("f", "%.0f"), 6: ("f", "%.0f"), 7: ("f", "%.0f"),
                                   10: ("f", "%.2f"), 14: ("p", None), 15: ("p", None), 16: ("p", None),
                                   17: ("p", None), 18: ("p", None), 19: ("p", None), 20: ("p", None),
                                   21: ("p", None)})
        rows12 = blank_nan(rows12)
        story.append(make_grid(h12, rows12, LW, para=True, font_size=5.6))

    # Table S25: Empirical-Bayes shrinkage of species-level signed delta.
    tab_head("S25", "Empirical-Bayes shrinkage of species-level signed delta.")
    h13, rows13 = tsv(TP("Table_S13_shrinkage_summary_v4.tsv"))
    story.append(make_grid(h13, rows13, LW, para=True, font_size=7.4))

    # Table S26: Disease-severity association in Qin (exploratory).
    tab_head("S26", "Disease-severity association in Qin (exploratory).")
    h14, rows14 = tsv_subset(TP("Table_S14_severity_gradient_v4.tsv"),
                             ["species", "n_sites_tested", "n_site_p05", "expected_p05", "min_site_p",
                              "agg_rho_meld", "agg_p_meld", "agg_rho_cp", "agg_p_cp", "cp_bc_minus_a", "cp_p",
                              "q_BH_p_meld", "q_BH_p_cp", "q_BH_cp_p"])
    h14 = ["species", "n sites tested", "n site p05", "expected p05", "min site p", "agg rho meld",
           "agg p meld", "agg rho cp", "agg p cp", "cp bc minus a", "cp p",
           "q BH (MELD)", "q BH (CP)", "q BH (CP p)"]
    rows14 = fmt_rows(rows14, {4: ("p", None), 5: ("f", "%.3f"), 6: ("p", None), 7: ("f", "%.3f"),
                               8: ("p", None), 9: ("f", "%.3f"), 10: ("p", None),
                               11: ("f", "%.3g"), 12: ("f", "%.3g"), 13: ("f", "%.3g")})
    story.append(make_grid(h14, rows14, LW, para=False, font_size=5.6))

    # Table S27: Taxonomy of the shared and candidate species.
    tab_head("S27", "Taxonomy of the shared and candidate species.")
    h15, rows15 = tsv(TP("Table_S15_taxonomy_v4.tsv"))
    rows15 = fmt_rows(rows15, {5: ("f", "%.0f")})
    story.append(make_grid(h15, rows15, LW, para=False, font_size=5.8))

    # Table S28: Annotation of species 102057 (Bonferroni- and BH-significant candidate).
    tab_head("S28", "Annotation of species 102057 (Bonferroni- and BH-significant candidate).")
    h9c, rows9c = tsv_subset(TP("Table_S10_102057_candidate.tsv"),
                             ["site", "p_lmm_v3", "beta_lmm_v3", "af", "n_pairs",
                              "consequence", "aa_change", "homolog_name", "KO", "pident", "pfam"])
    h9c_show = ["site", "p", "beta", "AF", "pairs", "consequence", "AA change",
                "gene", "KO", "identity (%)", "Pfam"]
    for r in rows9c:
        r[0] = r[0].split("|", 1)[1] if "|" in r[0] else r[0]
    rows9c = fmt_rows(rows9c, {1: ("p", None), 2: ("f", "%.3f"), 3: ("f", "%.3f"), 9: ("f", "%.1f")})
    story.append(make_grid(h9c_show, rows9c, LW, para=True, font_size=6.0))

    # Table S29: Functional annotation of the 102057 candidate locus.
    tab_head("S29", "Functional annotation of the 102057 candidate locus.")
    h8, rows8 = tsv_subset(TP("Table_S7_candidate_annotation.tsv"),
                           ["species", "top_site", "top_beta", "top_p", "top_consequence",
                            "n_synonymous_in_top10", "n_intergenic_in_top10", "n_missense_in_top10",
                            "homolog_short", "top_homolog_identity_pct"])
    rows8 = fmt_rows(rows8, {2: ("f", "%.3f"), 3: ("p", None), 9: ("f", "%.1f")})
    story.append(make_grid(h8, rows8, LW, para=True, font_size=6.4))

    # Table S30: Linkage disequilibrium among the top candidate sites.
    tab_head("S30", "Linkage disequilibrium among the top candidate sites.")
    h21, rows21 = tsv(TP("Table_S21_ld_top_sites_v4.tsv"))
    story.append(make_grid(h21, rows21, LW, para=False, font_size=6.0))

    # Table S31: Minimum reporting items for strain-level case\u2013control claims.
    s15 = TP("Table_S15_minimum_reporting.tsv")
    if os.path.exists(s15):
        tab_head("S31", "Minimum reporting items for strain-level case\u2013control claims.")
        h16r, rows16r = tsv(s15)
        story.append(make_grid(h16r, rows16r, LW, para=True, font_size=7.0))

    # Table S32: Reproducibility manifest.
    tab_head("S32", "Reproducibility manifest.")
    h17m, rows17m = tsv(TP("Table_S17_reproducibility_v4.tsv"))
    story.append(make_grid(h17m, rows17m, LW, para=True, font_size=5.9))

    # Supplementary table number map (Table_number_map.tsv), unnumbered (v11.3, 2026-12-26)
    story.append(PageBreak())
    story.append(RLParagraph("Supplementary table number map (Table_number_map.tsv)", ST["h3"]))
    story.append(RLParagraph(
        "Printed table numbers follow first citation in the main text. Each row gives the printed "
        "supplementary table number, canonical file, location, source file, sheet (where archived), "
        "number of data rows and status; where recorded, status also gives the first-submission "
        "number. The machine-readable Table_number_map.tsv, distributed with the supplementary "
        "tables, additionally lists each file's type and MD5.", ST["cap"]))
    hmap, rowsmap = tsv(os.path.join(ROOT, "docs", REV, "tables_canonical", "Table_number_map.tsv"))
    map_keep = ["supplement_table", "canonical_file", "location", "source_file", "source_sheet", "data_rows", "status"]
    map_idx = [hmap.index(c) for c in map_keep]
    hmap = ["printed no.", "canonical file", "location", "source file", "sheet", "rows", "status"]
    rowsmap = [[r[i] for i in map_idx] for r in rowsmap]
    story.append(make_grid(hmap, rowsmap, LW, para=True, font_size=5.5, col_widths=[44, 144, 52, 208, 88, 24, 160]))

    # ---------------- doc with two page templates
    def mk_land(c, doc):
        pass

    doc = BaseDocTemplate(out, pagesize=letter,
                          title=f"Supplementary Materials ({VER_TAG}) — A detectability boundary for 3×-called microbial strain variants in public liver disease metagenomes",
                          author="Jing Zhang et al.")
    f_port = Frame(PORT[0], PORT[3], PW, PAGE_H - PORT[2] - PORT[3], id="port", leftPadding=0,
                   rightPadding=0, topPadding=0, bottomPadding=0)
    f_land = Frame(LAND[0], LAND[3], LW, PAGE_LH - LAND[2] - LAND[3], id="land", leftPadding=0,
                   rightPadding=0, topPadding=0, bottomPadding=0)
    doc.addPageTemplates([
        PageTemplate(id="port", frames=[f_port], pagesize=letter),
        PageTemplate(id="land", frames=[f_land], pagesize=landscape(letter)),
    ])
    doc.build(story, canvasmaker=FooterCanvas)
    print("written", out)


if __name__ == "__main__":
    main()
