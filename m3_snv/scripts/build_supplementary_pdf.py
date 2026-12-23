#!/usr/bin/env python3
"""Build the merged Supplementary Materials PDF:
   cover -> Figure S1 -> Figure S2 -> Table S1 -> Table S2 -> Table S3 -> Table S4
Figures are rasterised from docs/figures/figS*.pdf; tables from docs/submission/tables/.
Usage: build_supplementary_pdf.py OUT.pdf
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

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import build_submission_pdf as B  # fonts already registered there

FIG_DIR = os.path.join(ROOT, "docs", "figures")
TAB_DIR = os.path.join(ROOT, "docs", "submission", "tables")
MS = os.path.join(ROOT, "docs", "M3A_manuscript_v2_mSystems_20261222.md")
MS_FALLBACK = os.path.join(ROOT, "docs", "M3A_manuscript_draft_v1_20261122.md")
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
    t = re.sub(r"`([^`]+)`", r"\1", t)
    t = t.replace("**", "").replace("*", "")
    return t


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


def make_grid(headers, rows, total_w, para=False, font_size=6.4, col_scale=None, header_bg=None):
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
    if sum(minw) > total_w:
        k = total_w / sum(minw)
        minw = [m * k for m in minw]
    extra = total_w - sum(minw)
    wants = [max(0.0, d - m) for d, m in zip(desw, minw)]
    if sum(wants) <= 0:
        widths = [m * total_w / sum(minw) for m in minw]
    else:
        widths = [m + extra * w / sum(wants) for m, w in zip(minw, wants)]
    data = []
    if para:
        cell_st = ParagraphStyle("cellc", parent=ST["cell"], fontSize=font_size, leading=font_size * 1.22)
        cellh_st = ParagraphStyle("cellhc", parent=ST["cellh"], fontSize=font_size, leading=font_size * 1.22)
        data.append([RLParagraph(strip_md(str(h)), cellh_st) for h in hdr])
        for r in rows:
            data.append([RLParagraph(strip_md("" if c is None else str(c)), cell_st) for c in r])
    else:
        data.append(list(hdr))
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
                  ("FONTSIZE", (0, 0), (-1, -1), font_size)]
    t.setStyle(TableStyle(style))
    return t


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
        "<b>Abundance not disease limits microbial strain variant detection "
        "in public liver disease metagenomes</b>", ST["body"]))
    story.append(Spacer(1, 6))
    story.append(RLParagraph(
        "Jing Zhang, Xiaoya Huang, Man Liang, Xiangyu Chen, Zhaozhao Zhao, Chuan Cheng, "
        "Tiantian Pan, Junzhong Wang", ST["body"]))
    story.append(Spacer(1, 26))
    toc = [
        "Figure S1. Site-level QQ plots (Qin v4, Loomba, EPoS)",
        "Figure S2. The v1 selection-bias incident",
        "Table S1. Per-species callability and testability details for the three cohorts",
        "Table S2. Site-level association results: Qin v4, EPoS, Loomba, and the superseded Qin v1 run",
        "Table S3. Cross-cohort replication: Qin top-8 candidates, pairwise concordance, cohort summary",
        "Table S4. Summary of the supplementary analyses (titration, covariate stratification, Loomba 20,000 permutations, EPoS batch test, EPoS site-level LMM, Qin technical structure, split-half, Discovery/Validation)",
        "Figure S3. p-value distributions: species-level permutation p and site-level LMM p",
        "Figure S4. Species-inclusion threshold sensitivity (EPoS and Qin)",
        "Table S5. Three-cohort random-effects meta-analysis of signed allele-frequency difference",
        "Table S6. Species-inclusion threshold sensitivity",
        "Table S7. Functional annotation of the three Qin candidate loci",
        "Figure S5. Analysis workflow and decision chain",
        "Figure S6. Planning curve, sensitivity layers and equivalence bounds",
        "Supplementary Note S1. How to read the null: exclusions, planning and exploratory boundaries",
        "Table S8. Reproducibility manifest (versions, seeds, parameters, checksums, commands)",
        "Table S9. Sensitivity layers across the three cohorts",
        "Table S10. Exploratory annotation of species 102057",
        "Table S11. Disease-severity association in Qin (exploratory)",
        "Table S12. Taxonomy of the 71 shared species and the four candidate species",
        "Table S13. Empirical-Bayes shrinkage of species-level signed delta",
        "Table S14. Matching-scheme sensitivity (1:2, 1:3, caliper 0.10/0.50 SD)",
        "Table S15. Minimum reporting items for strain-level case-control claims",
    ]
    for x in toc:
        story.append(RLParagraph(x, st("toc", 9.2, 13, leftIndent=10, firstLineIndent=-10)))
    story.append(Spacer(1, 20))
    story.append(RLParagraph(
        "Figure and table legends are given in the main text. Figures are reproduced from "
        "docs/figures/; tables from docs/submission/tables/.",
        st("note", 8.4, 11, textColor=colors.HexColor("#555555"))))

    # ---------------- Figure S1, S2 (portrait)
    story.append(PageBreak())
    story.append(RLParagraph("Supplementary Figures", ST["h2"]))
    story += fig_flowable(os.path.join(FIG_DIR, "figS1_qq.pdf"), legends["Figure S1"], PW, 330)
    story.append(PageBreak())
    story += fig_flowable(os.path.join(FIG_DIR, "figS2_v1_incident.pdf"), legends["Figure S2"], PW, 300)
    story.append(PageBreak())
    story += fig_flowable(os.path.join(FIG_DIR, "figS3_pdist.pdf"), legends["Figure S3"], PW, 330)
    story.append(PageBreak())
    story += fig_flowable(os.path.join(FIG_DIR, "figS4_threshold.pdf"), legends["Figure S4"], PW, 230)
    story.append(PageBreak())
    story += fig_flowable(os.path.join(FIG_DIR, "figS5_workflow.pdf"), legends["Figure S5"], PW, 545)
    story.append(PageBreak())
    story += fig_flowable(os.path.join(FIG_DIR, "figS6_v16.pdf"), legends["Figure S6"], PW, 340)

    # ---------------- Supplementary Note S1 (portrait)
    story.append(PageBreak())
    note_path = os.path.join(ROOT, "docs", "submission", "Supplementary_Note_S1.md")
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

    # Table S1
    h, rows = tsv(os.path.join(TAB_DIR, "Table_S1_per_species_three_cohorts.tsv"))
    story.append(RLParagraph("Table S1. Per-species callability and testability details (three cohorts).", ST["h3"]))
    story.append(RLParagraph(strip_md(legends["Table S1"].replace("**Table S1.** ", "")), ST["cap"]))
    story.append(make_grid(h, rows, LW, para=False, font_size=6.0))

    # Table S2
    story.append(PageBreak())
    h, rows = tsv(os.path.join(TAB_DIR, "Table_S2_site_level_summary.tsv"))
    story.append(RLParagraph("Table S2. Site-level association results.", ST["h3"]))
    story.append(RLParagraph(strip_md(legends["Table S2"].replace("**Table S2.** ", "")), ST["cap"]))
    story.append(make_grid(h, rows, LW, para=True, font_size=6.4))

    # Table S3 (three sheets)
    story.append(PageBreak())
    wb = openpyxl.load_workbook(os.path.join(TAB_DIR, "Table_S3_cross_cohort_replication.xlsx"), data_only=True)
    story.append(RLParagraph("Table S3. Cross-cohort replication.", ST["h3"]))
    story.append(RLParagraph(strip_md(legends["Table S3"].replace("**Table S3.** ", "")), ST["cap"]))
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
        story.append(RLParagraph(sheet_titles.get(name, name), st("sub", 8.8, 12, spaceBefore=8, spaceAfter=3)))
        story.append(make_grid(vals[0], vals[1:], LW, para=True, font_size=6.6))
        story.append(Spacer(1, 6))

    # Table S4
    story.append(PageBreak())
    h4, rows4 = tsv(os.path.join(TAB_DIR, "Table_S4_extra_analyses.tsv"))
    story.append(RLParagraph("Table S4. Summary of the supplementary analyses.", ST["h3"]))
    story.append(RLParagraph(strip_md(legends["Table S4"].replace("**Table S4.** ", "")), ST["cap"]))
    story.append(make_grid(h4, rows4, LW, para=True, font_size=6.4))

    def tsv_subset(path, cols):
        import csv
        with open(path, encoding="utf-8") as f:
            r = list(csv.DictReader(f, delimiter="\t"))
        return cols, [[row.get(c, "") for c in cols] for row in r]

    # Table S5
    story.append(PageBreak())
    h5, rows5 = tsv_subset(os.path.join(TAB_DIR, "Table_S5_meta_three_cohort.tsv"),
                           ["species", "k", "cohorts", "re", "ci_lo", "ci_hi", "p_re", "q_re", "I2", "same_sign"])
    story.append(RLParagraph("Table S5. Three-cohort random-effects meta-analysis of signed δ.", ST["h3"]))
    story.append(RLParagraph(strip_md(legends["Table S5"].replace("**Table S5.** ", "")), ST["cap"]))
    story.append(make_grid(h5, rows5, LW, para=False, font_size=6.6))

    # Table S6
    story.append(PageBreak())
    h6, rows6 = tsv(os.path.join(TAB_DIR, "Table_S6_threshold_sensitivity.tsv"))
    story.append(RLParagraph("Table S6. Species-inclusion threshold sensitivity.", ST["h3"]))
    story.append(RLParagraph(strip_md(legends["Table S6"].replace("**Table S6.** ", "")), ST["cap"]))
    story.append(make_grid(h6, rows6, LW, para=True, font_size=6.2))

    # Table S7
    story.append(PageBreak())
    h7, rows7 = tsv_subset(os.path.join(TAB_DIR, "Table_S7_candidate_annotation.tsv"),
                           ["species", "top_site", "top_beta", "top_p", "top_consequence",
                            "n_synonymous_in_top8", "n_intergenic_in_top8", "n_missense_in_top8",
                            "homolog_short", "top_homolog_identity_pct"])
    story.append(RLParagraph("Table S7. Functional annotation of the three Qin candidate loci.", ST["h3"]))
    story.append(RLParagraph(strip_md(legends["Table S7"].replace("**Table S7.** ", "")), ST["cap"]))
    story.append(make_grid(h7, rows7, LW, para=True, font_size=6.4))

    # Table S8
    story.append(PageBreak())
    h8, rows8 = tsv(os.path.join(TAB_DIR, "Table_S8_reproducibility.tsv"))
    story.append(RLParagraph("Table S8. Reproducibility manifest.", ST["h3"]))
    story.append(RLParagraph(strip_md(legends["Table S8"].replace("**Table S8.** ", "")), ST["cap"]))
    story.append(make_grid(h8, rows8, LW, para=True, font_size=5.9))

    # Table S9A
    story.append(PageBreak())
    h9, rows9 = tsv_subset(os.path.join(TAB_DIR, "Table_S9a_robustness_summary.tsv"),
                           ["cohort", "layer", "description", "n_species_evaluated", "n_nominal_p05",
                            "n_Bonferroni", "spearman_rho_vs_baseline", "spearman_rho_ci_low",
                            "spearman_rho_ci_high", "max_abs_dp", "median_abs_dp",
                            "n_baseline_nominal_retained"])
    story.append(RLParagraph("Table S9. Sensitivity layers across the three cohorts.", ST["h3"]))
    story.append(RLParagraph(strip_md(legends["Table S9"].replace("**Table S9.** ", "")), ST["cap"]))
    story.append(RLParagraph("A. Summary per cohort and layer.", st("sub", 8.8, 12, spaceBefore=4, spaceAfter=3)))
    story.append(make_grid(h9, rows9, LW, para=True, font_size=5.9))
    story.append(Spacer(1, 8))
    h9b, rows9b = tsv(os.path.join(TAB_DIR, "Table_S9b_robustness_candidates.tsv"))
    story.append(RLParagraph("B. Candidate species under each layer (p; number of sites in parentheses per layer header).",
                             st("sub", 8.8, 12, spaceBefore=6, spaceAfter=3)))
    story.append(make_grid(h9b, rows9b, LW, para=False, font_size=6.4))

    # Table S10
    story.append(PageBreak())
    h10, rows10 = tsv_subset(os.path.join(TAB_DIR, "Table_S10_102057_exploratory.tsv"),
                             ["site", "p_matched_pair", "beta_dosage_diff", "af", "n_pairs",
                              "consequence", "aa_change", "homolog_name", "KO", "pident", "pfam"])
    story.append(RLParagraph("Table S10. Exploratory annotation of species 102057.", ST["h3"]))
    story.append(RLParagraph(strip_md(legends["Table S10"].replace("**Table S10.** ", "")), ST["cap"]))
    h10_show = ["site", "p", "beta", "AF", "pairs", "consequence", "AA change",
                "gene", "KO", "identity (%)", "Pfam"]
    for r in rows10:
        r[0] = r[0].split("|", 1)[1] if "|" in r[0] else r[0]
    story.append(make_grid(h10_show, rows10, LW, para=True, font_size=6.0))

    # Table S11
    story.append(PageBreak())
    h11, rows11 = tsv_subset(os.path.join(TAB_DIR, "Table_S11_severity_gradient.tsv"),
                             ["species", "n_sites_tested", "n_site_p05", "expected_p05", "min_site_p",
                              "agg_rho_meld", "agg_p_meld", "agg_rho_cp", "agg_p_cp", "cp_bc_minus_a", "cp_p"])
    story.append(RLParagraph("Table S11. Disease-severity association in Qin (exploratory).", ST["h3"]))
    story.append(RLParagraph(strip_md(legends["Table S11"].replace("**Table S11.** ", "")), ST["cap"]))
    story.append(make_grid(h11, rows11, LW, para=False, font_size=6.2))

    # Table S12
    story.append(PageBreak())
    h12, rows12 = tsv(os.path.join(TAB_DIR, "Table_S12_taxonomy.tsv"))
    story.append(RLParagraph("Table S12. Taxonomy of the shared and candidate species.", ST["h3"]))
    story.append(RLParagraph(strip_md(legends["Table S12"].replace("**Table S12.** ", "")), ST["cap"]))
    story.append(make_grid(h12, rows12, LW, para=False, font_size=5.8))

    # Table S13
    story.append(PageBreak())
    h13, rows13 = tsv(os.path.join(TAB_DIR, "Table_S13_shrinkage_summary.tsv"))
    story.append(RLParagraph("Table S13. Empirical-Bayes shrinkage of species-level signed delta.", ST["h3"]))
    story.append(RLParagraph(strip_md(legends["Table S13"].replace("**Table S13.** ", "")), ST["cap"]))
    story.append(make_grid(h13, rows13, LW, para=True, font_size=7.4))

    # Table S14
    if os.path.exists(os.path.join(TAB_DIR, "Table_S14_matching_sensitivity.tsv")):
        story.append(PageBreak())
        h14, rows14 = tsv(os.path.join(TAB_DIR, "Table_S14_matching_sensitivity.tsv"))
        story.append(RLParagraph("Table S14. Matching-scheme sensitivity.", ST["h3"]))
        story.append(RLParagraph(strip_md(legends["Table S14"].replace("**Table S14.** ", "")), ST["cap"]))
        story.append(make_grid(h14, rows14, LW, para=True, font_size=5.9))

    # Table S15
    s15 = os.path.join(TAB_DIR, "Table_S15_minimum_reporting.tsv")
    if os.path.exists(s15):
        story.append(PageBreak())
        h15, rows15 = tsv(s15)
        story.append(RLParagraph("Table S15. Minimum reporting items for strain-level case–control claims.", ST["h3"]))
        story.append(RLParagraph(strip_md(legends["Table S15"].replace("**Table S15.** ", "")), ST["cap"]))
        story.append(make_grid(h15, rows15, LW, para=True, font_size=7.0))

    # ---------------- doc with two page templates
    def mk_land(c, doc):
        pass

    doc = BaseDocTemplate(out, pagesize=letter,
                          title="Supplementary Materials — Abundance not disease limits microbial strain variant detection in public liver disease metagenomes",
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
