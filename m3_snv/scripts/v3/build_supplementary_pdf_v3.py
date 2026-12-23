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

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import build_submission_pdf as B  # fonts already registered there

FIG_DIR = os.path.join(ROOT, "docs", "figures")
TAB_DIR = os.path.join(ROOT, "docs", "submission", "tables")
MS = os.path.join(ROOT, "docs", "M3A_manuscript_v3_mSystems_20261223.md")
MS_FALLBACK = os.path.join(ROOT, "docs", "M3A_manuscript_v3_mSystems_20261223.md")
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
        "<b>A detectability boundary for microbial strain variants "
        "in public liver disease metagenomes</b>", ST["body"]))
    story.append(Spacer(1, 6))
    story.append(RLParagraph(
        "Jing Zhang, Xiaoya Huang, Man Liang, Xiangyu Chen, Zhaozhao Zhao, Chuan Cheng, "
        "Tiantian Pan, Junzhong Wang", ST["body"]))
    story.append(Spacer(1, 26))
    toc = [
        "Figure S1. Site-level QQ plots (Qin v3, Loomba, EPoS)",
        "Figure S2. p-value distributions: species-level permutation p and site-level LMM p",
        "Figure S3. Species-inclusion threshold sensitivity (EPoS and Qin)",
        "Figure S4. Planning curve, sensitivity layers and equivalence bounds",
        "Figure S5. The v1 selection-bias incident",
        "Figure S6. Analysis workflow and decision chain",
        "Supplementary Note S1. How to read the null: exclusions, planning and exploratory boundaries",
        "Table S1. Site-level association results: Qin v3, EPoS, Loomba, and the superseded Qin v1 run",
        "Table S2. Per-species callability and testability details for the three cohorts",
        "Table S3. Cross-cohort replication: Qin top-8 candidates, pairwise concordance, cohort summary",
        "Table S4. Summary of the supplementary analyses (titration, covariate stratification, Loomba 20,000 permutations, EPoS batch test, EPoS site-level LMM, Qin technical structure, split-half, Discovery/Validation)",
        "Table S5. Abundance-level positive control in Qin (237 unique subjects)",
        "Table S6. Qin run-level versus unique-subject sensitivity (27-block legacy probe)",
        "Table S7. Three-cohort random-effects meta-analysis of signed allele-frequency difference",
        "Table S8. Functional annotation of the 102057 candidate locus",
        "Table S9. Annotation of species 102057 (Bonferroni- and BH-significant candidate)",
        "Table S10. Species-inclusion threshold sensitivity",
        "Table S11. Sensitivity layers across the three cohorts",
        "Table S12. Matching-scheme sensitivity (1:2, 1:3, caliper 0.10/0.50 SD)",
        "Table S13. Empirical-Bayes shrinkage of species-level signed delta",
        "Table S14. Disease-severity association in Qin (exploratory)",
        "Table S15. Taxonomy of the 73 shared species and the eight Qin nominal species",
        "Table S16. Minimum reporting items for strain-level case-control claims",
        "Table S17. Reproducibility manifest (versions, seeds, parameters, checksums, commands)",
    ]
    for x in toc:
        story.append(RLParagraph(x, st("toc", 9.2, 13, leftIndent=10, firstLineIndent=-10)))
    story.append(Spacer(1, 20))
    story.append(RLParagraph(
        "Figure and table legends are given in the main text. Figures are reproduced from "
        "docs/figures/; tables from docs/submission/tables/.",
        st("note", 8.4, 11, textColor=colors.HexColor("#555555"))))

    # ---------------- Supplementary figures (ordered by first citation in main text;
    # file names keep their historical internal IDs, displayed labels are the new S numbers)
    story.append(PageBreak())
    story.append(RLParagraph("Supplementary Figures", ST["h2"]))
    for fn, lab, mh in [
        ("figS1_qq.pdf", "Figure S1", 330),            # original S1: QQ plots
        ("figS3_pdist.pdf", "Figure S2", 330),         # original S3: p-value distributions
        ("figS4_threshold.pdf", "Figure S3", 230),     # original S4: threshold sensitivity
        ("figS6_v16.pdf", "Figure S4", 340),           # original S6: planning / layers / equivalence
        ("figS2_v1_incident.pdf", "Figure S5", 300),   # original S2: v1 selection-bias incident
        ("figS5_workflow.pdf", "Figure S6", 545),      # original S5: analysis workflow
    ]:
        story += fig_flowable(os.path.join(FIG_DIR, fn), legends[lab], PW, mh)
        story.append(PageBreak())

    # ---------------- Supplementary Note S1 (portrait)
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

    def tsv_subset(path, cols):
        import csv
        with open(path, encoding="utf-8") as f:
            r = list(csv.DictReader(f, delimiter="\t"))
        return cols, [[row.get(c, "") for c in cols] for row in r]

    def tab_head(new_lab, title, first=False):
        if not first:
            story.append(PageBreak())
        story.append(RLParagraph(f"Table {new_lab}. {title}", ST["h3"]))
        story.append(RLParagraph(strip_md(legends[f"Table {new_lab}"].replace(f"**Table {new_lab}.** ", "")), ST["cap"]))

    # ---- tables ordered by first citation in the main text (2026-12-23 renumbering)
    # new Table S1 (was S2): site-level association results
    tab_head("S1", "Site-level association results.", first=True)
    h, rows = tsv(os.path.join(TAB_DIR, "Table_S2_site_level_summary.tsv"))
    story.append(make_grid(h, rows, LW, para=True, font_size=6.4))

    # new Table S2 (was S1): per-species callability and testability
    tab_head("S2", "Per-species callability and testability details (three cohorts).")
    h, rows = tsv(os.path.join(TAB_DIR, "Table_S1_per_species_three_cohorts.tsv"))
    story.append(make_grid(h, rows, LW, para=False, font_size=6.0))

    # new Table S3 (was S3): cross-cohort replication (three sheets)
    tab_head("S3", "Cross-cohort replication.")
    wb = openpyxl.load_workbook(os.path.join(TAB_DIR, "Table_S3_cross_cohort_replication.xlsx"), data_only=True)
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

    # new Table S4 (was S4): summary of supplementary analyses
    tab_head("S4", "Summary of the supplementary analyses.")
    h4, rows4 = tsv(os.path.join(TAB_DIR, "Table_S4_extra_analyses.tsv"))
    story.append(make_grid(h4, rows4, LW, para=True, font_size=6.4))

    # new Table S5 (was S17): abundance-level positive control
    s17 = os.path.join(TAB_DIR, "Table_S17_abundance_positive_control_qin.tsv")
    if os.path.exists(s17):
        tab_head("S5", "Abundance-level positive control in Qin (237 unique subjects).")
        h17, rows17 = tsv(s17)
        story.append(make_grid(h17, rows17, LW, para=False, font_size=5.8))

    # new Table S6 (was S16): Qin run-level versus unique-subject sensitivity
    s16 = os.path.join(TAB_DIR, "Table_S16_qin_unique_sample_sensitivity.tsv")
    if os.path.exists(s16):
        tab_head("S6", "Qin run-level versus unique-subject sensitivity (27-block legacy probe).")
        h16, rows16 = tsv(s16)
        story.append(make_grid(h16, rows16, LW, para=False, font_size=6.2))

    # new Table S7 (was S5): three-cohort meta-analysis
    tab_head("S7", "Three-cohort random-effects meta-analysis of signed \u03b4.")
    h7m, rows7m = tsv_subset(os.path.join(TAB_DIR, "Table_S5_meta_three_cohort.tsv"),
                             ["species", "k", "cohorts", "re", "ci_lo", "ci_hi", "p_re", "q_re", "I2", "same_sign"])
    story.append(make_grid(h7m, rows7m, LW, para=False, font_size=6.6))

    # new Table S8 (was S7): functional annotation of 102057
    tab_head("S8", "Functional annotation of the 102057 candidate locus.")
    h8, rows8 = tsv_subset(os.path.join(TAB_DIR, "Table_S7_candidate_annotation.tsv"),
                           ["species", "top_site", "top_beta", "top_p", "top_consequence",
                            "n_synonymous_in_top10", "n_intergenic_in_top10", "n_missense_in_top10",
                            "homolog_short", "top_homolog_identity_pct"])
    story.append(make_grid(h8, rows8, LW, para=True, font_size=6.4))

    # new Table S9 (was S10): annotation of species 102057
    tab_head("S9", "Annotation of species 102057 (Bonferroni- and BH-significant candidate).")
    h9c, rows9c = tsv_subset(os.path.join(TAB_DIR, "Table_S10_102057_candidate.tsv"),
                             ["site", "p_lmm_v3", "beta_lmm_v3", "af", "n_pairs",
                              "consequence", "aa_change", "homolog_name", "KO", "pident", "pfam"])
    h9c_show = ["site", "p", "beta", "AF", "pairs", "consequence", "AA change",
                "gene", "KO", "identity (%)", "Pfam"]
    for r in rows9c:
        r[0] = r[0].split("|", 1)[1] if "|" in r[0] else r[0]
    story.append(make_grid(h9c_show, rows9c, LW, para=True, font_size=6.0))

    # new Table S10 (was S6): species-inclusion threshold sensitivity
    tab_head("S10", "Species-inclusion threshold sensitivity.")
    h10, rows10 = tsv(os.path.join(TAB_DIR, "Table_S6_threshold_sensitivity.tsv"))
    story.append(make_grid(h10, rows10, LW, para=True, font_size=6.2))

    # new Table S11 (was S9): sensitivity layers, parts A and B
    tab_head("S11", "Sensitivity layers across the three cohorts.")
    h11, rows11 = tsv_subset(os.path.join(TAB_DIR, "Table_S9a_robustness_summary.tsv"),
                             ["cohort", "layer", "description", "n_species_evaluated", "n_nominal_p05",
                              "n_Bonferroni", "spearman_rho_vs_baseline", "spearman_rho_ci_low",
                              "spearman_rho_ci_high", "max_abs_dp", "median_abs_dp",
                              "n_baseline_nominal_retained"])
    story.append(RLParagraph("A. Summary per cohort and layer.", st("sub", 8.8, 12, spaceBefore=4, spaceAfter=3)))
    story.append(make_grid(h11, rows11, LW, para=True, font_size=5.9))
    story.append(Spacer(1, 8))
    h11b, rows11b = tsv(os.path.join(TAB_DIR, "Table_S9b_robustness_candidates.tsv"))
    story.append(RLParagraph("B. Candidate species under each layer (p; number of sites in parentheses per layer header).",
                             st("sub", 8.8, 12, spaceBefore=6, spaceAfter=3)))
    story.append(make_grid(h11b, rows11b, LW, para=False, font_size=6.4))

    # new Table S12 (was S14): matching-scheme sensitivity
    s14 = os.path.join(TAB_DIR, "Table_S14_matching_sensitivity.tsv")
    if os.path.exists(s14):
        tab_head("S12", "Matching-scheme sensitivity.")
        h12, rows12 = tsv(s14)
        story.append(make_grid(h12, rows12, LW, para=True, font_size=5.9))

    # new Table S13 (was S13): empirical-Bayes shrinkage
    tab_head("S13", "Empirical-Bayes shrinkage of species-level signed delta.")
    h13, rows13 = tsv(os.path.join(TAB_DIR, "Table_S13_shrinkage_summary.tsv"))
    story.append(make_grid(h13, rows13, LW, para=True, font_size=7.4))

    # new Table S14 (was S11): disease-severity association in Qin
    tab_head("S14", "Disease-severity association in Qin (exploratory).")
    h14, rows14 = tsv_subset(os.path.join(TAB_DIR, "Table_S11_severity_gradient.tsv"),
                             ["species", "n_sites_tested", "n_site_p05", "expected_p05", "min_site_p",
                              "agg_rho_meld", "agg_p_meld", "agg_rho_cp", "agg_p_cp", "cp_bc_minus_a", "cp_p"])
    story.append(make_grid(h14, rows14, LW, para=False, font_size=6.2))

    # new Table S15 (was S12): taxonomy
    tab_head("S15", "Taxonomy of the shared and candidate species.")
    h15, rows15 = tsv(os.path.join(TAB_DIR, "Table_S12_taxonomy.tsv"))
    story.append(make_grid(h15, rows15, LW, para=False, font_size=5.8))

    # new Table S16 (was S15): minimum reporting items
    s15 = os.path.join(TAB_DIR, "Table_S15_minimum_reporting.tsv")
    if os.path.exists(s15):
        tab_head("S16", "Minimum reporting items for strain-level case\u2013control claims.")
        h16r, rows16r = tsv(s15)
        story.append(make_grid(h16r, rows16r, LW, para=True, font_size=7.0))

    # new Table S17 (was S8): reproducibility manifest
    tab_head("S17", "Reproducibility manifest.")
    h17m, rows17m = tsv(os.path.join(TAB_DIR, "Table_S8_reproducibility.tsv"))
    story.append(make_grid(h17m, rows17m, LW, para=True, font_size=5.9))

    # ---------------- doc with two page templates
    def mk_land(c, doc):
        pass

    doc = BaseDocTemplate(out, pagesize=letter,
                          title="Supplementary Materials — A detectability boundary for microbial strain variants in public liver disease metagenomes",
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
