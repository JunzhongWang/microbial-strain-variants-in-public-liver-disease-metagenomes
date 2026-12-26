#!/usr/bin/env python3
"""build_cover_letter_pdf.py — typeset docs/submission/01_Cover_Letter.md to PDF.
Usage: build_cover_letter_pdf.py SRC.md OUT.pdf
"""
import os, re, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import build_submission_pdf as B
from reportlab.lib import colors
from reportlab.lib.enums import TA_LEFT
from reportlab.lib.pagesizes import letter
from reportlab.lib.styles import ParagraphStyle
from reportlab.platypus import (BaseDocTemplate, Frame, PageTemplate, Paragraph, Spacer)
from reportlab.pdfgen import canvas as rl_canvas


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
            self.setFont("DejaVuSerif", 8.2)
            self.drawCentredString(self._pagesize[0] / 2.0, 30, "Page %d of %d" % (self._pageNumber, n))
            self.restoreState()
            rl_canvas.Canvas.showPage(self)
        rl_canvas.Canvas.save(self)


def st(name, size, leading, **kw):
    kw.setdefault("fontName", "DejaVuSerif")
    kw.setdefault("alignment", TA_LEFT)
    return ParagraphStyle(name, fontSize=size, leading=leading, **kw)


ST = {
    "h1": st("h1", 13, 17, fontName="DejaVuSerif-Bold", spaceAfter=8),
    "body": st("body", 10.2, 13.6, spaceAfter=7),
    "bullet": st("bullet", 10.2, 13.2, leftIndent=16, firstLineIndent=-10, spaceAfter=5),
    "small": st("small", 9.0, 12, spaceAfter=4),
    "hr": st("hr", 8, 10, textColor=colors.HexColor("#888888"), spaceBefore=6, spaceAfter=6),
}


def main():
    src, dst = sys.argv[1], sys.argv[2]
    txt = open(src, encoding="utf-8").read()
    txt = re.split(r"\n---\n+\*Draft notes", txt)[0]
    story = []
    for ln in txt.split("\n"):
        t = ln.rstrip()
        if not t.strip():
            continue
        if t.strip() == "---":
            story.append(Paragraph("____________________________________", ST["hr"]))
        elif t.startswith("# "):
            story.append(Paragraph(B.inline(t[2:]), ST["h1"]))
        elif re.match(r"^\d+\.\s", t):
            story.append(Paragraph(B.inline(t), ST["bullet"]))
        elif t.startswith("*") and t.endswith("*") and t.count("*") == 2 and len(t) < 80:
            story.append(Paragraph(B.inline(t), ST["small"]))
        else:
            bold = t.startswith("**")
            story.append(Paragraph(B.inline(t), ST["body"]))
    doc = BaseDocTemplate(dst, pagesize=letter, leftMargin=78, rightMargin=72,
                          topMargin=70, bottomMargin=66,
                          title="Cover Letter — A detectability boundary for 3×-called microbial strain variants in public liver disease metagenomes",
                          author="Junzhong Wang")
    fr = Frame(78, 66, letter[0] - 150, letter[1] - 136, id="f", leftPadding=0, rightPadding=0,
               topPadding=0, bottomPadding=0)
    doc.addPageTemplates([PageTemplate(id="p", frames=[fr])])
    doc.build(story, canvasmaker=FooterCanvas)
    print("written", dst)


if __name__ == "__main__":
    main()
