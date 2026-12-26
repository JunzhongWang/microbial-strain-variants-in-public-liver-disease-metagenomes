#!/usr/bin/env python3
"""Build the submission PDF of the v1.4 manuscript directly from the working markdown.

- Strips internal working notes (status blockquote, checked-note tags, TODO section)
- Replaces the two Chinese working annotations with English equivalents
- Typesets with ReportLab (DejaVu Serif), Table 1, continuous line numbers in the
  left margin for every numbered narrative line, and "Page X of Y" footer.

Usage: build_submission_pdf.py SRC.md OUT.pdf
"""
import os
import re
import sys

import matplotlib
from fontTools.ttLib import TTFont as FTFont  # noqa: F401  (kept for parity / optional checks)
from reportlab.lib import colors
from reportlab.lib.enums import TA_LEFT
from reportlab.lib.pagesizes import letter
from reportlab.lib.styles import ParagraphStyle
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen import canvas as rl_canvas
from reportlab.platypus import (BaseDocTemplate, Flowable, Frame, Image as RLImage, KeepTogether,
                                PageTemplate, Spacer, Table, TableStyle)
from reportlab.platypus.paragraph import Paragraph

# ---------------------------------------------------------------- fonts
FDIR = os.path.join(os.path.dirname(matplotlib.__file__), "mpl-data", "fonts", "ttf")
pdfmetrics.registerFont(TTFont("DejaVuSerif", os.path.join(FDIR, "DejaVuSerif.ttf")))
pdfmetrics.registerFont(TTFont("DejaVuSerif-Bold", os.path.join(FDIR, "DejaVuSerif-Bold.ttf")))
pdfmetrics.registerFont(TTFont("DejaVuSerif-Italic", os.path.join(FDIR, "DejaVuSerif-Italic.ttf")))
pdfmetrics.registerFont(TTFont("DejaVuSerif-BoldItalic", os.path.join(FDIR, "DejaVuSerif-BoldItalic.ttf")))
pdfmetrics.registerFont(TTFont("DejaVuSansMono", os.path.join(FDIR, "DejaVuSansMono.ttf")))
pdfmetrics.registerFontFamily("DejaVuSerif", normal="DejaVuSerif", bold="DejaVuSerif-Bold",
                              italic="DejaVuSerif-Italic", boldItalic="DejaVuSerif-BoldItalic")

# ---------------------------------------------------------------- layout
PAGE_W, PAGE_H = letter  # 612 x 792
LEFT, RIGHT, TOP, BOTTOM = 78, 72, 72, 66
TEXT_W = PAGE_W - LEFT - RIGHT  # 462
NUM_X = LEFT - 22


# ---------------------------------------------------------------- flowables
class HR(Flowable):
    def __init__(self, width):
        Flowable.__init__(self)
        self.width = width
        self.height = 9

    def wrap(self, aw, ah):
        return self.width, self.height

    def draw(self):
        self.canv.setStrokeColor(colors.HexColor("#999999"))
        self.canv.setLineWidth(0.5)
        self.canv.line(0, 4, self.width, 4)


class LNumParagraph(Paragraph):
    """Paragraph that registers the page-space y of every typeset line for margin numbering."""

    def draw(self):
        Paragraph.draw(self)
        cv = self.canv
        reg = getattr(cv, "_ln_register", None)
        if reg is None:
            return
        lines = getattr(self.blPara, "lines", None)
        if not lines:
            return
        leading = self.style.leading
        asc = self.style.fontSize * 0.76
        top = self.height - asc
        for i in range(len(lines)):
            py = cv.absolutePosition(0, top - i * leading)[1]
            reg.append(py)


class NumberedCanvas(rl_canvas.Canvas):
    def __init__(self, *a, **k):
        rl_canvas.Canvas.__init__(self, *a, **k)
        self._saved = []
        self._page_ys = []
        self._ln_register = self._page_ys

    def showPage(self):
        ys = self._page_ys
        self._saved.append((dict(self.__dict__), self._pageNumber, list(ys)))
        self._startPage()
        self._page_ys = []
        self._ln_register = self._page_ys

    def save(self):
        total = len(self._saved)
        for state, pno, ys in self._saved:
            self.__dict__.update(state)
            self._draw_page_marks(pno, total, ys)
            rl_canvas.Canvas.showPage(self)
        rl_canvas.Canvas.save(self)

    def _draw_page_marks(self, pno, total, ys):
        self.saveState()
        # continuous line numbers in the left margin, top to bottom
        self.setFillColor(colors.HexColor("#333333"))
        self.setFont("DejaVuSerif", 8)
        seq = self._ln_seq
        last = None
        for y in (sorted(ys, reverse=True) if LINE_NUMBERS[0] else []):
            if last is not None and abs(y - last) < 1.5:
                continue
            last = y
            seq[0] += 1
            self.drawRightString(NUM_X, y - 1.5, str(seq[0]))
        # footer
        self.setFont("DejaVuSerif", 9)
        self.setFillColor(colors.black)
        self.drawCentredString(PAGE_W / 2.0, 38, "Page %d of %d" % (pno, total))
        self.restoreState()


# ---------------------------------------------------------------- markdown -> flowables
def inline(t):
    # v7 (2026-12-26): <sup>...</sup> / <sub>...</sub> source markup denotes true
    # typeset superscript/subscript. Stash them before XML escaping and restore as
    # ReportLab's <super>/<sub> tags at the very end (also when nested in bold/italic).
    tag_stash = []

    def _keep_tag(m):
        inner = m.group(2).replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
        tag_stash.append((m.group(1), inner))
        return "\x06%d\x06" % (len(tag_stash) - 1)

    t = re.sub(r"<(sup|sub)>(.*?)</\1>", _keep_tag, t)
    t = t.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
    t = t.replace("\\*", "\x02").replace("\\_", "\x03")   # escaped literals
    t = t.replace("T~H~1", "T<sub>H</sub>1")               # legacy literal subscript token
    # one nested bold+italic occurrence in the cover letter
    t = t.replace("**To the Editors, *mSystems***", "\x05")
    codes = []

    def stash(m):
        codes.append(m.group(1))
        return "\x00C%d\x00" % (len(codes) - 1)

    t = re.sub(r"`([^`]+)`", stash, t)
    bold, ital = [], []

    def sb(m):
        bold.append(m.group(1))
        return "\x00B%d\x00" % (len(bold) - 1)

    def si(m):
        ital.append(m.group(1))
        return "\x00I%d\x00" % (len(ital) - 1)

    t = re.sub(r"\*\*(.+?)\*\*", sb, t)
    t = re.sub(r"\*([^*]+)\*", si, t)
    for i, x in enumerate(ital):
        t = t.replace("\x00I%d\x00" % i, "<i>%s</i>" % x)
    for i, x in enumerate(bold):
        t = t.replace("\x00B%d\x00" % i, "<b>%s</b>" % x)
    for i, x in enumerate(codes):
        t = t.replace("\x00C%d\x00" % i, '<font name="DejaVuSansMono" size="8.6">%s</font>' % x)
    t = t.replace("\x02", "*").replace("\x03", "_")
    t = t.replace("\x05", "<b>To the Editors, <i>mSystems</i></b>")
    t = t.replace("\x04", "<br/>")

    def _restore_tag(m):
        kind, inner = tag_stash[int(m.group(1))]
        rl = "super" if kind == "sup" else "sub"
        return "<%s>%s</%s>" % (rl, inner, rl)

    t = re.sub(r"\x06(\d+)\x06", _restore_tag, t)
    return t


def clean_markdown(s):
    lines = [ln for ln in s.split("\n") if not ln.startswith("> ")]
    s = "\n".join(lines)
    s = s.replace("## 图表 Legends（图已生成：`docs/figures/`）", "## Supplementary figure and table legends")
    s = re.sub(r"`\[(?:全部数字已核|已核)[^\]]*\]`", "", s)
    s = s.replace("## References (citation-sequence order; PMID/DOI verified 2026-12-22)", "## References")
    k = s.find("## 投稿前 TODO 清单")
    if k > 0:
        s = s[:k].rstrip() + "\n"
    s = re.sub(r"\n{3,}", "\n\n", s)
    # the two Chinese working annotations -> English equivalents
    s = s.replace("(备选：", "(Alternate title: ")
    s = s.replace("[TODO: 与投稿包一致, 打 tag]", "[TODO: repository URL and tag, to match the submission package]")
    # title page: drop the internal draft heading and the "Title" label; keep each
    # physical line of the front matter (title, authors, affiliations, ORCID) as its own paragraph
    head, sep, tail = s.partition("## Abstract")
    hlines = [ln.strip() for ln in head.split("\n")]
    keep = [ln for ln in hlines
            if ln and ln != "---"
            and not ln.startswith("# M3-A Manuscript")
            and ln != "## Title"]
    s = "\n\n".join(keep) + "\n\n---\n\n## Abstract" + tail
    return s


def parse_blocks(md):
    lines = md.split("\n")
    blocks, i = [], 0
    while i < len(lines):
        s = lines[i].strip()
        if not s:
            i += 1
            continue
        if s == "---":
            blocks.append(("hr", None))
            i += 1
            continue
        if s.startswith("#"):
            m = re.match(r"^(#+)\s+(.*)$", s)
            blocks.append(("h%d" % len(m.group(1)), m.group(2)))
            i += 1
            continue
        m = re.match(r"^!\[(.+)\]\(([^()]+)\)\s*$", s)
        if m:
            blocks.append(("figure", (m.group(2), m.group(1))))
            i += 1
            continue
        if s.startswith("|"):
            rows = []
            while i < len(lines) and lines[i].strip().startswith("|"):
                rows.append(lines[i].strip())
                i += 1
            blocks.append(("table", rows))
            continue
        if s.startswith("- "):
            items = []
            while i < len(lines) and lines[i].strip().startswith("- "):
                txt = lines[i].strip()[2:].strip()
                i += 1
                while (i < len(lines) and lines[i].strip()
                       and not lines[i].strip().startswith(("#", "|", "- ", "---"))
                       and not re.match(r"^\d+\.\s", lines[i].strip())):
                    txt += " " + lines[i].strip()
                    i += 1
                items.append(txt)
            blocks.append(("bullets", items))
            continue
        if re.match(r"^\d+\.\s", s):
            items = []
            while i < len(lines) and re.match(r"^\d+\.\s", lines[i].strip()):
                txt = lines[i].strip()
                i += 1
                while (i < len(lines) and lines[i].strip()
                       and not re.match(r"^\d+\.\s", lines[i].strip())
                       and not lines[i].strip().startswith(("#", "|", "- ", "---"))):
                    txt += " " + lines[i].strip()
                    i += 1
                items.append(txt)
            blocks.append(("refs", items))
            continue
        raw0 = lines[i]
        buf = [s]
        i += 1
        while (i < len(lines) and lines[i].strip()
               and not lines[i].strip().startswith(("#", "|", "- ", "---"))
               and not re.match(r"^\d+\.\s", lines[i].strip())):
            if lines[i - 1].rstrip("\n").endswith("  "):
                buf.append("\x04")  # hard break marker
            buf.append(lines[i].strip())
            i += 1
        blocks.append(("p", " ".join(buf).replace(" \x04 ", "\x04").replace("\x04 ", "\x04")))
    return blocks


STY = {
    "body": ParagraphStyle("body", fontName="DejaVuSerif", fontSize=10, leading=12.9,
                           spaceAfter=5.5, alignment=TA_LEFT),
    "h1": ParagraphStyle("h1", fontName="DejaVuSerif-Bold", fontSize=11, leading=14,
                         spaceAfter=2, textColor=colors.HexColor("#444444")),
    "h2": ParagraphStyle("h2", fontName="DejaVuSerif-Bold", fontSize=13, leading=16,
                         spaceBefore=12, spaceAfter=6, keepWithNext=1),
    "h3": ParagraphStyle("h3", fontName="DejaVuSerif-BoldItalic", fontSize=10.6, leading=13.4,
                         spaceBefore=9, spaceAfter=3.5, keepWithNext=1),
    "bullet": ParagraphStyle("bullet", fontName="DejaVuSerif", fontSize=9.4, leading=11.9,
                             leftIndent=15, bulletIndent=3, spaceAfter=3.6, alignment=TA_LEFT),
    "ref": ParagraphStyle("ref", fontName="DejaVuSerif", fontSize=9.0, leading=11.2,
                          leftIndent=19, firstLineIndent=-19, spaceAfter=3.4, alignment=TA_LEFT),
    "label": ParagraphStyle("label", fontName="DejaVuSerif", fontSize=10, leading=12.9,
                            spaceBefore=4, spaceAfter=3, keepWithNext=1, alignment=TA_LEFT),
    "figcap": ParagraphStyle("figcap", fontName="DejaVuSerif", fontSize=9.2, leading=11.4,
                             spaceBefore=3, spaceAfter=11, alignment=TA_LEFT),
    "tnote": ParagraphStyle("tnote", fontName="DejaVuSerif", fontSize=8.5, leading=10.6,
                            spaceBefore=2, spaceAfter=10, alignment=TA_LEFT),
    "cell": ParagraphStyle("cell", fontName="DejaVuSerif", fontSize=8.1, leading=9.5),
    "cellh": ParagraphStyle("cellh", fontName="DejaVuSerif-Bold", fontSize=8.1, leading=9.5),
}


def build_table(rows):
    parsed = []
    for r in rows:
        if re.match(r"^\|[\s:|\-]+\|$", r):
            continue
        cells = [c.strip() for c in r.strip("|").split("|")]
        parsed.append(cells)
    ncol = len(parsed[0])
    col_w = [176] + [(TEXT_W - 176) / float(ncol - 1)] * (ncol - 1)
    data = []
    for ri, cells in enumerate(parsed):
        cells = cells + [""] * (ncol - len(cells))
        st = STY["cellh"] if ri == 0 else STY["cell"]
        data.append([Paragraph(inline(c), st) for c in cells])
    t = Table(data, colWidths=col_w, repeatRows=1)
    t.setStyle(TableStyle([
        ("VALIGN", (0, 0), (-1, -1), "TOP"),
        ("LEFTPADDING", (0, 0), (-1, -1), 3),
        ("RIGHTPADDING", (0, 0), (-1, -1), 3),
        ("TOPPADDING", (0, 0), (-1, -1), 2.6),
        ("BOTTOMPADDING", (0, 0), (-1, -1), 2.6),
        ("LINEABOVE", (0, 0), (-1, 0), 0.8, colors.black),
        ("LINEBELOW", (0, 0), (-1, 0), 0.5, colors.black),
        ("LINEBELOW", (0, -1), (-1, -1), 0.8, colors.black),
        ("INNERGRID", (0, 0), (-1, -1), 0.25, colors.HexColor("#b5b5b5")),
    ]))
    return t


def flowables_from_blocks(blocks):
    out = []
    i, n = 0, len(blocks)
    while i < n:
        kind, val = blocks[i]
        if kind == "p" and re.match(r"^\*\*Table \d+\.", val):
            nxt = blocks[i + 1] if i + 1 < n else None
            if nxt is not None and nxt[0] == "table":
                tab = build_table(nxt[1])
                cap = LNumParagraph(inline(val), STY["label"])
                nrow = sum(1 for r in nxt[1] if not re.match(r"^\|[\s:|\-]+\|$", r))
                if nrow <= 15:
                    out.append(KeepTogether([cap, Spacer(1, 3), tab]))
                else:
                    out.append(cap)
                    out.append(tab)
                out.append(Spacer(1, 8))
                i += 2
                continue
        if kind in ("h2", "h3"):
            # keep a table together with its heading
            nxt = blocks[i + 1] if i + 1 < n else None
            if nxt is not None and nxt[0] == "table":
                out.append(KeepTogether([
                    LNumParagraph(inline(val), STY[kind]),
                    Spacer(1, 3),
                    build_table(nxt[1]),
                ]))
                out.append(Spacer(1, 6))
                i += 2
                continue
            out.append(LNumParagraph(inline(val), STY[kind]))
            i += 1
            continue
        if kind == "hr":
            out.append(HR(TEXT_W))
            out.append(Spacer(1, 2))
        elif kind in ("h1",):
            out.append(LNumParagraph(inline(val), STY[kind]))
        elif kind == "p":
            if val.startswith("Note: "):
                style = STY["tnote"]
            elif re.match(r"^\*\*Table \d+\.", val):
                style = STY["label"]
            elif re.match(r"^\*\*[^*]+\*\*$", val):
                style = STY["label"]
            else:
                style = STY["body"]
            out.append(LNumParagraph(inline(val), style))
        elif kind == "figure":
            path, cap = val
            img = RLImage(path)
            w = TEXT_W
            h = img.imageHeight * w / float(img.imageWidth)
            if h > 400:
                h = 400.0
                w = img.imageWidth * h / float(img.imageHeight)
            img = RLImage(path, width=w, height=h)
            img.hAlign = "CENTER"
            cap_para = LNumParagraph(inline(cap), STY["figcap"])
            out.append(Spacer(1, 6))
            out.append(KeepTogether([img, Spacer(1, 2), cap_para]))
            out.append(Spacer(1, 6))
        elif kind == "bullets":
            for it in val:
                out.append(LNumParagraph(inline(it), STY["bullet"], bulletText="\u2022"))
            out.append(Spacer(1, 3))
        elif kind == "refs":
            for it in val:
                out.append(LNumParagraph(inline(it), STY["ref"]))
            out.append(Spacer(1, 4))
        elif kind == "table":
            out.append(Spacer(1, 4))
            out.append(build_table(val))
            out.append(Spacer(1, 6))
        i += 1
    return out


LINE_NUMBERS = [True]


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    flags = [a for a in sys.argv[1:] if a.startswith("--")]
    src, dst = args[0], args[1]
    plain = "--plain" in flags
    if "--no-lines" in flags:
        LINE_NUMBERS[0] = False
    clean_out = None
    for f in flags:
        if f.startswith("--clean-out="):
            clean_out = f.split("=", 1)[1]
    raw = open(src, encoding="utf-8").read()
    if plain:
        md = re.sub(r"\n---\n+\*Draft notes[\s\S]*$", "\n", raw.rstrip() + "\n")
    else:
        md = clean_markdown(raw)
    if clean_out:
        open(clean_out, "w", encoding="utf-8").write(md)
    blocks = parse_blocks(md)
    story = flowables_from_blocks(blocks)

    doc = BaseDocTemplate(dst, pagesize=letter, leftMargin=LEFT, rightMargin=RIGHT,
                          topMargin=TOP, bottomMargin=BOTTOM,
                          title=("Cover Letter" if plain else
                                 "A detectability boundary for 3×-called microbial strain variants in public liver disease metagenomes"),
                          author="Jing Zhang, Xiaoya Huang, Man Liang, Xiangyu Chen, Zhaozhao Zhao, "
                                 "Chuan Cheng, Tiantian Pan, Junzhong Wang")
    frame = Frame(LEFT, BOTTOM, TEXT_W, PAGE_H - TOP - BOTTOM, id="main",
                  leftPadding=0, rightPadding=0, topPadding=0, bottomPadding=0)
    doc.addPageTemplates([PageTemplate(id="main", frames=[frame])])

    # sequential counter shared across pages (stored on the canvas class instance)
    canvas_holder = {}

    def _mk_canvas(*a, **k):
        c = NumberedCanvas(*a, **k)
        c._ln_seq = canvas_holder.setdefault("seq", [0])
        return c

    # BaseDocTemplate.build takes canvasmaker as an argument (a default would override an instance attr)
    doc.build(story, canvasmaker=_mk_canvas)
    print("written", dst)


if __name__ == "__main__":
    main()
