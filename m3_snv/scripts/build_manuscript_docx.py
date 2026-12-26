#!/usr/bin/env python3
"""build_manuscript_docx.py — clean v1.5 Word manuscript from the working markdown
(same cleaning / block parsing as the submission PDF builder).
Usage: build_manuscript_docx.py SRC.md OUT.docx
"""
import os, re, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import build_submission_pdf as B
from docx import Document
from docx.shared import Pt, Cm
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.oxml.ns import qn
from docx.oxml import OxmlElement


def add_runs(par, text, size=None, bold_all=False):
    """Minimal inline markdown: **bold**, *italic*, `code`, \\* \\_ escapes.

    v7 (2026-12-26): <sup>...</sup> / <sub>...</sub> source markup is emitted as
    true Word superscript/subscript runs (w:vertAlign), also when nested inside
    bold/italic spans. Legacy literal token T~H~1 is accepted for compatibility.
    """
    text = text.replace("T~H~1", "T<sub>H</sub>1")
    tags = []

    def _keep_tag(m):
        tags.append((m.group(1), m.group(2)))
        return "\x06%d\x06" % (len(tags) - 1)

    text = re.sub(r"<(sup|sub)>(.*?)</\1>", _keep_tag, text)
    text = text.replace("\\*", "\x01").replace("\\_", "\x02")
    tokens = re.split(r"(\*\*[^*]+\*\*|\*[^*]+\*|`[^`]+`)", text)
    for tok in tokens:
        if not tok:
            continue
        bold = ital = mono = False
        if tok.startswith("**") and tok.endswith("**") and len(tok) > 4:
            tok = tok[2:-2]; bold = True
        elif tok.startswith("*") and tok.endswith("*") and len(tok) > 2:
            tok = tok[1:-1]; ital = True
        elif tok.startswith("`") and tok.endswith("`") and len(tok) > 2:
            tok = tok[1:-1]; mono = True
        for part in re.split(r"(\x06\d+\x06)", tok):
            if not part:
                continue
            m = re.fullmatch(r"\x06(\d+)\x06", part)
            if m:
                kind, inner = tags[int(m.group(1))]
                r = par.add_run(inner)
                r.bold = bold or bold_all
                r.italic = ital
                if mono:
                    r.font.name = 'Courier New'
                if size:
                    r.font.size = Pt(size)
                if kind == "sup":
                    r.font.superscript = True
                else:
                    r.font.subscript = True
            else:
                part = part.replace("\x01", "*").replace("\x02", "_")
                r = par.add_run(part)
                r.bold = bold or bold_all
                r.italic = ital
                if mono:
                    r.font.name = 'Courier New'
                if size:
                    r.font.size = Pt(size)
    return par


def shade(cell, color="D9E2F3"):
    tcPr = cell._tc.get_or_add_tcPr()
    shd = OxmlElement('w:shd'); shd.set(qn('w:fill'), color)
    tcPr.append(shd)


def main():
    src, dst = sys.argv[1], sys.argv[2]
    md = B.clean_markdown(open(src, encoding='utf-8').read())
    blocks = B.parse_blocks(md)
    doc = Document()
    st = doc.styles['Normal']
    st.font.name = 'Times New Roman'; st.font.size = Pt(11)
    st.element.rPr.rFonts.set(qn('w:eastAsia'), 'Times New Roman')
    for sec in doc.sections:
        sec.top_margin = sec.bottom_margin = Cm(2.2)
        sec.left_margin = sec.right_margin = Cm(2.2)

    for kind, val in blocks:
        if kind == 'hr':
            continue
        if kind in ('h1', 'h2', 'h3'):
            lvl = int(kind[1])
            h = doc.add_heading(level=min(lvl, 3))
            add_runs(h, val)
            continue
        if kind == 'p':
            txt = val.replace('\x04', ' ')
            par = doc.add_paragraph()
            add_runs(par, txt)
            continue
        if kind == 'bullets':
            for it in val:
                par = doc.add_paragraph(style='List Bullet')
                add_runs(par, it, size=10.5)
            continue
        if kind == 'refs':
            for it in val:
                par = doc.add_paragraph()
                par.paragraph_format.left_indent = Cm(0.7)
                par.paragraph_format.first_line_indent = Cm(-0.7)
                add_runs(par, it, size=9.5)
            continue
        if kind == 'figure':
            path, cap = val
            if not os.path.exists(path):
                path = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), path)
            pic_par = doc.add_paragraph()
            pic_par.alignment = WD_ALIGN_PARAGRAPH.CENTER
            pic_par.add_run().add_picture(path, width=Cm(15.5))
            cap_par = doc.add_paragraph()
            add_runs(cap_par, cap, size=9)
            continue
        if kind == 'table':
            rows = [[c.strip() for c in r.strip('|').split('|')] for r in val]
            rows = [r for r in rows if not all(re.fullmatch(r':?-{2,}:?', c) for c in r)]
            if not rows:
                continue
            t = doc.add_table(rows=len(rows), cols=len(rows[0]))
            t.style = 'Table Grid'
            t.alignment = WD_TABLE_ALIGNMENT.CENTER
            for i, r in enumerate(rows):
                for j, c in enumerate(r):
                    cell = t.cell(i, j)
                    cell.text = ''
                    par = cell.paragraphs[0]
                    add_runs(par, c, size=8)
                    if i == 0:
                        for run in par.runs:
                            run.bold = True
                        shade(cell)
            doc.add_paragraph()
    doc.save(dst)
    print('written', dst)


if __name__ == '__main__':
    main()
