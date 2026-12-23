#!/usr/bin/env python3
"""md_to_docx_simple.py — minimal Markdown -> .docx for the submission package notes
(headings, paragraphs, bullets, numbered lists, pipe tables; **bold** inline).
Usage: md_to_docx_simple.py IN.md OUT.docx
"""
import re, sys
from docx import Document
from docx.shared import Pt
from docx.enum.text import WD_ALIGN_PARAGRAPH


def add_runs(par, text):
    text = text.replace("`", "")
    for tok in re.split(r"(\*\*[^*]+\*\*)", text):
        if not tok:
            continue
        if tok.startswith("**") and tok.endswith("**") and len(tok) > 4:
            r = par.add_run(tok[2:-2]); r.bold = True
        else:
            par.add_run(tok)


def main():
    src, dst = sys.argv[1], sys.argv[2]
    lines = open(src, encoding="utf-8").read().split("\n")
    doc = Document()
    st = doc.styles["Normal"]
    st.font.name = "Times New Roman"
    st.font.size = Pt(10.5)
    i = 0
    while i < len(lines):
        t = lines[i].rstrip()
        if not t.strip():
            i += 1; continue
        if t.startswith("|"):
            rows = []
            while i < len(lines) and lines[i].strip().startswith("|"):
                r = lines[i].strip().strip("|")
                cells = [c.strip() for c in r.split("|")]
                if not all(re.fullmatch(r":?-{2,}:?", c or "-") for c in cells):
                    rows.append(cells)
                i += 1
            if rows:
                ncol = max(len(r) for r in rows)
                tb = doc.add_table(rows=0, cols=ncol)
                tb.style = "Table Grid"
                for k, r in enumerate(rows):
                    cs = tb.add_row().cells
                    for j in range(ncol):
                        txt = r[j] if j < len(r) else ""
                        p = cs[j].paragraphs[0]
                        add_runs(p, txt)
                        for run in p.runs:
                            run.font.size = Pt(8.5)
                            if k == 0:
                                run.bold = True
            continue
        if t.startswith("### "):
            doc.add_heading(t[4:], level=3)
        elif t.startswith("## "):
            doc.add_heading(t[3:], level=2)
        elif t.startswith("# "):
            doc.add_heading(t[2:], level=1)
        elif t.strip() == "---":
            pass
        elif re.match(r"^\s*[-*]\s+", t):
            p = doc.add_paragraph(style="List Bullet")
            add_runs(p, re.sub(r"^\s*[-*]\s+", "", t))
        elif re.match(r"^\s*\d+\.\s+", t):
            p = doc.add_paragraph(style="List Number")
            add_runs(p, re.sub(r"^\s*\d+\.\s+", "", t))
        else:
            p = doc.add_paragraph()
            add_runs(p, t.strip())
        i += 1
    doc.save(dst)
    print("written", dst)


if __name__ == "__main__":
    main()
