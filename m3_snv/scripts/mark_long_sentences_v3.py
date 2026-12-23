#!/usr/bin/env python3
"""mark_long_sentences_v3.py — review copy of the v3.0 manuscript with every
sentence longer than 40 words shaded grey (#D9D9D9), plus a TSV inventory.

The submission PDF is NOT touched. Layout (page size, line numbers, footer,
tables, figures) is identical to build_submission_pdf.py; only inline background
shading is added.

Usage: mark_long_sentences_v3.py SRC.md OUT.pdf OUT.tsv [--threshold=40]
"""
import csv
import html
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import build_submission_pdf as B
from reportlab.lib.pagesizes import letter
from reportlab.platypus import BaseDocTemplate, Frame, PageTemplate

GREY = "#D9D9D9"
THRESHOLD = 40
ABBR = ["e.g.", "i.e.", "et al.", "vs.", "Fig.", "Figs.", "approx.", "ca.", "Eq.",
        "cf.", "Ref.", "Dr.", "St.", "spp.", "subsp.", "etc.", "Inc.", "Ltd.",
        "Sec.", "Suppl."]

ORIG_INLINE = B.inline
HL = {}


def dispatch_inline(t):
    if t in HL:
        return HL[t]
    return ORIG_INLINE(t)


B.inline = dispatch_inline


def split_sentences(text):
    """Return list of (start, end) spans over `text`, punctuation kept."""
    masked = text
    for a in ABBR:
        masked = re.sub(r"(?<![A-Za-z])" + re.escape(a), a[:-1] + "\u2024", masked)
    spans, start = [], 0
    for m in re.finditer(r'([.!?]+)(["\')\]]*)(?=\s|$)', masked):
        spans.append((start, m.end()))
        start = m.end()
    if start < len(text) and text[start:].strip():
        spans.append((start, len(text)))
    out = []
    for a, b in spans:
        seg = text[a:b]
        l = len(seg) - len(seg.lstrip())
        r = len(seg.rstrip())
        if r > l:
            out.append((a + l, a + r))
    return out


def xml_tokens(xml):
    toks = []
    for p in re.split(r"(<[^>]+>)", xml):
        if not p:
            continue
        if p.startswith("<") and p.endswith(">"):
            toks.append(("tag", p))
        else:
            toks.append(("txt", p))
    return toks


def esc(s):
    return s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


def analyze(xml):
    """Return (highlighted_xml, [(word_count, sentence_text), ... all sentences])."""
    toks = xml_tokens(xml)
    decoded = []
    plain_parts = []
    pos = 0
    for i, (kind, val) in enumerate(toks):
        if kind == "txt":
            d = html.unescape(val)
            decoded.append((i, pos, d))
            plain_parts.append(d)
            pos += len(d)
    plain = "".join(plain_parts)
    sents = split_sentences(plain)
    flagged = [(a, b) for (a, b) in sents if len(plain[a:b].split()) > THRESHOLD]
    # rebuild: wrap the overlapping slice of each text token
    out = []
    for i, (kind, val) in enumerate(toks):
        if kind == "tag":
            out.append(val)
            continue
        d = html.unescape(val)
        s = [p for (j, p, dd) in decoded if j == i][0]
        e = s + len(d)
        cursor = 0
        pieces = []
        for (a, b) in flagged:
            lo, hi = max(a, s), min(b, e)
            if lo >= hi:
                continue
            if lo - s > cursor:
                pieces.append(esc(d[cursor:lo - s]))
            pieces.append('<span backColor="%s">%s</span>' % (GREY, esc(d[lo - s:hi - s])))
            cursor = hi - s
        if cursor < len(d):
            pieces.append(esc(d[cursor:]))
        out.append("".join(pieces))
    hl = "".join(out)
    stats = [(len(plain[a:b].split()), plain[a:b]) for (a, b) in sents]
    return hl, stats


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    for f in sys.argv[1:]:
        if f.startswith("--threshold="):
            global THRESHOLD
            THRESHOLD = int(f.split("=", 1)[1])
    src, out_pdf, out_tsv = args
    raw = open(src, encoding="utf-8").read()
    md = B.clean_markdown(raw)
    blocks = B.parse_blocks(md)

    new_blocks = []
    rows = []
    started = False
    cur_h2, cur_h3 = "", ""
    total_sents = 0
    for kind, val in blocks:
        if kind == "h2":
            cur_h2, cur_h3 = (val or "").strip(), ""
            if cur_h2 == "Abstract":
                started = True
            new_blocks.append((kind, val))
            continue
        if kind == "h3":
            cur_h3 = (val or "").strip()
            new_blocks.append((kind, val))
            continue
        if not started or kind not in ("p", "bullets", "figure"):
            new_blocks.append((kind, val))
            continue
        section = f"{cur_h2} > {cur_h3}" if cur_h3 else cur_h2

        def do_block(text, btype):
            nonlocal total_sents
            xml = ORIG_INLINE(text)
            hl, stats = analyze(xml)
            HL[text] = hl
            total_sents += len(stats)
            for wc, sent in stats:
                if wc > THRESHOLD:
                    rows.append(dict(section=section, block=btype, words=wc,
                                     sentence=re.sub(r"\s+", " ", sent).strip()))

        if kind == "p":
            if val.strip().startswith("**Keywords**"):
                new_blocks.append((kind, val))
                continue
            btype = "note" if val.startswith("Note: ") else "paragraph"
            keep_sec = section
            if val.strip().startswith("**Importance**"):
                section = "Importance"
            do_block(val, btype)
            section = keep_sec
            new_blocks.append((kind, val))
        elif kind == "bullets":
            for it in val:
                do_block(it, "legend")
            new_blocks.append((kind, val))
        elif kind == "figure":
            path, cap = val
            do_block(cap, "caption")
            new_blocks.append((kind, val))

    # ---- build highlighted PDF with the exact layout utilities of B
    story = B.flowables_from_blocks(new_blocks)
    doc = BaseDocTemplate(out_pdf, pagesize=letter, leftMargin=B.LEFT,
                          rightMargin=B.RIGHT, topMargin=B.TOP, bottomMargin=B.BOTTOM,
                          title="A detectability boundary for microbial strain variants "
                                "in public liver disease metagenomes (long-sentence review)",
                          author="Review copy")
    frame = Frame(B.LEFT, B.BOTTOM, B.TEXT_W, B.PAGE_H - B.TOP - B.BOTTOM, id="main",
                  leftPadding=0, rightPadding=0, topPadding=0, bottomPadding=0)
    doc.addPageTemplates([PageTemplate(id="main", frames=[frame])])
    holder = {}

    def mk_canvas(*a, **k):
        c = B.NumberedCanvas(*a, **k)
        c._ln_seq = holder.setdefault("seq", [0])
        return c

    doc.build(story, canvasmaker=mk_canvas)

    # ---- TSV
    os.makedirs(os.path.dirname(os.path.abspath(out_tsv)) or ".", exist_ok=True)
    with open(out_tsv, "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["#", "section", "block", "words", "sentence"])
        for n, r in enumerate(rows, 1):
            w.writerow([n, r["section"], r["block"], r["words"], r["sentence"]])

    from collections import Counter
    bysec = Counter(r["section"].split(" > ")[0] for r in rows)
    print(f"written {out_pdf}\nwritten {out_tsv}")
    print(f"sentences scanned: {total_sents}; flagged (>{THRESHOLD} words): {len(rows)}")
    for k, v in bysec.most_common():
        print(f"  {k}: {v}")


if __name__ == "__main__":
    main()
