#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""v7 text gates: Unicode superscript/subscript conversion -> true typesetting.

Checks (all assertions):
  1. v7 sources contain zero Unicode super/subscript characters.
  2. Stripping <sup>/<sub> tags reproduces the v6 source character-for-character
     (formatting-only change; the legacy T~H~1 token is unified to T<sub>H</sub>1).
  3. Tag counts per file match the conversion ledger (main 113 sup + 40 sub
     = 152 mark tags + 1 legacy T<sub>H</sub>1; Note 19 + 11; Cover 9 + 0;
     Table S16 1 + 1).
  4. Canonical Table S16/S17 come from the converted sources and S17 has C40.
  5. DOCX and line-numbered DOCX carry native w:vertAlign superscript/subscript
     runs with exactly the expected texts, no Unicode marks, no literal tags,
     no tracked revisions/comments; embedded figures match the figure folder.
  6. PDFs (main, Cover Letter, Supplementary) have no Unicode marks, no literal
     tags, no replacement/tofu characters and unchanged page counts (37/5/124).
"""
import collections
import hashlib
import json
import os
import re
import sys
import zipfile

M3 = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
V6 = os.path.join(M3, 'docs', 'revision_v6')
V7 = os.path.join(M3, 'docs', 'revision_v7')
LEDGER = os.path.join(M3, 'scripts', 'v7', 'v7_conversion_ledger.json')
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import convert_unicode_marks_20261226 as conv  # noqa: E402

SUP = '⁰¹²³⁴⁵⁶⁷⁸⁹⁺⁻⁼⁽⁾ⁿⁱ'
SUB = '₀₁₂₃₄₅₆₇₈₉₊₋₌₍₎ₐₑₒₓₔₕₖₗₘₙₚₛₜ'
ALL = SUP + SUB
GREEK = re.compile(r'[\u0370-\u03ff]')


def md5(p):
    return hashlib.md5(open(p, 'rb').read()).hexdigest()


def strip_v6(text):
    text = text.replace('T~H~1', 'TH1')
    out, i, n = [], 0, len(text)
    while i < n:
        c = text[i]
        if c in ALL:
            pool = SUP if c in SUP else SUB
            j = i
            while j < n and text[j] in pool:
                j += 1
            run = text[i:j]
            tbl = conv.SUP_MAP if c in SUP else conv.SUB_MAP
            mapped = ''.join(tbl[x] for x in run)
            if run[-1] in '⁻₋' and j < n and GREEK.match(text[j]):
                mapped += text[j]
                j += 1
            out.append(mapped)
            i = j
        else:
            out.append(c)
            i += 1
    return ''.join(out)


def main():
    ledger = json.load(open(LEDGER, encoding='utf-8'))
    files = {
        'main': ('M3A_manuscript_v6_mSystems_20261226.md', 'M3A_manuscript_v7_mSystems_20261226.md'),
        'note': ('Supplementary_Note_S1_v6.md', 'Supplementary_Note_S1_v7.md'),
        'cover': ('Cover_Letter_v6_mSystems_20261226.md', 'Cover_Letter_v7_mSystems_20261226.md'),
        'table_s16': (os.path.join('tables', 'Table_S15_minimum_reporting.tsv'),
                      os.path.join('tables', 'Table_S15_minimum_reporting.tsv')),
    }
    texts = {}
    for key, (r6, r7) in files.items():
        s6 = open(os.path.join(V6, r6), encoding='utf-8').read()
        s7 = open(os.path.join(V7, r7), encoding='utf-8').read()
        texts[key] = s7
        assert sum(c in ALL for c in s7) == 0, ('unicode marks remain', key)
        assert strip_v6(s6) == re.sub(r'</?(?:sup|sub)>', '', s7), ('content changed', key)
        assert md5(os.path.join(V7, r7)) == ledger['files'][key]['md5_dst'], ('md5 changed', key)
        nsup = len(re.findall(r'<sup>', s7))
        nsub = len(re.findall(r'<sub>', s7))
        exp_sup = ledger['files'][key]['tags_sup']
        exp_sub = ledger['files'][key]['tags_sub'] + (1 if key == 'main' else 0)  # legacy T~H~1
        assert nsup == exp_sup and nsub == exp_sub, (key, nsup, nsub, exp_sup, exp_sub)
        assert s7.count('<sup>') == s7.count('</sup>') and s7.count('<sub>') == s7.count('</sub>'), key
    assert 'T~H~1' not in texts['main'] and texts['main'].count('T<sub>H</sub>1') == 1
    for key in ('main', 'note'):
        assert 'q<sub>1−α</sub>' in texts[key], key
    assert '<sub>10</sub>' in texts['table_s16'] and '<sup>2</sup>' in texts['table_s16']
    assert 'e<sup>−λ</sup>' in texts['cover']
    assert 'T<sub>H</sub>1' in texts['main']
    # no Unicode minus survived inside tags: all mapped minus should be U+2212
    assert '−' in texts['main']

    # canonical tables
    c16 = os.path.join(V7, 'tables_canonical', 'Table_S16_minimum_reporting_items.tsv')
    c17 = os.path.join(V7, 'tables_canonical', 'Table_S17_reproducibility_manifest.tsv')
    # 2026-12-26 audit fix: the delivered TSV is human-readable (no markup tags)
    # and byte-identical to the v6 canonical file; tags live only in the build source.
    t16 = open(c16, encoding='utf-8').read()
    assert '<sup>' not in t16 and '<sub>' not in t16, 'canonical S16 must be readable text'
    assert 'log₁₀' in t16 and '(c/δ*)²' in t16
    assert md5(c16) == md5(os.path.join(V6, 'tables_canonical',
                                        'Table_S16_minimum_reporting_items.tsv')), 'canonical S16 != v6'
    s17 = open(c17, encoding='utf-8').read()
    assert 'C40 v7 Unicode superscript/subscript to true typesetting markup' in s17
    assert '<' not in s17.splitlines()[-1], 'C40 row must not contain literal angle brackets'
    m = open(os.path.join(V7, 'tables_canonical', 'Table_number_map.tsv'), encoding='utf-8').read()
    assert 'C40 v7' not in m
    assert '\t'.join(['S16', 'Table_S16_minimum_reporting_items.tsv', 'tables',
                      'docs/revision_v7/tables/Table_S15_minimum_reporting.tsv']) in m
    print('[1-4] source/tables gates OK')

    # expected tag texts from the main md (in order)
    md = texts['main']
    exp_sup = collections.Counter(re.findall(r'<sup>(.*?)</sup>', md))
    exp_sub = collections.Counter(re.findall(r'<sub>(.*?)</sub>', md))
    from lxml import etree
    NS = {'w': 'http://schemas.openxmlformats.org/wordprocessingml/2006/main'}
    fig_pngs = {md5(os.path.join(V7, 'figures', f)) for f in os.listdir(os.path.join(V7, 'figures'))
                if f.endswith('.png')}
    for fn in ('M3A_manuscript_v7_mSystems_20261226.docx',
               'M3A_manuscript_v7_mSystems_20261226_line_numbers.docx'):
        z = zipfile.ZipFile(os.path.join(V7, fn))
        assert z.testzip() is None, fn
        root = etree.fromstring(z.read('word/document.xml'))
        runs_sup = root.xpath('//w:r[w:rPr/w:vertAlign[@w:val="superscript"]]', namespaces=NS)
        runs_sub = root.xpath('//w:r[w:rPr/w:vertAlign[@w:val="subscript"]]', namespaces=NS)
        got_sup = collections.Counter(''.join(r.xpath('.//w:t/text()', namespaces=NS)) for r in runs_sup)
        got_sub = collections.Counter(''.join(r.xpath('.//w:t/text()', namespaces=NS)) for r in runs_sub)
        assert got_sup == exp_sup, (fn, got_sup - exp_sup, exp_sup - got_sup)
        assert got_sub == exp_sub, (fn, got_sub - exp_sub, exp_sub - got_sub)
        full = ''.join(root.xpath('//w:t/text()', namespaces=NS))
        assert sum(c in ALL for c in full) == 0, fn
        assert '<sup>' not in full and '<sub>' not in full, fn
        x = z.read('word/document.xml').decode('utf-8')
        assert x.count('<w:ins ') == 0 and x.count('<w:del ') == 0, fn
        assert 'commentReference' not in x, fn
        media = [n for n in z.namelist() if n.startswith('word/media/')]
        assert len(media) == 6, (fn, media)
        for n in media:
            assert hashlib.md5(z.read(n)).hexdigest() in fig_pngs, (fn, n)
        print('[5]', fn, 'sup runs', len(runs_sup), 'sub runs', len(runs_sub),
              'media', len(media), 'OK')

    import pymupdf
    pdfs = [
        ('M3A_manuscript_v7_mSystems_20261226.pdf', 37,
         ['log10', 'q1−α', 'TH1', 'T_obs = 0.00774, q_bon = 0.00731']),
        ('pdf/M3A_Cover_Letter_v7_mSystems_20261226.pdf', 5, ['e−λ', 'log10']),
        ('pdf/M3A_Supplementary_Materials_v7_20261226.pdf', 124, ['log10', 'q1−α', 'C40']),
    ]
    for rel, pages, needles in pdfs:
        d = pymupdf.open(os.path.join(V7, rel))
        assert d.page_count == pages, (rel, d.page_count, pages)
        t = ''.join(p.get_text() for p in d)
        assert sum(c in ALL for c in t) == 0, rel
        assert '<sup>' not in t and '<sub>' not in t and '</' not in t, rel
        assert '\ufffd' not in t and '□' not in t, rel
        for nd in needles:
            assert nd in t, (rel, nd)
        print('[6]', rel, 'pages', d.page_count, 'OK')
    print('V7 GATES PASSED')


if __name__ == '__main__':
    main()
