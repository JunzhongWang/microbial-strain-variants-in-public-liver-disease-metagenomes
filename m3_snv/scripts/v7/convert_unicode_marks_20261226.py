#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""v7 conversion (2026-12-26): replace every Unicode superscript/subscript
character in the v6 sources with explicit <sup>...</sup> / <sub>...</sub>
markup, so that the DOCX/PDF builders can emit true typeset super/subscripts.

Inputs (read-only):  docs/revision_v6/
Outputs:             docs/revision_v7/ (+ ledger scripts/v7/v7_conversion_ledger.json)

Rules:
  * Contiguous runs of Unicode super- or subscript characters become one tag.
  * Unicode superscript/subscript minus (U+207B / U+208B) maps to U+2212 MINUS SIGN.
  * A run ending in a minus sign immediately followed by a Greek letter absorbs
    the letter (q₁₋α -> q<sub>1−α</sub>; e⁻λ -> e<sup>−λ</sup>).
  * The legacy single token T~H~1 becomes T<sub>H</sub>1.
  * No other character is changed; strip-format equality with v6 is asserted.
"""
import hashlib
import json
import os
import re
import shutil
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
M3 = os.path.dirname(os.path.dirname(HERE))
SRC = os.path.join(M3, "docs", "revision_v6")
OUT = os.path.join(M3, "docs", "revision_v7")

SUP = '⁰¹²³⁴⁵⁶⁷⁸⁹⁺⁻⁼⁽⁾ⁿⁱ'
SUB = '₀₁₂₃₄₅₆₇₈₉₊₋₌₍₎ₐₑₒₓₔₕₖₗₘₙₚₛₜ'
SUP_MAP = {
    '⁰': '0', '¹': '1', '²': '2', '³': '3', '⁴': '4', '⁵': '5', '⁶': '6',
    '⁷': '7', '⁸': '8', '⁹': '9', '⁺': '+', '⁻': '−', '⁼': '=', '⁽': '(',
    '⁾': ')', 'ⁿ': 'n', 'ⁱ': 'i',
}
SUB_MAP = {
    '₀': '0', '₁': '1', '₂': '2', '₃': '3', '₄': '4', '₅': '5', '₆': '6',
    '₇': '7', '₈': '8', '₉': '9', '₊': '+', '₋': '−', '₌': '=', '₍': '(',
    '₎': ')', 'ₐ': 'a', 'ₑ': 'e', 'ₒ': 'o', 'ₓ': 'x', 'ₔ': 'ə', 'ₕ': 'h',
    'ₖ': 'k', 'ₗ': 'l', 'ₘ': 'm', 'ₙ': 'n', 'ₚ': 'p', 'ₛ': 's', 'ₜ': 't',
}
ALL = SUP + SUB
GREEK_CHAR = re.compile(r'[\u0370-\u03ff]')


def is_greek(ch):
    return bool(ch and GREEK_CHAR.match(ch))


def md5_bytes(b):
    return hashlib.md5(b).hexdigest()


def md5_file(p):
    return md5_bytes(open(p, 'rb').read())


def convert(text):
    """Unicode marks -> <sup>/<sub> tags. Returns (new_text, records)."""
    out = []
    recs = []
    i, n = 0, len(text)
    line = 1
    while i < n:
        c = text[i]
        if c in ALL:
            kind = 'sup' if c in SUP else 'sub'
            pool = SUP if kind == 'sup' else SUB
            mp = SUP_MAP if kind == 'sup' else SUB_MAP
            j = i
            run = []
            while j < n and text[j] in pool:
                run.append(text[j])
                j += 1
            mapped = ''.join(mp[x] for x in run)
            absorbed = ''
            if run[-1] in ('⁻', '₋') and j < n and is_greek(text[j]):
                absorbed = text[j]
                mapped += absorbed
                j += 1
            tag = '<%s>%s</%s>' % (kind, mapped, kind)
            out.append(tag)
            recs.append({
                'line': text.count('\n', 0, i) + 1,
                'kind': kind,
                'original': ''.join(run) + absorbed,
                'replacement': tag,
                'inner': mapped,
                'absorbed_greek': absorbed,
                'context': text[max(0, i - 30):min(n, j + 30)].replace('\n', ' '),
            })
            i = j
        else:
            if c == '\n':
                line += 1
            out.append(c)
            i += 1
    return ''.join(out), recs


def strip_v6(text):
    """Plain-character projection of a v6 source (marks -> base, Greek kept)."""
    text = text.replace('T~H~1', 'TH1')
    out = []
    i, n = 0, len(text)
    while i < n:
        c = text[i]
        if c in ALL:
            pool = SUP if c in SUP else SUB
            mp = SUP_MAP if c in SUP else SUB_MAP
            j = i
            run = []
            while j < n and text[j] in pool:
                run.append(text[j])
                j += 1
            mapped = ''.join(mp[x] for x in run)
            if run[-1] in ('⁻', '₋') and j < n and is_greek(text[j]):
                mapped += text[j]
                j += 1
            out.append(mapped)
            i = j
        else:
            out.append(c)
            i += 1
    return ''.join(out)


def strip_v7(text):
    """Plain-character projection of a v7 source (tags -> inner)."""
    return re.sub(r'</?(?:sup|sub)>', '', text)


def main():
    os.makedirs(OUT, exist_ok=True)
    os.makedirs(os.path.join(OUT, 'pdf'), exist_ok=True)
    # copy figures and tables (source tables; S15 min reporting overwritten below)
    for sub in ('figures', 'tables'):
        dst = os.path.join(OUT, sub)
        if os.path.exists(dst):
            shutil.rmtree(dst)
        shutil.copytree(os.path.join(SRC, sub), dst)
        print('copied tree:', sub)

    jobs = [
        ('main', 'M3A_manuscript_v6_mSystems_20261226.md', 'M3A_manuscript_v7_mSystems_20261226.md'),
        ('note', 'Supplementary_Note_S1_v6.md', 'Supplementary_Note_S1_v7.md'),
        ('cover', 'Cover_Letter_v6_mSystems_20261226.md', 'Cover_Letter_v7_mSystems_20261226.md'),
        ('table_s16', os.path.join('tables', 'Table_S15_minimum_reporting.tsv'),
         os.path.join('tables', 'Table_S15_minimum_reporting.tsv')),
    ]
    ledger = {'generated': '2026-12-26', 'src': 'docs/revision_v6', 'dst': 'docs/revision_v7',
              'files': {}, 'total_mark_chars': 0, 'total_tags': 0}
    for key, rel_src, rel_dst in jobs:
        sp = os.path.join(SRC, rel_src)
        dp = os.path.join(OUT, rel_dst)
        raw = open(sp, encoding='utf-8').read()
        n_mark = sum(c in ALL for c in raw)
        new, recs = convert(raw)
        if key == 'main':
            assert new.count('T~H~1') == 1, 'expected one T~H~1'
            new = new.replace('T~H~1', 'T<sub>H</sub>1')
        # assertions
        left = sum(c in ALL for c in new)
        assert left == 0, (rel_dst, left)
        assert strip_v6(raw) == strip_v7(new), ('content mismatch after normalization', rel_dst)
        assert sum(len(r['original']) - len(r['absorbed_greek']) for r in recs) == n_mark, (rel_dst, n_mark)
        os.makedirs(os.path.dirname(dp), exist_ok=True)
        open(dp, 'w', encoding='utf-8').write(new)
        n_sup = sum(1 for r in recs if r['kind'] == 'sup')
        n_sub = sum(1 for r in recs if r['kind'] == 'sub')
        absorbed = [r for r in recs if r['absorbed_greek']]
        ledger['files'][key] = {
            'src': 'docs/revision_v6/' + rel_src.replace(os.sep, '/'),
            'dst': 'docs/revision_v7/' + rel_dst.replace(os.sep, '/'),
            'md5_src': md5_file(sp), 'md5_dst': md5_file(dp),
            'mark_chars': n_mark, 'tags': len(recs), 'tags_sup': n_sup, 'tags_sub': n_sub,
            'absorbed_greek': [{'line': r['line'], 'original': r['original'],
                                'replacement': r['replacement'], 'context': r['context']}
                               for r in absorbed],
            'equality_after_strip': True,
            'records': recs,
        }
        ledger['total_mark_chars'] += n_mark
        ledger['total_tags'] += len(recs)
        print('%-10s marks %3d -> tags %3d (sup %d, sub %d), absorbed Greek %d, md5 %s'
              % (key, n_mark, len(recs), n_sup, n_sub, len(absorbed), md5_file(dp)))
    lp = os.path.join(HERE, 'v7_conversion_ledger.json')
    with open(lp, 'w', encoding='utf-8') as f:
        json.dump(ledger, f, ensure_ascii=False, indent=1)
    print('TOTAL mark chars', ledger['total_mark_chars'], 'tags', ledger['total_tags'])
    print('ledger:', lp, md5_file(lp))


if __name__ == '__main__':
    main()
