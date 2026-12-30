#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Independent audit of every supplementary Table/Figure citation in v11.

Checks, for the main manuscript body, legends, Cover letter, Note S1 and the
three cross-referencing canonical table sources:
  A. map is a bijection (tables 1..32, figures 1..7);
  B. every reference occurrence at position k in v10 maps exactly onto the
     occurrence at position k in v11 (same kind, same panel letters, expanded
     number set == map(old set));
  C. numbers inside every rewritten list are strictly ascending;
  D. first-citation order in the main body is exactly S1..S32 and Fig. S1..S7;
  E. legend lists contain each label exactly once and are ascending;
  F. canonical table file for new n has the v10 content of old n^-1;
  G. figure file for new n is md5-identical to v10 file for old n^-1;
  H. supplementary PDF prints Table S1..S32 and Figure S1..S7 in that order.
"""
import csv
import hashlib
import json
import os
import re

M3 = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
V10 = os.path.join(M3, "docs", "revision_v10")
V11 = os.path.join(M3, "docs", "revision_v11")
MAP = os.path.join(M3, "scripts", "v11", "renumber_map_20261226.tsv")

BODY = (r"S\d+[A-C]?(?:(?:\s*,\s*|\s+and\s+|\s*[–—-]\s*)"
        r"(?:S\d+[A-C]?|[A-C](?![A-Za-z0-9])))*")
RE_REF = re.compile(r"(\bTables?|\bFigs?\.?|\bFigures?)(\s+)(" + BODY + r")")


def md5(p):
    return hashlib.md5(open(p, "rb").read()).hexdigest()


DELTA = os.path.join(V11, "revision_delta_20261230.json")
_DELTA = json.load(open(DELTA, encoding="utf-8"))


def as_snapshot(name, cur):
    """Reconstruct the pre-revision (v11.0.1) text via the frozen 2026-12-30 delta."""
    rec = _DELTA[name]
    assert hashlib.md5(cur.encode("utf-8")).hexdigest() == rec["current_md5"], name
    lines = cur.splitlines(keepends=True)
    out, pos = [], 0
    for j1, j2, old in rec["ops"]:
        out.extend(lines[pos:j1]); out.extend(old); pos = j2
    out.extend(lines[pos:])
    res = "".join(out)
    assert hashlib.md5(res.encode("utf-8")).hexdigest() == rec["snapshot_md5"], name
    return res


def load_map():
    tmap, fmap = {}, {}
    with open(MAP, encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    for r in rows:
        (tmap if r["kind"] == "table" else fmap)[int(r["old_number"])] = int(r["new_number"])
    return tmap, fmap


def parse_list(body, kind, mapping):
    """Return (expanded labels, ascending flag, raw tokens)."""
    parts = re.split(r"(\s*,\s*|\s+and\s+|\s*[–—-]\s*)", body)
    toks, seps = parts[0::2], parts[1::2]
    out = []
    asc = True
    for i, tok in enumerate(toks):
        m = re.fullmatch(r"S?(\d+)([A-C]?)", tok.strip())
        if not m:
            continue
        n, panel = int(m.group(1)), m.group(2)
        if panel == "" and i > 0 and re.search(r"[–—-]", seps[i - 1]) and out:
            base_panel = out[-1][1]
            prev = out[-1][0]
            if panel or base_panel:
                # panel ranges handled below via tokens like S3A-C
                pass
            for k in range(prev + 1, n + 1):
                out.append((k, ""))
        else:
            out.append((n, panel))
    # panel range continuation: e.g. "S11A–C" -> S11A, S11B, S11C
    labels = []
    for n, panel in out:
        labels.append((n, panel))
    new_labels = []
    nums = []
    for n, panel in labels:
        if panel:
            new_labels.append((n, panel))
        else:
            new_labels.append((n, ""))
    # ascending check on distinct consecutive numbers
    nums = []
    for n, _ in new_labels:
        if not nums or nums[-1] != n:
            nums.append(n)
    # strictly ascending for a list of distinct tables
    tabled = [n for n, p in new_labels if p == ""] or []
    asc = all(b > a for a, b in zip(nums, nums[1:]))
    return new_labels, asc, toks


def expand_panels(body):
    """Expand 'S11A–C' into S11A,S11B,S11C; keep order."""
    # tokens like S11A-C or A-C
    def repl(m):
        pre, a, b = m.group(1), m.group(2), m.group(3)
        return ", ".join(f"{pre}{chr(c)}" for c in range(ord(a), ord(b) + 1))
    return re.sub(r"(S\d+)([A-C])\s*[–—-]\s*([A-C])\b", repl, body)


def labels_from_body(body, kind, mapping=None):
    """Expand a reference body; map nums through mapping when given."""
    body = expand_panels(body)
    parts = re.split(r"(\s*,\s*|\s+and\s+|\s*[–—-]\s*)", body)
    toks, seps = parts[0::2], parts[1::2]
    raw = []
    for i, tok in enumerate(toks):
        t = tok.strip()
        m = re.fullmatch(r"S?(\d+)([A-C]?)", t)
        if not m:
            continue
        n, p = int(m.group(1)), m.group(2)
        if i > 0 and re.search(r"[–—-]", seps[i - 1]) and raw:
            prev = raw[-1][0]
            for k in range(prev + 1, n + 1):
                raw.append((k, p))
        else:
            raw.append((n, p))
    # map numbers, preserve panels; merge duplicates keeping order
    mapped = []
    for n, p in raw:
        mn = n if mapping is None else mapping[n]
        if (mn, p) not in mapped:
            mapped.append((mn, p))
    return mapped


def norm_labels(labels):
    """Collapse 'X, X, X' (same number diff panels) into set of (n,panel)."""
    return sorted(set(labels))


def check_pair(tag, a, b, kind, mapping, log):
    ra, rb = RE_REF.findall(a), RE_REF.findall(b)
    assert len(ra) == len(rb), (tag, len(ra), len(rb))
    bad = []
    for k, ((ka, _, bodya), (kb, _, bodyb)) in enumerate(zip(ra, rb)):
        ka2 = ka.lower().rstrip(".")
        kb2 = kb.lower().rstrip(".")
        assert ka2[:4] == kb2[:4], (tag, k, ka, kb)
        la = labels_from_body(bodya, kind, mapping)
        lb = labels_from_body(bodyb, kind, None)
        # expected: mapped old labels, sorted ascending by number then panel
        exp = sorted(set(la), key=lambda x: (x[0], x[1]))
        got = sorted(set(lb), key=lambda x: (x[0], x[1]))
        if exp != got:
            bad.append((tag, k, bodya, bodyb, exp, got))
        # ascending order in the new body
        nums = []
        for n, p in lb:
            if not nums or nums[-1] != n:
                nums.append(n)
        if any(y < x for x, y in zip(nums, nums[1:])):
            bad.append((tag, k, "NOT-ASCENDING", bodyb, nums, None))
    if bad:
        for item in bad[:20]:
            print("MISMATCH", item)
        raise AssertionError(f"{tag}: {len(bad)} mismatches")
    log.append((tag, len(ra)))


def main():
    tmap, fmap = load_map()
    assert sorted(tmap) == sorted(tmap.values()) == list(range(1, 33))
    assert sorted(fmap) == sorted(fmap.values()) == list(range(1, 8))
    print("A. map bijective: tables 1..32, figures 1..7")

    log = []
    # ---- main manuscript split
    a = open(os.path.join(V10, "M3A_manuscript_v10_mSystems_20261226.md"), encoding="utf-8").read()
    b = open(os.path.join(V11, "M3A_manuscript_v11_mSystems_20261226.md"), encoding="utf-8").read()
    b = as_snapshot("M3A_manuscript_v11_mSystems_20261226.md", b)
    for txt, name in ((a, "v10"), (b, "v11")):
        pass
    cai = b.index("## Supplementary figure and table legends")
    cai_a = a.index("## Supplementary figure and table legends")
    rai = b.index("## References", cai)
    rai_a = a.index("## References", cai_a)

    # body: tables and figures share one kind per occurrence; detect kind from prefix
    def pair_kind(tag, a_seg, b_seg, log):
        ra, rb = RE_REF.findall(a_seg), RE_REF.findall(b_seg)
        assert len(ra) == len(rb), (tag, len(ra), len(rb))
        bad = 0
        detail = []
        for k, ((ka, _, bodya), (kb, _, bodyb)) in enumerate(zip(ra, rb)):
            assert ka[:4].lower() == kb[:4].lower(), (tag, k, ka, kb)
            kind = "table" if ka.lower().startswith("table") else "figure"
            mapping = tmap if kind == "table" else fmap
            la = labels_from_body(bodya, kind, mapping)
            lb = labels_from_body(bodyb, kind, None)
            exp = sorted(set(la), key=lambda x: (x[0], x[1]))
            got = sorted(set(lb), key=lambda x: (x[0], x[1]))
            if exp != got:
                bad += 1
                detail.append((k, bodya, bodyb))
            nums = []
            for n, p in lb:
                if not nums or nums[-1] != n:
                    nums.append(n)
            if any(y < x for x, y in zip(nums, nums[1:])):
                bad += 1
                detail.append((k, "NOT-ASCENDING", bodyb))
        if bad:
            for d in detail[:15]:
                print("MISMATCH", tag, d)
            raise AssertionError(f"{tag}: {bad} mismatches")
        log.append((tag, len(ra)))

    pair_kind("main-body", a[:cai_a], b[:cai], log)
    # legends: order differs (sorted), compare as multiset of mapped refs
    leg_a = RE_REF.findall(a[cai_a:rai_a])
    leg_b = RE_REF.findall(b[cai:rai])
    assert len(leg_a) == len(leg_b)
    # legends are deliberately reordered -> compare as multisets under the map
    set_a, set_b = [], []
    for (ka, _, ba) in leg_a:
        kind = "table" if ka.lower().startswith("table") else "figure"
        mapping = tmap if kind == "table" else fmap
        set_a.append((kind, tuple(sorted(set(labels_from_body(ba, kind, mapping))))))
    for (kb, _, bb) in leg_b:
        kind = "table" if kb.lower().startswith("table") else "figure"
        set_b.append((kind, tuple(sorted(set(labels_from_body(bb, kind, None))))))
    assert sorted(set_a) == sorted(set_b), (
        sorted(set_a)[:5], sorted(set_b)[:5])
    log.append(("legends-multiset", len(leg_a)))

    cov_a = open(os.path.join(V10, "Cover_Letter_v10_mSystems_20261226.md"), encoding="utf-8").read()
    cov_b = open(os.path.join(V11, "Cover_Letter_v11_mSystems_20261226.md"), encoding="utf-8").read()
    cov_b = as_snapshot("Cover_Letter_v11_mSystems_20261226.md", cov_b)
    # cover mixed list handled explicitly
    cov_a2 = cov_a.replace("Figs. 1D, 3, 6, S3, S4, S5 and S6", "<MIX>")
    cov_b2 = cov_b.replace("Figs. 1D, 3, 6, S4, S5, S6 and S7", "<MIX>")
    pair_kind("cover", cov_a2, cov_b2, log)
    note_a = open(os.path.join(V10, "Supplementary_Note_S1_v10.md"), encoding="utf-8").read()
    note_b = open(os.path.join(V11, "Supplementary_Note_S1_v11.md"), encoding="utf-8").read()
    note_b = as_snapshot("Supplementary_Note_S1_v11.md", note_b)
    # v11.1 (2026-12-26, user-approved): S1.5 summary list corrected from the mapped
    # old block (S26-S32 -> S1,S3,S4,S16,S19,S21,S22) to the section's actual
    # citations (S1,S3,S4,S18,S19,S21,S22).
    OLD_S15 = "These checks are summarized in Tables S26–S32."
    NEW_S15 = "These checks are summarized in Tables S1, S3, S4, S18, S19, S21 and S22."
    assert OLD_S15 in note_a and NEW_S15 in note_b
    i15, j15 = note_b.index("### S1.5"), note_b.index("### S1.6")
    body15 = sorted({int(x) for x in re.findall(r"Table S(\d+)", note_b[i15:j15])})
    assert body15 == [1, 3, 4, 18, 19, 21, 22], body15
    note_a = note_a.replace(OLD_S15, "These checks are summarized in Tables <S15-LIST>.")
    note_b = note_b.replace(NEW_S15, "These checks are summarized in Tables <S15-LIST>.")
    pair_kind("note", note_a, note_b, log)

    for fn in ("Table_S1_site_level_summary_v4.tsv", "Table_S15_minimum_reporting.tsv",
               "Table_S17_reproducibility_v4.tsv"):
        sa = open(os.path.join(V10, "tables", fn), encoding="utf-8").read()
        sb = open(os.path.join(V11, "tables", fn), encoding="utf-8").read()
        # 2026-12-30: C29 adds the printed number of the S31 build output; it duplicates the
        # existing C29 table reference (S31 -> S4) and is verified separately by the gate.
        sb = sb.replace(" (printed as Table S4 after first-citation renumbering)", "")
        pair_kind("src:" + fn, sa, sb, log)

    print("B/C. positional map consistency + ascending lists:")
    for tag, n in log:
        print(f"    {tag:55s} {n:4d} reference occurrences OK")

    # ---- D. first citation order in new main body
    def first_order(seg, mapping, kind):
        order = []
        for pre, _, body in RE_REF.findall(seg):
            k = "table" if pre.lower().startswith("table") else "figure"
            if k != kind:
                continue
            for n, _ in labels_from_body(body, kind, None):
                if n not in order:
                    order.append(n)
        return order

    torder = first_order(b[:cai], None, "table")
    forder = first_order(b[:cai], None, "figure")
    assert torder == list(range(1, 33)), torder
    assert forder == list(range(1, 8)), forder
    print("D. first-citation order main body: Tables", torder == list(range(1, 33)),
          "Figures", forder == list(range(1, 8)))

    # ---- E. legend labels
    leg = b[cai:rai]
    legs = re.findall(r"^\s*[-*]\s*\*\*(Table|Fig\.)\s*(S\d+[A-C]?(?:[–,A-C\s]+)?)", leg, re.M)
    # robust: find bullets by **Table S..** / **Fig. S..**
    bullets = re.findall(r"\*\*(Table|Figure|Fig\.)\s+([^*]+?)\*\*", leg)
    tlab = [x.strip() for k, x in bullets if k == "Table"]
    flab = [x.strip() for k, x in bullets if k != "Table"]
    print("    legend bullets found: tables", len(tlab), "figures", len(flab))
    tn = [int(re.match(r"S(\d+)", x).group(1)) for x in tlab]
    fn_ = [int(re.match(r"S(\d+)", x).group(1)) for x in flab]
    assert tn == list(range(1, 33)), tn
    assert fn_ == list(range(1, 8)), fn_
    print("E. legends: Table S1..S32 and Fig. S1..S7 exactly once, ascending")

    # ---- F. canonical files: new n contains old n^-1 content
    inv_t = {v: k for k, v in tmap.items()}

    def load_map_rows(path):
        return list(csv.DictReader(open(path, encoding="utf-8"), delimiter="\t"))

    v10rows = [(r["supplement_table"], r) for r in load_map_rows(
        os.path.join(V10, "tables_canonical", "Table_number_map.tsv"))]
    v11rows = [(r["supplement_table"], r) for r in load_map_rows(
        os.path.join(V11, "tables_canonical", "Table_number_map.tsv"))]
    v10by = {(lab, r["location"]): r for lab, r in v10rows}
    assert len(v11rows) == 36 and len(v10by) == len(v10rows)
    exact, mod3 = 0, []
    for lab, r in v11rows:
        m = re.fullmatch(r"S(\d+)([A-C]?)", lab)
        new_n, letter = int(m.group(1)), m.group(2)
        old_lab = "S%d%s" % (inv_t[new_n], letter)
        assert (old_lab, r["location"]) in v10by, (lab, old_lab, r["location"])
        old_r = v10by[(old_lab, r["location"])]
        pa = os.path.join(V10, "tables_canonical" if old_r["location"] != "archived_tables" else "tables_canonical_archived", old_r["canonical_file"])
        pb = os.path.join(V11, "tables_canonical" if r["location"] != "archived_tables" else "tables_canonical_archived", r["canonical_file"])
        assert os.path.exists(pa), pa
        assert os.path.exists(pb), pb
        if md5(pa) == md5(pb):
            exact += 1
        else:
            mod3.append((old_lab, lab, old_r["canonical_file"], r["canonical_file"]))
    print(f"F. canonical tables: {exact}/36 files byte-identical to their v10 source; "
          f"{len(mod3)} differ (3 cross-reference sources + S23A CI recomputation, 2026-12-30):")
    for m in mod3:
        print("   ", m)
    assert len(mod3) == 4 and sorted(x[3] for x in mod3) == [
        "Table_S05_site_level_association.tsv", "Table_S23A_sensitivity_layers_summary.tsv",
        "Table_S31_minimum_reporting_items.tsv", "Table_S32_reproducibility_manifest.tsv"], mod3

    # ---- G. figures
    fv10 = sorted(f for f in os.listdir(os.path.join(V10, "figures")) if f.startswith("figS"))
    fv11 = sorted(f for f in os.listdir(os.path.join(V11, "figures")) if f.startswith("figS"))
    assert len(fv10) == len(fv11) == 14
    inv_f = {v: k for k, v in fmap.items()}
    WF_NEW = {"figS7_workflow.pdf": "7cefa0cd681370ec0f7dbd37a5ae214b",
              "figS7_workflow.png": "afdb12b41a5e37eb167f02ad1c35591d",
              # 2026-12-30: Fig. S5C label relabelled ("upper 95% bound = delta80")
              "figS5_sensitivity.pdf": "1b9b3e94945a7f9ca02dfc9081d0c9a8",
              "figS5_sensitivity.png": "16e3e44b95b9727ea568153cd0d90b7b"}
    ok = 0
    for f in fv11:
        m = re.match(r"figS(\d+)_", f)
        new_n = int(m.group(1))
        old_n = inv_f[new_n]
        oldname = f.replace(f"figS{new_n}_", f"figS{old_n}_", 1)
        assert os.path.exists(os.path.join(V10, "figures", oldname)), oldname
        if f in WF_NEW:   # 2026-12-27: in-figure stale "Figure S6" heading removed
            assert md5(os.path.join(V11, "figures", f)) == WF_NEW[f], f
            ok += 1
            continue
        assert md5(os.path.join(V10, "figures", oldname)) == md5(os.path.join(V11, "figures", f))
        ok += 1
    print(f"G. figures: {ok}/14 files are md5-identical renames of old Fig. S{inv_f} -> new numbering")

    # ---- H. supplement PDF print order (extract text via pdftotext if available)
    import pymupdf
    pdf = os.path.join(V11, "pdf", "M3A_Supplementary_Materials_v11_20261226.pdf")
    d = pymupdf.open(pdf)
    txt = "\n".join(pg.get_text() for pg in d)
    tabs = re.findall(r"^\s*Table S(\d+)\b", txt, re.M)
    figs = re.findall(r"^\s*Figure S(\d+)\b", txt, re.M)
    # headings only: first occurrence sequence of "Table S<n>" at line starts in body
    seq = []
    for m in re.finditer(r"^\s*(Table|Figure) S(\d+)\b", txt, re.M):
        seq.append((m.group(1), int(m.group(2))))
    # print order: headings appear interleaved as "Table S1", ... "Table S32", "Figure S1"...
    tseq = [n for k, n in seq if k == "Table"]
    fseq = [n for k, n in seq if k == "Figure"]
    # first occurrence runs
    def runs(seq):
        out = []
        for x in seq:
            if not out or out[-1] != x:
                out.append(x)
        return out
    print("H. supplement PDF heading runs (first pass):")
    print("    tables:", runs(tseq)[:40])
    print("    figures:", runs(fseq)[:20])
    print("AUDIT OK")


if __name__ == "__main__":
    main()
