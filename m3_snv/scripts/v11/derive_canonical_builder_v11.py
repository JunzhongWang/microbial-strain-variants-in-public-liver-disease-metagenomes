#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Derive scripts/v11/build_canonical_tables_v11.py from the v10 builder.

Uses the frozen map scripts/v11/renumber_map_20261226.tsv only to rewrite
supplement labels and canonical file names; all table-copy logic is unchanged.
"""
import os
import re

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
SRC = os.path.join(ROOT, "scripts", "v10", "build_canonical_tables_v10.py")
DST = os.path.join(HERE, "build_canonical_tables_v11.py")
MAP = os.path.join(HERE, "renumber_map_20261226.tsv")


def main():
    tmap = {}
    for ln in open(MAP, encoding="utf-8").read().rstrip("\n").split("\n")[1:]:
        k, _, _, on, nn = ln.split("\t")[:5]
        if k == "table":
            tmap[int(on)] = int(nn)
    s = open(SRC, encoding="utf-8").read()
    s = s.replace("revision_v10", "revision_v11")

    def new_label(lab):
        m = re.fullmatch(r"S(\d+)([A-C]?)", lab)
        assert m, lab
        return "S%d%s" % (tmap[int(m.group(1))], m.group(2))

    def new_canon(name):
        m = re.fullmatch(r"Table_S(\d{2})([A-C]?)_(.+)", name)
        assert m, name
        return "Table_S%02d%s_%s" % (tmap[int(m.group(1))], m.group(2), m.group(3))

    # MAP / S3_SPLIT tuples: rewrite label (1st) and canonical name (2nd)
    out = []
    n = 0
    for line in s.split("\n"):
        m = re.match(r'^(\s*\()"(S\d+[A-C]?)"(,\s*)"(Table_S[^"]+)"(.*)$', line)
        if m:
            line = '%s"%s"%s"%s"%s' % (m.group(1), new_label(m.group(2)), m.group(3),
                                        new_canon(m.group(4)), m.group(5))
            n += 1
        out.append(line)
    s = "\n".join(out)
    print("rewritten tuples:", n)
    assert n == 37, n   # 34 MAP rows (S11A/S11B split, S13 archived row) + 3 S3 panel rows

    s = s.replace('ARCHIVED = {"Table_S13_shrinkage_per_species_archived.tsv"}',
                  'ARCHIVED = {"%s"}' % new_canon("Table_S13_shrinkage_per_species_archived.tsv"))
    s = s.replace('if canon == "Table_S16_minimum_reporting_items.tsv":',
                  'if canon == "%s":' % new_canon("Table_S16_minimum_reporting_items.tsv"))
    s = s.replace('r["canonical_file"] != "Table_S03_cross_cohort_replication.xlsx"',
                  'r["canonical_file"] != "%s"' % new_canon("Table_S03_cross_cohort_replication.xlsx"))
    s = s.replace(
        '"archived TSV only (cited in main text as archived Table S13 TSV)"',
        '"archived TSV only (cited in main text as archived %s TSV)"' % ("Table " + new_label("S13")))
    assert "Table_S16_minimum_reporting_items" not in s
    assert "Table_S03_cross_cohort_replication" not in s
    assert "Table_S13_shrinkage_per_species_archived" not in s
    open(DST, "w", encoding="utf-8").write(s)
    print("written", DST)


if __name__ == "__main__":
    main()
