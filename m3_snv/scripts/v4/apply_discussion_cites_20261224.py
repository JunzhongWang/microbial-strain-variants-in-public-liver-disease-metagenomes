# Add three citation callouts in Discussion using existing references only (no new entries, no renumbering).
from pathlib import Path
MD = Path(__file__).resolve().parents[2] / 'docs/revision_v4/M3A_manuscript_v4_mSystems_20261224.md'
s = MD.read_text(encoding='utf-8')
reps = [
    ("depletes butyrate producers—the species",
     "depletes butyrate producers (10–13)—the species"),
    ("within-species variants add an independent layer of disease information.",
     "within-species variants add an independent layer of disease information (1–5)."),
    ("public-data reanalyses have so far treated implicitly,",
     "public-data reanalyses have so far treated implicitly (8, 9, 24, 25),"),
]
if all(b in s for _, b in reps):
    raise SystemExit('already applied')
for a, b in reps:
    assert s.count(a) == 1, (s.count(a), a)
    s = s.replace(a, b)
MD.write_text(s, encoding='utf-8')
print('applied', len(reps))
