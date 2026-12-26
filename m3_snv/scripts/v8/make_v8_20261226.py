#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Create docs/revision_v8 (text-only v8) from docs/revision_v7.

2026-12-26 (v8): apply the reviewer-response text corrections agreed with the
author (Package A items 1-5 + W1 scope qualifier) and the Package B AI-use
statement rewrite. No numbers, data, tables (except the appended S17 C41 row)
or figures change.
"""
import hashlib
import os
import re
import shutil
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
V7 = os.path.join(ROOT, "docs", "revision_v7")
V8 = os.path.join(ROOT, "docs", "revision_v8")

MAIN7 = "M3A_manuscript_v7_mSystems_20261226.md"
MAIN8 = "M3A_manuscript_v8_mSystems_20261226.md"
COVER7 = "Cover_Letter_v7_mSystems_20261226.md"
COVER8 = "Cover_Letter_v8_mSystems_20261226.md"
NOTE7 = "Supplementary_Note_S1_v7.md"
NOTE8 = "Supplementary_Note_S1_v8.md"


def md5(path):
    return hashlib.md5(open(path, "rb").read()).hexdigest()


def rep(text, old, new, n, label):
    c = text.count(old)
    if c != n:
        sys.exit(f"REPLACE COUNT MISMATCH [{label}]: got {c}, expected {n}; old={old[:90]!r}")
    return text.replace(old, new)


def main():
    if os.path.exists(V8):
        sys.exit("docs/revision_v8 already exists; refusing to overwrite")
    os.makedirs(V8)
    for d in ("figures", "tables"):
        shutil.copytree(os.path.join(V7, d), os.path.join(V8, d))
    shutil.copyfile(os.path.join(V7, NOTE7), os.path.join(V8, NOTE8))

    # ---------------- main text ----------------
    t7 = open(os.path.join(V7, MAIN7), encoding="utf-8").read()
    t = t7

    # (E1) title: scope qualifier (W1)
    t = rep(
        t,
        "**A detectability boundary for microbial strain variants in public liver disease metagenomes**",
        "**A detectability boundary for 3×-called microbial strain variants in public liver disease metagenomes**",
        1, "E1 title",
    )
    # (E2) Abstract: delta80 scope qualifier
    t = rep(
        t,
        "the 80%-power boundary δ80 for a coherent, sign-consistent shift ranged from 0.032 to 0.416 (median 0.10)",
        "the 80%-power boundary δ80 for a coherent, sign-consistent shift (GT-Pro, 3× calls) ranged from 0.032 to 0.416 (median 0.10)",
        1, "E2 abstract delta80 scope",
    )
    # (E3) Abstract: expand CI at first use
    t = rep(
        t,
        "meta-analysis 0.97, 95% CI 0.94–0.99",
        "meta-analysis 0.97, 95% confidence interval 0.94–0.99",
        1, "E3 abstract CI",
    )
    # (E4-E6) Abstract trims to stay within the 250-word limit
    t = rep(t, "may not permit reliable genotype calling", "may not permit reliable calling", 1, "E4 trim reliable")
    t = rep(t, "and few species entered testing.", "and few species were testable.", 1, "E5 trim entered testing")
    t = rep(
        t,
        "At these depths (4.8–7.4 Gb), detectability limits strain-level inference.",
        "At 4.8–7.4 Gb, detectability limits strain-level inference.",
        1, "E6 trim these depths",
    )
    # (E7) Importance: 3x GT-Pro scope on the Poisson bound
    t = rep(
        t,
        "gives the depth for 80% callable samples.",
        "gives the depth for 80% callable samples under 3× GT-Pro calls.",
        1, "E7 importance scope",
    )
    # (E8) Introduction: one primary-flagged run per sample code
    t = rep(
        t,
        "we analyze one primary run per subject (237 unique subjects) as the main dataset",
        "we analyze the primary-flagged run for each sample code (237 unique subjects) as the main dataset",
        1, "E8 intro primary-flagged",
    )
    # (E9) Results: cohort description
    t = rep(
        t,
        "(123 cirrhosis, 114 controls; one primary run per sample code; mean 4.78 Gb per subject)",
        "(123 cirrhosis, 114 controls; the primary-flagged run per sample code; mean 4.78 Gb per subject)",
        1, "E9 results primary-flagged",
    )
    # (E10-E12) exponents: replace the three literal LaTeX residues globally
    assert t.count("e^{−λ_is}") == 1, "e^{-lambda_is} count"
    assert t.count("e^{−λ}") == 2, "e^{-lambda} count"
    assert t.count("e^{") == 3, "unexpected other e^{ token"
    t = t.replace("e^{−λ_is}", "e<sup>−λ_is</sup>")
    t = t.replace("e^{−λ}", "e<sup>−λ</sup>")
    assert "e^{" not in t
    # (E13) Results: expand AUC at first body use
    t = rep(
        t,
        "run accession alone classifies outcome with AUC 0.953, so no covariate adjustment is identifiable",
        "run accession alone classifies outcome with an area under the receiver operating characteristic curve (AUC) of 0.953, so no covariate adjustment is identifiable",
        1, "E13 AUC first use",
    )
    # (E14) Results: expand LD at first body use
    t = rep(
        t,
        "consistent with LD or small-sample structure (Table S32)",
        "consistent with linkage disequilibrium (LD) or small-sample structure (Table S32)",
        1, "E14 LD first use",
    )
    # (E15) Discussion limitations: caller scope sentence
    t = rep(
        t,
        "Beyond these, no orthogonal variant caller was compared, the read-share proxy rests on a single profiler,",
        "Beyond these, no orthogonal variant caller was compared, so δ80 and D_eff are anchored to the 3× GT-Pro calling pipeline and would shift with another caller; the read-share proxy rests on a single profiler,",
        1, "E15 limitations caller scope",
    )
    # (E16) Methods: replace the erroneous primary-run rule with the deposited flag
    t = rep(
        t,
        "For each code we retained one run (a primary-run flag, priority: the run with the largest number of called sites; deterministic on sample code), giving 237 unique subjects (123 cirrhosis, 114 controls).",
        "Of the 308 runs with genotype calls, 237 carried the primary flag in the deposited sample metadata, one per sample code; we retained those runs, giving 237 unique subjects (123 cirrhosis, 114 controls).",
        1, "E16 primary flag rule",
    )
    # (E17) Methods: describe the 308-run sensitivity set explicitly (237 + 71)
    t = rep(
        t,
        "uses the 308 of the 314 deposited runs that have genotype calls in the dosage matrix; six additional libraries of already-represented subjects lacked calls.",
        "uses the 308 of the 314 deposited runs that have genotype calls in the dosage matrix (the 237 primary runs plus 71 non-primary replicate libraries); six additional libraries of already-represented subjects lacked calls.",
        1, "E17 sensitivity set 237+71",
    )
    # (E18) Methods: correct "three largest blocks" against Table S22
    t = rep(
        t,
        "Three sensitivity analyses used the three largest blocks (103681, 102506, 102321):",
        "Three sensitivity analyses used the two largest blocks (102506, 102321) and the block with an excess of *P* < 0.05 sites (103681):",
        1, "E18 three largest blocks",
    )
    # (E19) Declarations: AI-use statement
    t = rep(
        t,
        "**Use of artificial intelligence.** The authors used an artificial intelligence (AI)-based language tool to improve the clarity and readability of the manuscript text. No data were generated, no analyses were performed, and no scientific interpretations or conclusions were produced with AI assistance. The authors reviewed and edited all AI-assisted text and take full responsibility for the content of the manuscript.",
        "**Use of artificial intelligence.** Artificial intelligence (AI)-based tools were used during this work to assist with drafting and debugging analysis code, to help draft and edit the manuscript, and for exploratory checks of the statistical analyses. Study design, analysis specifications, final analyses, verification of all reported results, and scientific interpretation were carried out and confirmed by the authors, and every reported result was reproduced by the authors from the deposited code and data. AI tools did not generate data, are not authors, and had no role in the final scientific conclusions. The authors reviewed and edited all AI-assisted material and take full responsibility for the content of the manuscript.",
        1, "E19 AI statement",
    )

    open(os.path.join(V8, MAIN8), "w", encoding="utf-8", newline="").write(t)

    # word counts (same definition as v7: strip tags and markdown asterisks)
    a = t.find("## Abstract")
    b = t.find("**Importance**")
    c = t.find("**Keywords**")
    ab = re.sub(r"<[^>]+>|\*", "", t[a + len("## Abstract"):b]).strip()
    imp = re.sub(r"<[^>]+>|\*", "", t[b + len("**Importance**"):c]).strip()
    naw, niw = len(ab.split()), len(imp.split())
    print("v8 word counts: Abstract", naw, "| Importance", niw)
    if naw > 250 or niw > 150:
        sys.exit(f"word limit exceeded: abstract {naw} (<=250), importance {niw} (<=150)")

    # tag balance / counts vs v7 (3 new <sup> tags for the e^ exps; nothing else)
    for tag in ("sup", "sub"):
        assert t.count(f"<{tag}>") == t.count(f"</{tag}>"), tag
    assert t.count("<sup>") == t7.count("<sup>") + 3, (t.count("<sup>"), t7.count("<sup>"))
    assert t.count("<sub>") == t7.count("<sub>"), (t.count("<sub>"), t7.count("<sub>"))

    # ---------------- Cover Letter ----------------
    c7 = open(os.path.join(V7, COVER7), encoding="utf-8").read()
    c = c7
    c = rep(
        c,
        '"A detectability boundary for microbial strain variants in public liver disease metagenomes,"',
        '"A detectability boundary for 3×-called microbial strain variants in public liver disease metagenomes,"',
        1, "C1 cover title",
    )
    c = rep(
        c,
        "and the same pattern without kinship or in a per-SNP complete-case Wald test (526, 1,332 and 733 sites at *P* < 0.05 in blocks 103681, 102506 and 102321, against 629, 1,288 and 799 at baseline).",
        "and the same pattern under two further sensitivity analyses in blocks 103681, 102506 and 102321: a linear model without kinship left 633, 1,235 and 735 sites at *P* < 0.05, and a per-SNP complete-case Wald test deleting samples with a missing genotype left 526, 1,332 and 733 sites (baseline 629, 1,288 and 799).",
        1, "C2 cover Loomba split",
    )
    c = rep(
        c,
        "The revised Abstract is 249 words and the Importance is 142 words.",
        f"The revised Abstract is {naw} words and the Importance is {niw} words.",
        1, "C3 cover word counts",
    )
    open(os.path.join(V8, COVER8), "w", encoding="utf-8", newline="").write(c)

    # ---------------- S17: append C41 ----------------
    s17p = os.path.join(V8, "tables", "Table_S17_reproducibility_v4.tsv")
    s = open(s17p, encoding="utf-8", newline="").read()
    assert s.endswith("\n")
    assert "C41 v8" not in s
    cols = [
        "Command manifest",
        "C41 v8 text corrections (blocks, primary-run rule, superscript residues, 3x-calling scope, abbreviations, AI statement); no reanalysis",
        "scripts/v8/make_v8_20261226.py ; scripts/v8/build_canonical_tables_v8.py ; scripts/v8/check_v8_text_gates.py ; scripts/build_manuscript_docx.py ; scripts/add_line_numbers_footer.py ; scripts/build_submission_pdf.py ; scripts/build_cover_letter_pdf.py ; scripts/v4/build_supplementary_pdf_v4.py",
        (
            "Text-only revision: no reanalysis, no figure or table-value change. Main text: Methods block sentence corrected to "
            "the two largest blocks (102506, 102321) plus the block with an excess of nominally significant sites (103681), "
            "matching Table S22, where 103681 is seventh largest (6,116 sites); primary-run rule corrected to the primary flag "
            "in deposited sample metadata (237 of 308 genotyped runs, one per sample code; the 308-run sensitivity set is "
            "237 primary plus 71 non-primary replicate libraries); three literal LaTeX exponent residues in Results and Methods "
            "converted to true superscript markup; title, Abstract, Importance and the limitations paragraph now state that "
            "delta80 and D_eff are anchored to 3x-called GT-Pro genotypes; first-use expansions added for CI (Abstract), AUC "
            "and LD. Cover Letter: Loomba sensitivity sentence split into no-kinship (633/1,235/735 sites) and complete-case "
            "Wald (526/1,332/733 sites) results, both against baseline (629/1,288/799); quoted title and word counts updated. "
            "AI-use statement rewritten to disclose AI assistance with code and text. Rebuilt main DOCX, line-numbered DOCX, "
            "submission PDF, Cover Letter PDF and Supplementary PDF. Figures, Table S16 and all other tables unchanged."
        ),
    ]
    assert all("\t" not in x and "\n" not in x for x in cols)
    assert all(("<" not in x and ">" not in x) for x in cols), "S17 cell must not contain angle brackets"
    s = s + "\t".join(cols) + "\n"
    open(s17p, "w", encoding="utf-8", newline="").write(s)

    # sanity: only expected files changed vs v7 copies
    print("v8 main md5:", md5(os.path.join(V8, MAIN8)))
    print("v8 cover md5:", md5(os.path.join(V8, COVER8)))
    print("v8 note md5 :", md5(os.path.join(V8, NOTE8)), "(v7:", md5(os.path.join(V7, NOTE7)) + ")")
    print("v8 S17 md5  :", md5(s17p))
    print("v8 figures identical to v7:", all(
        md5(os.path.join(V8, "figures", f)) == md5(os.path.join(V7, "figures", f))
        for f in os.listdir(os.path.join(V8, "figures"))
    ))


if __name__ == "__main__":
    main()
