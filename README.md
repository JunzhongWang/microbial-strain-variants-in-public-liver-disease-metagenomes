# m3_snv — analysis code and derived data (release v11.0.2)

Companion repository for the manuscript **“A detectability boundary for microbial strain
variants in public liver disease metagenomes”** (submitted to *mSystems*, 2026).

Release: `v11.0.2` (2026-12-30; patch of `v11.0.1`). This release updates the archive from `v3.0.1` to the final
revised manuscript (v11): supplementary tables and figures are numbered in first-citation
order (Table S1–S32, Fig. S1–S7), the source scripts and derived outputs of the revision
analyses are included, and the manuscript, cover letter and Supplementary Materials PDF
are those submitted. Numbers reported in the manuscript are unchanged from v3.0.1; only
the supplementary numbering (and the revision edits/reanalyses recorded in the manuscript
and its Supplementary Note) differ.

Patch `v11.0.1` restores the manuscript title to its wording before the v8 title edit
("A detectability boundary for microbial strain variants in public liver disease
metagenomes"), aligns the GitHub tag cited in the manuscript, cover letter and Table S32
with this release, and adds the MIT `LICENSE` file. The 3× GT-Pro scope qualifiers in
the Abstract, Importance and Limitations are retained; no numerical value, result,
figure or table changed relative to `v11.0`.

Patch `v11.0.2` contains the post-submission editorial revision (Google review minor
revision, second-round proofing and language polish; 2026-12-30): the Importance
paragraph is rewritten (188 words; Abstract unchanged at 248 words), formula variables
are typeset with HTML sub/superscripts, Table S23A gains species-bootstrap 95% CIs
(B = 2,000; recomputed by `scripts/v11/recompute_s23a_rho_ci_20261230.py`), the Fig. S5C
diagonal label reads "upper 95% bound = δ80", the Fig. S7 readout reads
D_eff ≈ 4.3 L/p, Table S1 (EPoS mean depth) reads 7.40, and Table S10 header widths,
Table S32 C29 and the language were corrected. Texts of the revised manuscript, cover
letter and Supplementary Note are those in `docs/revision_v11`; the pre-revision v11
texts are frozen as a line-level delta in `docs/revision_v11/revision_delta_20261230.json`
(checked by the text gate). The tag cited in the manuscript, cover letter and Table S32
is `v11.0.2`; no analysis output or conclusion changed relative to `v11.0.1` (the only
new numerical values are the Table S23A confidence intervals).

## What the study does

Using three public chronic liver disease metagenomes (Qin 2014, PRJEB6337; Loomba 2017,
PRJNA373901; EPoS 2023, PRJEB55534) we ask whether strain-level variant–disease
associations are recoverable from shallow public shotgun data. The repository contains
the analysis code, the derived tables and the number-audit records used to generate
every quantitative statement in the manuscript.

Raw sequencing reads are **not** redistributed here; they are public at the accessions
above.

## Layout

```
m3_snv/
  scripts/              analysis and figure/document-building scripts (Python 3.13; numpy/
                        pandas/scipy; R/GEMMA 0.98.5 for the site-level LMM).
                        Revision scripts: scripts/v4, v5, v6, v7, v8, v9, v10, v11
  aws/                  cloud run scripts used for read processing and genotyping
  results/
    v3_20261223/        v3.0 canonical outputs (Qin 237-subject canonical set):
                        diag/ (callability, positive control, splits)
                        species/ (species-level permutation statistics, δ80 boundary,
                                  102438 calibration)
                        ec2/   (site-level LMM summary, sensitivity layers, matching)
                        severity/ (exploratory severity associations)
                        inputs/ (primary metadata and coverage tables)
                        number_audit_v3.tsv  (105/105 PASS)
    v16/                threshold, matching, equivalence and planning sensitivities
    v15_20261222/       canonical Qin species table copied into the v3 analysis
    qin_extra_20261222/ batch/positive-control/permutation extras
    epos_lmm_20261222/  EPoS site-level LMM results
    qin_v4/             Qin species-level block summary input (blocks_summary.tsv)
    v18_20261224/       v4 revision outputs: Loomba block diagnostics, read-share and
                        callability tests, cross-cohort shared-site dosage, coverage-gate,
                        matching and Monte-Carlo sensitivity layers
  evidence/
    annotation_v15/, annotation_v16/   functional annotation of candidate loci
  docs/
    revision_v11/       current submission package:
                        M3A_manuscript_v11_mSystems_20261226.{md,docx,pdf}
                        M3A_manuscript_v11_mSystems_20261226_line_numbers.docx
                        Cover_Letter_v11_mSystems_20261226.md
                        Supplementary_Note_S1_v11.md
                        pdf/  Cover Letter and Supplementary Materials PDF (124 pp.)
                        figures/            main + supplementary figures (PDF/PNG, 26 files)
                        tables/             working-name table sources (26 files)
                        tables_canonical/   printed-number canonical tables + Table_number_map.tsv
                        tables_canonical_archived/  archived full per-species Table S25 TSV
    revision_v10/       pre-renumbering baseline (used by scripts/v11/check_v11_text_gates.py)
    revision_v4/figures/  figure files referenced by the Table S32 command manifest
    submission/tables/  first-submission table source files (referenced in Table_number_map.tsv)
```

### Supplementary numbering (v11.0)

The printed supplementary tables and figures are numbered by first citation in the main
text (`Table S1`–`Table S32`, `Fig. S1`–`S7`). `docs/revision_v11/tables_canonical/Table_number_map.tsv`
is the single source of truth mapping each printed number to its canonical file, source
file, data-row count, MD5 and status (including the first-submission number where one
exists); it is also printed as the unnumbered final page of the Supplementary Materials
PDF. `Table S32` (reproducibility manifest) retains the executed command names and paths
as run during revision.

Three intermediate dosage matrices are omitted from the Git repository for size:
`results/v3_20261223/inputs/qin_targets_dosage_primary.tsv` (~55 MB),
`results/v3_20261223/inputs/qin32_targets_dosage_primary.tsv` (~152 MB) and
`results/qin_extra_20261222/qin_targets_dosage.tsv` (~141 MB). They are archived on Zenodo
as three xz-compressed files in the same record (`qin_targets_dosage_primary.tsv.xz`,
`qin32_targets_dosage_primary.tsv.xz`, `qin_targets_dosage.tsv.xz`) and can be regenerated
with the scripts in `aws/`.

## Verification

```bash
python3 m3_snv/scripts/v11/check_v11_text_gates.py   # expects V11 GATES PASSED
python3 m3_snv/scripts/v11/audit_citations_v11.py    # expects AUDIT OK
```

The v11 gates check the frozen v10 baseline, the first-citation ordering of every
supplementary reference, the canonical table set and number map, the figures, both DOCX
files and the three PDFs. `results/v3_20261223/number_audit_v3.tsv` records the 105/105
number audit of the first submission.

Note: several scripts contain absolute path constants (`ROOT`, `/mnt/...`,
`/Users/...`) from our execution environment; edit `ROOT` at the top of a script before
rerunning outside this tree.

## Software

Python 3.13 (`numpy`, `pandas`, `scipy`, `matplotlib`, `reportlab`, `pymupdf`, `lxml`),
GT-Pro (genotyping), `fastp` (trimming), `GEMMA 0.98.5` (site-level LMM), `GTDB-Tk`
(taxonomy).

## Data availability

- Qin 2014: NCBI SRA / ENA BioProject PRJEB6337
- Loomba 2017: NCBI SRA BioProject PRJNA373901
- EPoS: ENA BioProject PRJEB55534

## Archiving and citation

Archived releases: https://doi.org/10.5281/zenodo.25568363 (concept DOI, resolves to the
latest version on Zenodo; previous versions: v11.0 = 10.5281/zenodo.25653538,
v3.0.1 = 10.5281/zenodo.25571177, v3.0.0 = 10.5281/zenodo.25568364). Code repository:
https://github.com/JunzhongWang/microbial-strain-variants-in-public-liver-disease-metagenomes
(tag `v11.0.2`). Please cite the manuscript and the archived release.

The release is distributed under the MIT License (see `LICENSE`).
