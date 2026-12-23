# m3_snv — analysis code and derived data (release v3.0.1)

Companion repository for the manuscript **“A detectability boundary for microbial strain
variants in public liver disease metagenomes”** (submitted to *mSystems*, 2026).

Release: `v3.0.1` (2026-12-23). This release matches the numbers reported in the v3.0
manuscript (237 unique Qin subjects; 86 Loomba; 170 EPoS) and supersedes `v3.0.0`,
whose archived snapshot predated the final Data-availability, Table S17 and audit edits.

## What the study does

Using three public chronic liver disease metagenomes (Qin 2014, PRJEB6337; Loomba 2017,
PRJNA373901; EPoS 2023, PRJEB55534) we ask whether strain-level variant–disease
associations are recoverable from shallow public shotgun data. The repository contains
the analysis code, the derived tables and the number-audit checklist used to generate
every quantitative statement in the manuscript.

Raw sequencing reads are **not** redistributed here; they are public at the accessions
above.

## Layout

```
m3_snv/
  scripts/              analysis and figure/table-building scripts (Python 3.13; numpy/
                        pandas/scipy; R/GEMMA 0.98.5 for the site-level LMM)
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
  evidence/
    annotation_v15/, annotation_v16/   functional annotation of candidate loci
  docs/
    M3A_manuscript_v3_mSystems_20261223.md   manuscript source (Markdown)
    submission/tables/  Table S1–S17 as submitted (TSV)
    submission/Supplementary_Note_S1.md      Supplementary Note S1
    submission/01_Cover_Letter.md            Cover letter source
    figures/            main and supplementary figure files (PDF/PNG)
```

Three intermediate dosage matrices are omitted from the Git repository for size:
`results/v3_20261223/inputs/qin_targets_dosage_primary.tsv` (~55 MB),
`results/v3_20261223/inputs/qin32_targets_dosage_primary.tsv` (~152 MB) and
`results/qin_extra_20261222/qin_targets_dosage.tsv` (~141 MB). They are included in the
archived Zenodo release as three xz-compressed files in the same record
(`qin_targets_dosage_primary.tsv.xz`, `qin32_targets_dosage_primary.tsv.xz`,
`qin_targets_dosage.tsv.xz`) and can be regenerated with the scripts in `aws/`.

## Number audit

```bash
python3 m3_snv/scripts/check_numbers_v3.py      # expects 105 PASS / 0 FAIL
```

The audit recomputes key numbers from the result tables and JSON files and checks every
asserted statement in the manuscript, cover letter and Table S17.

Note: several scripts contain absolute path constants (`ROOT`, `/mnt/...`,
`/Users/...`) from our execution environment; edit `ROOT` at the top of a script before
rerunning outside this tree.

## Software

Python 3.13 (`numpy`, `pandas`, `scipy`, `matplotlib`, `reportlab`, `pymupdf`), GT-Pro
(genotyping), `fastp` (trimming), `GEMMA 0.98.5` (site-level LMM), `GTDB-Tk` (taxonomy).

## Data availability

- Qin 2014: NCBI SRA / ENA BioProject PRJEB6337
- Loomba 2017: NCBI SRA BioProject PRJNA373901
- EPoS: ENA BioProject PRJEB55534

## Archiving and citation

Archived release: https://doi.org/10.5281/zenodo.25568363
(concept DOI, resolves to the latest version; v3.0.1 = 10.5281/zenodo.25571177, v3.0.0 =
10.5281/zenodo.25568364). Code repository: https://github.com/JunzhongWang/microbial-strain-variants-in-public-liver-disease-metagenomes
(tag `v3.0.1`). Please cite the manuscript and the archived release.
