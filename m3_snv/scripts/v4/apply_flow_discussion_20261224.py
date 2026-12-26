#!/usr/bin/env python3
"""Apply the 2026-12-24 Results-flow and Discussion rewrite to the v4 mSystems manuscript.

- Results: roadmap, paragraph bridges, one block reorder (abundance-level positive
  control moved next to the other technical controls), candidate annotation/LD
  consolidated with the section on 102057, subsection headings aligned.
- Discussion: rewrite in 8 paragraphs (core finding -> increment -> theory ->
  *F. prausnitzii* and boundaries -> limitations x2 -> outlook -> summary).

No numeric result is introduced or changed; all statements are drawn from the
existing manuscript and tables. Idempotence guard: refuses to run twice.
"""
from __future__ import annotations

import re
import shutil
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
MD = ROOT / "docs" / "revision_v4" / "M3A_manuscript_v4_mSystems_20261224.md"
BAK = MD.with_name(MD.name + ".bak_flow_20261224")

# ---------------------------------------------------------------------------
# New Discussion (8 paragraphs)
# ---------------------------------------------------------------------------

DISCUSSION = [
    "Across three public cohorts at 4.8–7.4 Gb per sample, strain-level variant–disease association in chronic liver disease is limited first by measurement, not by statistical power. Whether a variant site can be called is governed by species abundance: in Qin, a tenfold read-share difference moves calling odds about 45-fold, whereas case status at comparable abundance shifts them only slightly (median odds ratio 0.96), a residual equivalent to a 2–6% lower read share that replicates in EPoS and cannot be separated from run-level structure. Because liver disease shifts the abundance of the very taxa invoked in dysbiosis—cirrhosis, for one, enriches low-abundance oral opportunists and depletes butyrate producers—the species of greatest interest fall below the callable floor. Across 220,281 tested sites no single variant passed Bonferroni correction; at the species level a nominal excess appeared in two cohorts without cross-cohort rank concordance, and the single Qin species that passed multiplicity correction (102057) did not replicate in EPoS and lost support under shrinkage and stricter coverage gates. The informative result is therefore not a negative association but a detectability boundary: most strain–disease hypotheses these data can pose are unmeasurable, and those they can measure exclude coherent shifts above a species-specific δ80.",

    "Existing work supplies both the motivation and the warning. Strain-resolved tools (2–5) and microbiome phenome-wide association studies (1) treat within-species variants as the next layer of disease information, and single-species analyses have reported cirrhosis-associated SNP patterns in *F. prausnitzii* (7). Shallow-shotgun studies showed that sequencing depth erodes information content (8, 9), and multi-cohort work has identified batch effects and limited portability as dominant obstacles to microbiome association (24, 25). What those literatures did not supply is a quantitative rule connecting depth and abundance to the smallest effect a study can detect, or a direct test of whether disease status itself changes what can be called. Our contribution is that rule and its calibration. The callability bound reduces to D_eff ≈ 4.3·L/p for 80% callable samples, but observed callability falls to 0.33–0.50 of the Poisson prediction at high abundance, so realized effective depth is 1.4–1.6× below host-filtered bases; conversely, δ80 ≈ c/√P, with P the number of matched pairs, means that pair number buys sensitivity only as a square root, whereas depth enters λ = D_eff·p/L directly and the probability of ≥3× coverage roughly as λ³/6 at low coverage. This shifts the question from whether a strain–disease association exists to the depth, abundance and pair count at which it becomes answerable—a planning problem that public-data reanalyses have so far treated implicitly, and one that the reporting checklist in Table S16 makes operational.",

    "Three theoretical consequences follow. First, the observation model of strain-level epidemiology needs a coverage term: the measured quantity is not the true allele-frequency difference but its realization conditional on a site clearing the calling threshold, and that probability is a steep function of D_eff·p/L. Second, because callability rises with abundance, any disease that shifts abundance also shifts which taxa are measurable; taxa depleted in disease, or enriched from a low baseline, are the least observable, so abundance-driven designs systematically under-sample the ecological changes they seek to explain. Third, absence of association at these depths is informative only as an exclusion above δ80; below that boundary the data are silent. Our equivalence analysis converts the usual null into that statement. This view conflicts with the implicit premise that once species-level dysbiosis is established, within-species variants add an independent layer of disease information. Our abundance-level positive control recovers the canonical cirrhosis signature, so the species-level signal is present as expected—but the same abundance distribution that carries that signal also sets the measurement floor, and the two layers are not independent at 4–8 Gb. The boundary is also statistical: alternative matching schemes changed the membership of the nominal set, and hierarchical shrinkage left no species with a credible interval excluding zero. The results do not falsify the theory that strain-level selection contributes to liver disease; they define the measurement regime in which that theory is testable and locate most current public data outside it.",

    "*Faecalibacterium prausnitzii* illustrates the same boundary. Chen et al. (7) reported that among 136 strains it was the only species with cirrhosis-associated SNP patterns; in Qin both *F. prausnitzii* A and B were nominal, so we do not contradict that observation. Neither passed cohort-level multiplicity correction, and neither was nominally significant in the independent cohorts where testable. More generally, a within-cohort difference that passes a nominal threshold is compatible with cohort-specific technical or population structure unless it survives abundance matching, permutation calibration and replication. Nychas et al. (24) found that even after pipeline unification and technical matching, species- and pathway-based NAFLD classifiers retained a cross-study portability of only 0–0.412, whereas in silico metabolic outputs restored it; Olenik et al. (25) review how validation that separates biological signal from batch effects, and how sampling and replication choices, set the limits of inference in microbiome association models. The near-zero cross-cohort permutation correlations and LD-thinned site concordance we observe extend that caution to the strain layer. The signed δ draws a further boundary: it measures allele-frequency differentiation at shared sites, so strain replacement can cancel, and top-site linkage disequilibrium is equally consistent with a few haplotypes or coverage-linked dosage correlation, which short reads cannot separate.",

    "Several limits qualify the boundary rather than remove it. Qin sample identifiers and run accessions encode outcome almost perfectly (AUC 0.953), no library metadata exist, and 77 additional libraries from already-represented subjects were excluded from the main analysis; replicate-level and batch structure therefore cannot be fully separated from biology. Such structure inflates the permutation null, which widens δ80 and makes the exclusions conservative, and it may contribute to the small case–callability residual at comparable abundance (median OR 0.92 in the 32 testable block species; meta-analysis 0.89, 95% CI 0.86–0.93; equivalent to 2–6% lower read share). That residual replicates in EPoS (0.973, 95% CI 0.950–0.996), and a count-level simulation imposing it left the permutation null calibrated (type I error 0.049 at α = 0.05). Loomba's 20–36 matched pairs make non-replication there a statement about power, not falsity; its primary site-level design retained three blocks. Phenotypes are dichotomized; age, sex and BMI existed only in Qin, where covariate-stratified permutation was unchanged; and severity analyses used all cases without matching or coverage adjustment, with no species surviving BH correction across the 32 tested species (smallest q = 0.19 for Child–Pugh B/C − A; MELD minimum q = 0.81; Table S14).",

    "The 3× coverage and 0.2 alternate-dosage thresholds are permissive. The candidate 102057 does not survive a ≥5× species-coverage gate (8 pairs, *P* = 0.051; at ≥10× it is untestable, and δ80 at 8 pairs is about 0.19), so its apparent support depends on permissive calls rather than on a replicated effect. Its intermediate-dosage fraction stays at 16.3–17.8% across coverage bins, including 17.8% at ≥10× coverage, pointing to mixed strains, paralogous or cross-mapped reads, or an imperfect reference rather than low-depth error alone; no orthogonal caller was compared. The read-share proxy comes from GT-Pro and no second profiler was used. The fixed-λ Poisson model leaves about half the variance in callable fraction unexplained (R² = 0.52) and is overdispersed in the low-abundance tail, where observed callability stays at a floor while the prediction approaches zero (Table S28). δ80 assumes one coherent shift of equal sign and size and is mildly optimistic—the Monte Carlo boundary reaches 1.26× the analytic value, rejection at the analytic boundary is about 0.67 rather than 0.80, and power falls below 0.55 in 50 of 303 species (16.5%)—while the meta-analytic I² rests on k = 2 for most species (22, 23). Top-site annotations are computational and unvalidated, and the planning curve δ80 ≈ c/√P was calibrated in one abundant species per cohort and extrapolated.",

    "These limits define an agenda rather than a verdict: progress requires cohorts designed for strain-level inference—depth matched to the species of interest, prospective library and batch metadata, and paired host measurements—and statistics that separate strain replacement from allele-frequency shift. Public data at 4–8 Gb remain useful inside the callability boundary defined here, but for most strain–disease questions their contribution is to establish what cannot yet be asked.",

    "In sum, this three-cohort audit shows that the limiting factor for strain-level variant–disease association in public liver-disease metagenomes is measurement, not sample size: abundance determines what can be called, disease shifts abundance, and cohort structure determines what replicates. Within that boundary no variant or species passed replication, only coherent shifts above species-specific bounds can be excluded, and the single multiplicity-level candidate remains a hypothesis. The detectability floor is a property of current data and design, and it can be raised—or respected—through the depth, abundance matching and reporting choices this study makes explicit.",
]

# ---------------------------------------------------------------------------
# Results replacements (old -> new), exact substrings asserted once
# ---------------------------------------------------------------------------

ROADMAP = (
    "The analysis follows the constraint from measurement to inference. We first quantify the callable "
    "space that sequencing depth and species abundance allow, then test for disease association at the "
    "site and species level, and finally ask whether any nominal signal survives technical controls "
    "and analytic alternatives—and what the resulting detectability boundary excludes or demands of "
    "future designs."
)

REPLACE = []

# R1: Results heading + roadmap + first sentence of section 1
REPLACE.append((
    "## Results\n\n### Abundance governs the callable space\n\nWe assembled three cohorts (Table 1). The Chinese cirrhosis cohort (10) comprises",
    "## Results\n\n### Abundance governs the callable space\n\n" + ROADMAP +
    "\n\nWe assembled three cohorts (Table 1). The Chinese cirrhosis cohort (10) comprises",
))

# R2: end of section 1 -> start of section 2
REPLACE.append((
    "so the residual neither inflates nor deflates the test.",
    "so the residual neither inflates nor deflates the test. Abundance thus sets both what can be genotyped and how precisely it can be tested; against that background we asked whether any individual site carries a disease association within the resulting callable set.",
))
REPLACE.append((
    "### No site passes Bonferroni correction\n\nWe fitted per-site linear mixed models (LMMs) within species blocks using GEMMA (18), with block-level kinship",
    "### No site passes Bonferroni correction\n\nWithin the breadth-stratified species blocks that survived these gates, we fitted per-site linear mixed models (LMMs) using GEMMA (18), with block-level kinship",
))

# R3: end of section 2 -> section 3 heading and opening
REPLACE.append((
    "Across the three cohorts, 220,281 sites entered site-level testing and none was significant (Fig. S1).\n\n### The species-level excess recurs but does not replicate\n\nBecause per-site models spend most of the power on individual sites, we next aggregated to the species level. The species statistic T uses, per site, only genotyped samples (Materials and Methods)",
    "Across the three cohorts, 220,281 sites entered site-level testing and none was significant (Fig. S1). No single site therefore reached multiplicity-level association in any cohort; because sparse calls spread information thinly across sites, we next asked whether aggregating sites within a species recovers a signal that per-site models dilute.\n\n### Species-level excess appears in two cohorts without replication\n\nThe species statistic T uses, per site, only genotyped samples (Materials and Methods)",
))

# R4: end of section 3 -> section 4 start
REPLACE.append((
    "rather than a reproducible disease association.",
    "rather than a reproducible disease association. We therefore asked whether the Qin excess could be generated by technical artifacts.",
))

# R5a: (below) -> (next) for the abundance-level positive control that is moved up
REPLACE.append((
    "and an abundance-level positive control showed that the cohort carries a conventional disease signal (below).",
    "and an abundance-level positive control showed that the cohort carries a conventional disease signal (next).",
))

# R6: end of section 4 -> section 5 heading and opening
REPLACE.append((
    "main text and figures.",
    "main text and figures. With the nominal excess intact under these controls, we asked how large a strain-level shift these cohorts could detect at all, and whether any observed shift approached that limit.",
))
REPLACE.append((
    "### Effect sizes, meta-analysis and candidate loci\n\nAggregating within species, we asked how large a strain-level shift these cohorts could have detected, and whether any observed shift approached that boundary.\n\nFor every species tested we defined",
    "### Effect sizes, meta-analysis and cross-cohort concordance\n\nFor every species tested we defined",
))

# R7: section 6 opening
REPLACE.append((
    "We next asked whether any single analytic choice drives these results.",
    "Because each of these quantities depends on thresholds, filters and matching choices, we next asked whether any single analytic choice drives the results.",
))

# R8: section 7 opening
REPLACE.append((
    "The same boundary reads in two directions: as an exclusion bound for what these data rule out, and as a planning rule for what would be needed to rule it out.",
    "Beyond these analytic choices, the detectability boundary itself reads in two directions: as an exclusion bound for what these data rule out at a given depth and pair count, and as a planning rule for what would be needed to rule out a shift of interest.",
))

# R9: merge candidate annotation/LD (moved from section 5) with taxonomy + status of 102057
TAXONOMY_NEW = (
    "**Taxonomy and top-site structure.** The 73 species testable in ≥2 cohorts were dominated by "
    "Firmicutes_A (49) and Bacteroidota (16), with 19 of 73 butyrate producers; Veillonella, Klebsiella, "
    "Lactobacillus and Enterococcus were absent, whereas three Streptococcus species (S. salivarius, "
    "S. thermophilus and GCF_001813525.1) were present (Table S15). Species 102057 maps to *Oscillibacter* "
    "(GCA_001916835.1). For this species, the ten strongest site-level signals were placed on the predicted "
    "genes of the GT-Pro reference genomes; these signals come from exploratory matched-pair t tests on "
    "dosage (per site ≥5 genotyped pairs; 5–13 pairs for the ten sites), not from the site-level LMMs used "
    "for genome-wide testing (Table S9). Seven sites were synonymous, two missense and one intergenic "
    "(8 bp upstream of a gene); no nonsense change was found (Tables S8 and S9). Homology assigned the "
    "leading sites to scpB (condensin complex subunit, K06024; 88.8% identity), selB "
    "(selenocysteine-specific elongation factor, K03833; 97.3%) and recG (ATP-dependent DNA helicase, "
    "K03655; 90.0%). Two missense changes, G230S and L127F, lie in the selB coding sequence, and synonymous "
    "sites include I101I/I102I (scpB) and I144I (recG). The direction of effect was mixed and no top variant "
    "was functionally validated. Because these sites rest on 5–13 pairs and the species did not replicate, "
    "we do not interpret them functionally. Dosage linkage disequilibrium (LD) among the top sites was "
    "computed directly (Table S21): in 101378, seven of eight sites lay on one contig in two clusters "
    "(five spanning 27 bp; two 6 bp apart) and all 21 same-contig pairs had |r| = 0.62–1.00 (median 0.995); "
    "in 103694 the eight sites sat on two contigs with median same-contig |r| = 0.30 and one pair 6 bp apart "
    "at r = 1.00; in 102580 the eight sites were spread over five contigs (maximum |r| = 0.34 across contigs "
    "and 0.21 within a contig); and in 102057 the ten candidate sites lay on five contigs, with one pair "
    "3 bp apart at r = 0.996 and three pairs at |r| ≥ 0.8, two of them across contigs. Top-site signals "
    "therefore either cluster on a few haplotypes or reflect coverage-linked dosage correlation, and short "
    "reads cannot separate true co-inheritance from shared abundance effects."
)

STATUS_NEW = (
    "**Status of 102057.** We report 102057 as the only Qin species passing multiplicity correction. It "
    "had 17 of 12,831 testable sites (those genotyped in ≥5 matched pairs) at *P* < 10⁻³ (12.8 expected; "
    "Table S9). It remained significant after multiplicity correction in Qin and in all four robustness "
    "layers, but not under the stricter species-coverage gates (≥5×: 8 pairs, *P* = 0.051; ≥10×: 1 pair, "
    "untestable; Table S26), where the loss of pairs also reduces power (δ80 rises from 0.063 to about "
    "0.19). It did not replicate in EPoS (*P* = 0.313) and was not supported by the meta-analysis "
    "(*P* = 0.93). After shrinkage its credible interval included zero. Its fraction of intermediate-dosage "
    "calls (0.2 < dosage < 0.8) did not fall with depth (16.6% at <5×, 16.3% at 5–10× and 17.8% at ≥10×, "
    "the last in only five samples), whereas that of 102438 fell from 10.8% to 1.3% (Table S27); intermediate "
    "dosages that persist at high coverage point to mixed strains, paralogous or cross-mapping reads, or an "
    "imperfect reference genome rather than low-depth error alone. We therefore retain 102057 only as a "
    "hypothesis for independent cohorts, and Table S16 collects these quantities into a minimum reporting "
    "checklist for strain-level case–control claims."
)


def wc(s: str) -> int:
    return len(re.findall(r"[A-Za-z0-9][A-Za-z0-9'’\-\.]*", s))


def main() -> None:
    text = MD.read_text(encoding="utf-8")
    if "## Discussion\n\nAcross three public cohorts at 4.8–7.4 Gb per sample, strain-level" in text:
        sys.exit("Already applied (idempotence guard): Discussion opening found.")

    orig = text
    for old, new in REPLACE:
        n = text.count(old)
        if n != 1:
            sys.exit(f"Replacement anchor count {n} != 1 for: {old[:90]!r}")
        text = text.replace(old, new)

    blocks = text.split("\n\n")

    def find(prefix: str, start: int = 0) -> int:
        hits = [i for i, b in enumerate(blocks) if i >= start and b.startswith(prefix)]
        if len(hits) != 1:
            sys.exit(f"Block anchor {prefix[:70]!r} found {len(hits)} times")
        return hits[0]

    # Move the abundance-level positive control paragraph next to the other controls.
    i_pos = find("**Abundance-level positive control.**")
    pos_block = blocks.pop(i_pos)
    i_after = find("Four controls assessed whether technical artifacts could explain the Qin enrichment.")
    blocks.insert(i_after + 1, pos_block)

    # Remove candidate annotation/LD paragraph from section 5 (content re-used in section 7).
    i_ann = find("For Qin species 102057, the ten strongest site-level signals were placed")
    ann_block = blocks.pop(i_ann)
    for must in ("In 101378, seven of eight sites", "3 bp apart at r = 0.996"):
        if must not in ann_block:
            sys.exit("Annotation block lost expected content")

    # Replace the old taxonomy block by the merged taxonomy/top-site + status paragraphs.
    i_tax = find("**Taxonomy and the candidate locus 102057.**")
    blocks[i_tax:i_tax + 1] = [TAXONOMY_NEW, STATUS_NEW]

    # Replace the Discussion body.
    i_d = blocks.index("## Discussion")
    i_m = blocks.index("## Materials and Methods")
    assert i_d < i_m
    blocks[i_d + 1:i_m] = DISCUSSION

    new_text = "\n\n".join(blocks)
    if not new_text.endswith("\n"):
        new_text += "\n"

    # Structural checks
    assert new_text.count("## Discussion") == 1
    assert new_text.count("### Species-level excess appears in two cohorts without replication") == 1
    assert new_text.count("### Effect sizes, meta-analysis and cross-cohort concordance") == 1
    # Token preservation: these must remain present after the rewrite
    for tok in [
        "220,281", "45-fold", "102057", "0.051", "0.19", "0.81", "0.19 for Child–Pugh",
        "1.26×", "16.5%", "1.4–1.6×", "0.33–0.50", "0.67", "17.8%", "0.953",
        "0.89, 95% CI 0.86–0.93", "0.973", "4.3·L/p", "c/√P", "AUC 0.953",
        "*F. prausnitzii* A and B", "Table S14", "Table S16", "Table S21", "Table S26",
        "Table S27", "Table S28", "three blocks",
    ]:
        if tok not in new_text:
            sys.exit(f"Missing token after rewrite: {tok!r}")

    shutil.copy2(MD, BAK)
    MD.write_text(new_text, encoding="utf-8")

    # Report
    res = new_text.split("## Results")[1].split("## Discussion")[0]
    dis = new_text.split("## Discussion")[1].split("## Materials and Methods")[0]
    print(f"Backup: {BAK.name} ({BAK.stat().st_size} bytes)")
    print(f"Manuscript: {MD.stat().st_size} bytes (was {len(orig.encode())})")
    print(f"Results words: {wc(res)}; Discussion words: {wc(dis)} (paragraphs {len(DISCUSSION)})")
    print("Discussion paragraphs:")
    for k, p in enumerate(DISCUSSION, 1):
        print(f"  P{k}: {wc(p)} words | {p[:70]}...")


if __name__ == "__main__":
    main()
