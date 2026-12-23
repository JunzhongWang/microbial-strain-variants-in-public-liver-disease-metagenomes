# Cover Letter — *mSystems* (initial submission)

**To the Editors, *mSystems***  
**Date**: 23 December 2026

Dear Editors,

We submit for your consideration as a Research Article the manuscript **"A detectability boundary for microbial strain variants in public liver disease metagenomes."**

Whether within-species variants of gut microbes carry disease information beyond species abundance is an open question, and one with direct relevance to *mSystems*: in 2021, Chen and colleagues reported from a single cirrhosis cohort that *Faecalibacterium prausnitzii* was the only species among 136 examined whose SNP patterns differed between cases and controls (*mSystems* 6:e00775-21). That result — and the broader strain-level association literature it represents — rests on a premise that is rarely tested: that the sequencing depths actually deposited in public repositories are sufficient to call genotypes reliably in enough individuals of both groups. Our manuscript tests that premise directly.

We assessed three public chronic-liver-disease cohorts — a Chinese cirrhosis cohort (Qin 2014; 237 unique subjects, one primary run per sample code from 314 deposited runs), a European-American NAFLD cohort (Loomba 2017; 86) and the biopsy-staged European cohort EPoS (PRJEB55534; 170 genotyped) — with a pangenome-wide variant catalog covering 881 gut species. Three findings follow.

1. **Callability is set by abundance, not disease state.** Across 6.42 million qualifying sites in Qin, a typical passing variant site was callable (≥3× coverage) in a median of 7 of 237 subjects (IQR 4–15), and only 32 species blocks (31 canonical species; 44,298 sites) entered site-level testing. Calling a species in 80% of samples requires *D* ≈ 2.3·*L*/*p* (≈0.7 Gb at 1% abundance; 6.9 Gb at 0.1%).
2. **No strain-level signal is portable across cohorts.** Per-site mixed models in all three cohorts (32, 15 and 50 species blocks; 345,539 site tests) yielded no Bonferroni hit. An abundance-matched species-level permutation statistic produced a nominal excess in Qin and EPoS (8/31 Qin, 28/203 EPoS; binomial *p* = 1.1 × 10⁻⁴ and 1.3 × 10⁻⁶), with a smaller, non-significant elevation in Loomba (6/69 against 3.5 expected; *p* = 0.13), but no replication: the single Qin species passing Bonferroni and BH-FDR correction, 102057 (*p* = 0.0008, *q* = 0.025), gave *p* = 0.313 in EPoS and a pooled random-effects *p* = 0.96; its ten strongest sites were seven synonymous, two missense (in *selB*) and one intergenic change. Adding a signed allele-frequency effect size turns the null into an exclusion: across the 303 species δ80 ranged 0.032–0.416 (median 0.10) and 95% bounds lay inside the species' own boundary in 302 of 303, and a three-cohort meta-analysis of the 73 species testable in two or more cohorts gave 4 nominal *p* < 0.05, none after BH (median *I*² = 0; same sign in 30/73). Empirical-Bayes shrinkage left no species with a credible interval excluding zero (0/303); four alternative matching schemes kept the cohort-level excess in Qin and EPoS (Qin 4–10/17–29; EPoS 21–33/139–203) though not in Loomba (3–6/63–69; *p* ≥ 0.13), and changed which species were nominal. A species-level abundance positive control confirmed the cohort carries the expected cirrhosis signal (210 species at BH *q* < 0.05; 45 enriched, 165 depleted), so the variant-level null is not a failure to detect disease at all.
3. **A usable design rule.** The same calibration scales with the number of matched pairs — δ80 ≈ c/√pairs with c = 0.63–0.78 — so excluding a coherent 5% allele-frequency shift requires 160–175 matched pairs (EPoS, Qin) or 197–241 (Loomba) against the 26–95 currently available, and we provide a twelve-item reporting checklist (Table S16) that makes the scope of any strain-level claim explicit.

We believe this is a needed "what is measurable" paper for the field: it pairs a negative result with a positive, usable design rule, and documents a selection-bias mechanism — a coverage gate used for sample selection manufactured 15 spurious Bonferroni hits in our first design — that others working with shallow metagenomes are likely to encounter. Our intent is complementary to, not critical of, earlier strain-level reports: we state explicitly where the arithmetic of prior findings stands and where the limits lie.

All sequencing data are public. Processed matrices, permutation outputs and analysis scripts are available at https://github.com/JunzhongWang/microbial-strain-variants-in-public-liver-disease-metagenomes (tag v3.0.1) and archived at Zenodo (DOI 10.5281/zenodo.25568363). The manuscript is not published and is not under consideration elsewhere; all authors have approved the submission and declare no competing interests.

The manuscript is 4,672 words excluding Materials and Methods, references, tables and figure legends (abstract 197 words; Importance 124 words), within the mSystems Research Article limits.

We would be glad to suggest potential reviewers if the editors find it helpful.

Sincerely,  
on behalf of all authors,

Junzhong Wang, MD  
Department of Infectious Diseases, Union Hospital, Tongji Medical College, Huazhong University of Science and Technology, Wuhan 430022, People's Republic of China  
Email: wangjunzhong@hust.edu.cn · ORCID: 0000-0003-1704-7860

**Authors**: Jing Zhang¹, Xiaoya Huang¹, Man Liang², Xiangyu Chen¹, Zhaozhao Zhao¹, Chuan Cheng³, Tiantian Pan², Junzhong Wang¹,\*  
¹ Department of Infectious Diseases, Union Hospital, Tongji Medical College, Huazhong University of Science and Technology, Wuhan, China; ² Department of Forensic Medicine, Tongji Medical College, Huazhong University of Science and Technology, Wuhan, China; ³ Information and Data Center, Union Hospital, Tongji Medical College, Huazhong University of Science and Technology, Wuhan, China
