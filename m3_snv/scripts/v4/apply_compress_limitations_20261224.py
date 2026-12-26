# Compress the two Discussion Limitations paragraphs into one, keeping R2-required numbers.
from pathlib import Path
import re

MD = Path(__file__).resolve().parents[2] / 'docs/revision_v4/M3A_manuscript_v4_mSystems_20261224.md'

OLD1 = "Several limits qualify the boundary rather than remove it. Qin sample identifiers and run accessions encode outcome almost perfectly (AUC 0.953), no library metadata exist, and 77 additional libraries from already-represented subjects were excluded from the main analysis; replicate-level and batch structure therefore cannot be fully separated from biology. Such structure inflates the permutation null, which widens δ80 and makes the exclusions conservative, and it may contribute to the small case–callability residual at comparable abundance (median OR 0.92 in the 32 testable block species; meta-analysis 0.89, 95% CI 0.86–0.93; equivalent to 2–6% lower read share). That residual replicates in EPoS (0.973, 95% CI 0.950–0.996), and a count-level simulation imposing it left the permutation null calibrated (type I error 0.049 at α = 0.05). Loomba's 20–36 matched pairs make non-replication there a statement about power, not falsity; its primary site-level design retained three blocks. Phenotypes are dichotomized; age, sex and BMI existed only in Qin, where covariate-stratified permutation was unchanged; and severity analyses used all cases without matching or coverage adjustment, with no species surviving BH correction across the 32 tested species (smallest q = 0.19 for Child–Pugh B/C − A; MELD minimum q = 0.81; Table S14)."

OLD2 = "The 3× coverage and 0.2 alternate-dosage thresholds are permissive. The candidate 102057 does not survive a ≥5× species-coverage gate (8 pairs, *P* = 0.051; at ≥10× it is untestable, and δ80 at 8 pairs is about 0.19), so its apparent support depends on permissive calls rather than on a replicated effect. Its intermediate-dosage fraction stays at 16.3–17.8% across coverage bins, including 17.8% at ≥10× coverage, pointing to mixed strains, paralogous or cross-mapped reads, or an imperfect reference rather than low-depth error alone; no orthogonal caller was compared. The read-share proxy comes from GT-Pro and no second profiler was used. The fixed-λ Poisson model leaves about half the variance in callable fraction unexplained (R² = 0.52) and is overdispersed in the low-abundance tail, where observed callability stays at a floor while the prediction approaches zero (Table S28). δ80 assumes one coherent shift of equal sign and size and is mildly optimistic—the Monte Carlo boundary reaches 1.26× the analytic value, rejection at the analytic boundary is about 0.67 rather than 0.80, and power falls below 0.55 in 50 of 303 species (16.5%)—while the meta-analytic I² rests on k = 2 for most species (22, 23). Top-site annotations are computational and unvalidated, and the planning curve δ80 ≈ c/√P was calibrated in one abundant species per cohort and extrapolated."

NEW = ("Several limits qualify the boundary rather than remove it. Qin sample identifiers and run accessions encode outcome "
       "almost perfectly (AUC 0.953), no library metadata exist, and 77 additional libraries from already-represented subjects "
       "were excluded; replicate-level and batch structure therefore cannot be fully separated from biology. Such structure "
       "inflates the permutation null, widening δ80 and making these exclusions conservative; it may also contribute to the "
       "small case–callability residual at comparable abundance (median OR 0.92 in the 32 testable block species; "
       "meta-analysis 0.89, 95% CI 0.86–0.93; equivalent to 2–6% lower read share), which replicates in EPoS (0.973, "
       "95% CI 0.950–0.996) and, imposed in a count-level simulation, left the permutation null calibrated (type I error "
       "0.049). Loomba's 20–36 matched pairs make non-replication there a statement about power, not falsity; phenotypes "
       "are dichotomized; and severity analyses without matching or coverage adjustment left no species surviving BH "
       "correction across the 32 tested species (smallest q = 0.19 for Child–Pugh B/C − A; MELD 0.81; Table S14). "
       "The permissive 3× call underpins the candidate 102057: it fails a ≥5× species-coverage gate (8 pairs, *P* = 0.051; "
       "untestable at ≥10×; δ80 ≈ 0.19 at 8 pairs), and its intermediate-dosage fraction remains 17.8% at ≥10×, where "
       "species 102438 falls to 1.3%, pointing to mixed strains, paralogy or an impure reference rather than low-depth error "
       "alone. Beyond these, the read-share proxy rests on a single profiler, the fixed-λ Poisson model leaves about half "
       "the variance unexplained (R² = 0.52), δ80 is mildly optimistic (Monte Carlo boundary up to 1.26× analytic; "
       "rejection at the analytic boundary about 0.67 rather than 0.80; power below 0.55 in 50 of 303 species, 16.5%), "
       "meta-analytic I² rests on k = 2 for most species, top-site annotations are computational, and the planning curve "
       "was calibrated in one abundant species per cohort.")

s = MD.read_text(encoding='utf-8')
if NEW in s:
    raise SystemExit('already applied')
assert s.count(OLD1) == 1 and s.count(OLD2) == 1, (s.count(OLD1), s.count(OLD2))
s = s.replace(OLD1 + '\n\n' + OLD2, NEW)
if OLD1 + '\n\n' + OLD2 not in MD.read_text(encoding='utf-8'):
    pass
assert OLD1 not in s and OLD2 not in s
MD.write_text(s, encoding='utf-8')

def wc(t):
    return len(re.findall(r"[A-Za-z0-9][A-Za-z0-9'’\-\.]*", re.sub(r'\*', '', t)))
print('OLD words', wc(OLD1) + wc(OLD2), '-> NEW words', wc(NEW))
for k in ['0.19', '0.81', '0.051', '1.26', '16.5', '17.8', '0.92', '0.89', '0.953', '0.049', '0.973', '0.67', '0.80', '1.3%']:
    print(k, k in NEW)
