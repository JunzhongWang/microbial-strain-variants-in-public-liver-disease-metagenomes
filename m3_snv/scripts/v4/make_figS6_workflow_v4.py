#!/usr/bin/env python3
"""make_figS6_workflow_v4.py — Figure S6: analysis workflow / decision chain.

Layout is content-driven: every box height is computed from the wrapped
number of text lines, rows are stacked top-down with a fixed gap, and the
figure height is derived from the total stack so no box carries trailing
white space.
"""
import os
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
from matplotlib.textpath import TextPath
from matplotlib.font_manager import FontProperties

ROOT = '/Users/junzhongwang/WorkBuddy/2026-11-09-13-06-57/liver-mb-project/m3_snv'
OUT = os.environ.get('M3_FIG_OUT', os.path.join(ROOT, 'docs/revision_v4/figures'))
plt.rcParams.update({'font.size': 7.0, 'figure.dpi': 160, 'savefig.bbox': 'tight'})

FIG_W_IN = 7.8
REF_H_IN, REF_H_UNITS = 11.4, 152.0   # reference pair used to fix PTU_Y
_margin_lr = 0.01
_margin_tb = (0.985, 0.01)

fig_ref_w = FIG_W_IN * (1.0 - 2 * _margin_lr)
PTU_X = fig_ref_w * 72 / 100.0
PTU_Y = REF_H_IN * 72 * (_margin_tb[0] - _margin_tb[1]) / REF_H_UNITS

def _wpt(s, fs, bold=False):
    fp = FontProperties(size=fs, weight='bold' if bold else 'normal')
    return TextPath((0, 0), s, prop=fp).get_extents().width

def _wrap(s, max_pt, fs):
    if not s.strip() or _wpt(s, fs) <= max_pt:
        return [s]
    out, cur = [], ''
    for word in s.split(' '):
        cand = word if not cur else cur + ' ' + word
        if not cur or _wpt(cand, fs) <= max_pt:
            cur = cand
        else:
            out.append(cur); cur = word
    out.append(cur)
    if any(_wpt(t, fs) > max_pt for t in out):
        raise ValueError(f'line still too wide: {max(out, key=lambda t: _wpt(t, fs))!r}')
    return out

TITLE_FS, BODY_FS, LINESP = 7.4, 6.1, 1.45
TITLE_TOP = 1.8          # title top offset from box top
BODY_TOP = 5.4           # first body line top offset from box top
PAD_BOTTOM = 1.6         # bottom padding below last body line
PAD_X = 2.0
LINE_UNITS = BODY_FS * LINESP / PTU_Y
ROW_GAP = 5.0

def measure(w, title, lines):
    max_pt = (w - 2 * PAD_X) * PTU_X
    if _wpt(title, TITLE_FS, True) > max_pt:
        raise ValueError(f'title too wide: {title!r}')
    wrapped = []
    for ln in lines:
        wrapped.extend(_wrap(ln, max_pt, BODY_FS))
    h = BODY_TOP + len(wrapped) * LINE_UNITS + PAD_BOTTOM
    return wrapped, h

BLUE = '#2c5f8a'; GREY = '#444'; LIGHT = '#eef3f8'; ORANGE = '#b5651d'

# ---------------------------------------------------------------- content
ROWS = [
    # list of (x, w, title, lines, fc, ec, tcol)
    [
        (4, 42, 'Three public liver-disease cohorts',
         ['Qin 2014 (China): 314 runs -> 237 unique subjects (123 vs 114)',
          'Loomba 2017 (US): 86 (50 vs 36)',
          'EPoS (EU): 173 -> 170 (84 vs 86)'], LIGHT, BLUE, BLUE),
        (54, 42, 'GT-Pro pangenome catalog',
         ['881 gut species',
          'per-site genotypes and per-sample',
          'mean coverage (4.78-7.4 Gb/sample)'], LIGHT, BLUE, BLUE),
    ],
    [
        (4, 92, 'Step 1 - Callability and inclusion gates (no disease labels)',
         ['Per-site callable (>=3x) fraction modeled as Poisson(lambda = D*p/L); median 7/237 sites callable in Qin.',
          'Species with >=40 carriers: 682 -> breadth-stratified blocks (>=50 sites, balanced cases/controls): 32 Qin / 50 EPoS / 3 Loomba blocks.',
          'Canonical species: 31 (Qin), 69 (Loomba), 203 (EPoS); 44,298 / 8,482 / 167,501 LMM sites (220,281 total).'],
         '#f6f1e6', ORANGE, ORANGE),
    ],
    [
        (2, 46, 'Step 2 - Site-level and species-level tests',
         ['Site-level: per-site mixed model (GEMMA)',
          'dosage ~ case + covariates + kinship/PC;',
          'Bonferroni alpha = 0.05 / n_sites; Qin min $P$ = 1.6e-4.',
          '',
          'Species-level: coverage-weighted',
          'T = sum w (p_case - p_ctrl)^2 / sum w;',
          '1:1 log10(mean coverage) greedy matching',
          '(caliper 0.25 SD); 20,000 label permutations;',
          'signed delta = sum w (p_case - p_ctrl) / sum w',
          'with 2,000-resample pair-bootstrap SE.'], LIGHT, BLUE, BLUE),
        (52, 46, 'Step 3 - Replication and robustness',
         ['Cross-cohort: rank correlation, top-10 overlap;',
          'no Qin candidate replicated (102057: EPoS $P$ = 0.313).',
          '',
          'Robustness layers:',
          '- threshold sensitivity (EPoS 7 gates; Qin 7 gates)',
          '- site subsampling, split-half, Discovery/Validation',
          '- covariate stratification, EPoS batch/run-block',
          '- spatial thinning (1 kb, 5 kb); within-pair',
          '  permutation; coverage-residualized dosage',
          '- Qin MELD / Child-Pugh severity gradients'], LIGHT, BLUE, BLUE),
    ],
    [
        (2, 46, 'Step 4 - Detectability and effect size',
         ['Detectability boundary from the same T null:',
          'delta80 = sqrt(q_{1-alpha}(T_null) - q_{20}(T_null));',
          'species 102438 (matched): Qin 0.072, Loomba 0.154, EPoS 0.072;',
          'low-MAF stratum 0.052 / 0.105 / 0.053.',
          'Across 303 species delta80 ranged 0.032-0.416 (median 0.10);',
          '95% CI inside own delta80 for 301/303 species.',
          'Positive-control titration (1-1,600 sites x 20 draws).',
          'Matched-pair planning curve: delta80 ~ c / sqrt(n_pairs).'], LIGHT, BLUE, BLUE),
        (52, 46, 'Step 5 - Meta-analysis and annotation',
         ['DerSimonian-Laird random-effects meta of delta',
          '(73 species in >=2 cohorts): 4 nominal $P$<0.05,',
          '0 after BH; median I2 = 0; same sign 30/73.',
          '',
          'Candidate loci: pyrodigal gene calls on GT-Pro',
          'reference contigs + diamond vs UHGP-90 + eggNOG:',
          '102057 top-10 sites = 7 synonymous + 2 missense + 1 intergenic;',
          'scpB, selB, recG homologues;',
          'sensitivity layers retain 102057 ($P$ 0.0002-0.00095).'], LIGHT, BLUE, BLUE),
    ],
    [
        (4, 92, 'Readout',
         ['No portable strain-level signal at 4-8 Gb/sample depths; the design excludes, per species, a coherent allele-frequency',
          'shift above its own delta80 (0.032-0.416 across 303 species; 0.072-0.154 for 102438); design rule $D_{\\mathrm{eff}} \\approx 4.3\\,L/p$.'],
         '#eef7ee', '#2e7d32', '#2e7d32'),
    ],
]

# ---------------------------------------------------------------- layout
planned = []
for row in ROWS:
    measured = []
    for (x, w, title, lines, fc, ec, tcol) in row:
        wrapped, h = measure(w, title, lines)
        measured.append((x, w, title, wrapped, fc, ec, tcol, h))
    rh = max(m[7] for m in measured)
    planned.append((measured, rh))

total_h = sum(rh for _, rh in planned) + ROW_GAP * (len(planned) - 1)
YLIM = total_h
EDGE_PAD = 0.9          # keeps the outer box strokes off the canvas edge
FIG_H_IN = REF_H_IN * (YLIM + 2 * EDGE_PAD) / REF_H_UNITS

fig, ax = plt.subplots(figsize=(FIG_W_IN, FIG_H_IN))
fig.subplots_adjust(left=_margin_lr, right=1 - _margin_lr, top=_margin_tb[0], bottom=_margin_tb[1])
ax.set_xlim(0, 100); ax.set_ylim(-EDGE_PAD, YLIM + EDGE_PAD); ax.axis('off')

def box(x, y, w, h, title, wrapped, fc, ec, tcol):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle='round,pad=0.3,rounding_size=1.2',
                                fc=fc, ec=ec, lw=0.9))
    ax.text(x + w / 2, y + h - TITLE_TOP, title, ha='center', va='top', fontsize=TITLE_FS,
            fontweight='bold', color=tcol)
    ax.text(x + w / 2, y + h - BODY_TOP, '\n'.join(wrapped), ha='center', va='top', fontsize=BODY_FS,
            color='#222', linespacing=LINESP)

def arrow(x1, y1, x2, y2):
    ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2), arrowstyle='-|>', mutation_scale=11,
                                 lw=1.0, color=GREY, shrinkA=0, shrinkB=0))

# top-down placement
y_top = YLIM
row_pos = []   # (y_bottom, row_height)
for measured, rh in planned:
    y = y_top - rh
    row_pos.append((y, rh))
    for (x, w, title, wrapped, fc, ec, tcol, h) in measured:
        box(x, y, w, h, title, wrapped, fc, ec, tcol)
    y_top = y - ROW_GAP

# vertical arrows between consecutive rows (column centres 25 / 75)
COL_X = [25, 75]
for r in range(len(row_pos) - 1):
    y_up, h_up = row_pos[r]
    y_dn, h_dn = row_pos[r + 1]
    for cx in COL_X:
        arrow(cx, y_up - 0.6, cx, y_dn + h_dn + 0.6)

# horizontal arrows inside paired rows
def h_pair(r):
    y, rh = row_pos[r]
    boxes = planned[r][0]
    left, right = boxes[0], boxes[1]
    x1 = left[0] + left[1] + 0.4
    x2 = right[0] - 0.4
    ym = y + rh / 2
    arrow(x1, ym, x2, ym)

h_pair(0)
h_pair(2)
h_pair(3)

# No in-figure title: the caption/legend in the Supplementary Materials carries the
# figure number and title ("Figure S7. Analysis workflow and decision chain").
for ext in ['png', 'pdf']:
    fig.savefig(os.path.join(OUT, f'figS6_workflow.{ext}'))
print(f'written  YLIM={YLIM:.1f}  FIG_H_IN={FIG_H_IN:.2f}  PTU_Y={PTU_Y:.3f}')
