#!/usr/bin/env python3
"""annotate_102057.py — exploratory hit 102057: top site-level matched-pair associations
and gene/consequence annotation on the GT-Pro reference genome."""
import gzip, os, json
import numpy as np
import pandas as pd
from scipy import stats
import pyrodigal

ROOT = '/Users/junzhongwang/WorkBuddy/2026-11-09-13-06-57/liver-mb-project/m3_snv'
D = os.path.join(ROOT, 'evidence/annotation_v16')
COMP = str.maketrans('ACGT', 'TGCA')
CODON = {
 'TTT':'F','TTC':'F','TTA':'L','TTG':'L','CTT':'L','CTC':'L','CTA':'L','CTG':'L',
 'ATT':'I','ATC':'I','ATA':'I','ATG':'M','GTT':'V','GTC':'V','GTA':'V','GTG':'V',
 'TCT':'S','TCC':'S','TCA':'S','TCG':'S','CCT':'P','CCC':'P','CCA':'P','CCG':'P',
 'ACT':'T','ACC':'T','ACA':'T','ACG':'T','GCT':'A','GCC':'A','GCA':'A','GCG':'A',
 'TAT':'Y','TAC':'Y','TAA':'*','TAG':'*','CAT':'H','CAC':'H','CAA':'Q','CAG':'Q',
 'AAT':'N','AAC':'N','AAA':'K','AAG':'K','GAT':'D','GAC':'D','GAA':'E','GAG':'E',
 'TGT':'C','TGC':'C','TGA':'*','TGG':'W','CGT':'R','CGC':'R','CGA':'R','CGG':'R',
 'AGT':'S','AGC':'S','AGA':'R','AGG':'R','GGT':'G','GGC':'G','GGA':'G','GGG':'G'}
def rc(s): return s.translate(COMP)[::-1]

meta = pd.read_csv(os.path.join(ROOT, 'results/v3_20261223/inputs/qin_meta_primary.tsv'), sep='\t', dtype=str)
y = {r.run_id: int(r.outcome_binary) for r in meta.itertuples() if r.outcome_binary in ('0', '1')}
cov = pd.read_csv(os.path.join(ROOT, 'results/v3_20261223/inputs/qin_cov_primary.tsv'), sep='\t', dtype={'sample': str, 'species': str})
cs_map = cov[cov.species == '102057'].set_index('sample')['mean_cov'].to_dict()

dos = pd.read_csv(os.path.join(D, 'qin_102057_dosage_primary.tsv.gz'), sep='\t', dtype={'site': str}).set_index('site')
cols = [c for c in dos.columns if c in y]
yy = np.array([y[c] for c in cols], dtype=int)
cs = np.array([cs_map.get(c, np.nan) for c in cols], dtype=float)
okc = ~np.isnan(cs) & (cs > 0)
lc = np.log10(np.where(okc, cs, np.nan))
cal = 0.25 * np.nanstd(lc)
cases = np.where((yy == 1) & okc)[0]; ctrls = np.where((yy == 0) & okc)[0]
cases = cases[np.argsort(lc[cases])]; ctrls = ctrls[np.argsort(lc[ctrls])]
used = set(); pairs = []
for i in cases:
    best = None; bd = 1e18
    for j in ctrls:
        if j in used: continue
        dd = abs(lc[i] - lc[j])
        if dd < bd: bd = dd; best = j
    if best is not None and bd <= cal:
        used.add(best); pairs.append((i, best))
print('pairs', len(pairs), 'samples', len(cols))
ci = np.array([p[0] for p in pairs]); ki = np.array([p[1] for p in pairs])
Dm = dos[cols].to_numpy(np.float64)
Dc = Dm[:, ci]; Dk = Dm[:, ki]
diff = Dc - Dk
n_ok = (~np.isnan(diff)).sum(1)
mean_d = np.nanmean(diff, 1)
sd = np.nanstd(diff, 1, ddof=1)
with np.errstate(divide='ignore', invalid='ignore'):
    t = mean_d / (sd / np.sqrt(n_ok))
p = 2 * stats.t.sf(np.abs(t), df=n_ok - 1)
ok = (n_ok >= 5) & np.isfinite(p)
res = pd.DataFrame(dict(site=dos.index, n_pairs=n_ok, mean_diff=mean_d, t=t, p=p, ok=ok))
res = res[res.ok].copy()
res['af'] = dos.loc[res.site].mean(1).values / 2.0
res['beta'] = res.mean_diff  # dosage units (0-2) difference
res = res.sort_values('p')
res.to_csv(os.path.join(D, '102057_site_assoc_v3.tsv'), sep='\t', index=False)
top = res.head(10).copy()
print(top[['site', 'n_pairs', 'mean_diff', 't', 'p', 'af']].to_string(index=False))
print('sites tested', len(res), 'p<1e-3', (res.p < 1e-3).sum(), 'expected', round(len(res) / 1000, 1))

# ---- snp dict ----
snp = {}
for line in open(os.path.join(D, '102057_snpdict.tsv')):
    sp, glob, contig, pos, c5, c6 = line.rstrip('\n').split('\t')
    snp[glob] = (contig, int(pos), c5, c6)

seqs = {}; cur = None; buf = []
with gzip.open(os.path.join(D, 'ref_102057.fna.gz'), 'rt') as f:
    for line in f:
        line = line.strip()
        if line.startswith('>'):
            if cur: seqs[cur] = ''.join(buf)
            cur = line[1:].split()[0]; buf = []
        else:
            buf.append(line.upper())
seqs[cur] = ''.join(buf)
gf = pyrodigal.GeneFinder(meta=True)
genes = {c: list(gf.find_genes(s.encode())) for c, s in seqs.items()}
print('contigs', len(seqs), 'genes', sum(len(v) for v in genes.values()))

rows = []; prot_by_gene = {}
for _, r in top.iterrows():
    sp, glob, alleles = r.site.split('|')
    a, b = alleles.split('>')
    contig, pos0, c5, c6 = snp[glob]
    seq = seqs[contig]; pos = pos0 + 1
    gb = seq[pos - 1]
    ref_g, alt_g = (c5, c6) if gb == c5 else (c6, c5) if gb == c6 else (gb, c6)
    gl = genes[contig]
    overlay = [g for g in gl if g.begin <= pos <= g.end]
    rec = dict(species='102057', site=r.site, p=r.p, beta=r.mean_diff, n_pairs=int(r.n_pairs),
               af=round(r.af, 3), contig=contig, pos1=pos, genome_base=gb, dosage_allele=c6)
    if overlay:
        g = overlay[0]
        dna = seq[g.begin - 1:g.end]
        if g.strand == -1: dna = rc(dna)
        cdspos = (pos - g.begin + 1) if g.strand == 1 else (g.end - pos + 1)
        ci_ = (cdspos - 1) // 3; cp = (cdspos - 1) % 3
        codon = dna[ci_ * 3:ci_ * 3 + 3]
        alt_c = alt_g if g.strand == 1 else rc(alt_g)
        cod_alt = codon[:cp] + alt_c + codon[cp + 1:]
        aa1 = CODON.get(codon, '?'); aa2 = CODON.get(cod_alt, '?')
        rec.update(region='coding', gene_id=f'{contig}:{g.begin}-{g.end}({"+" if g.strand == 1 else "-"})',
                   aa_change=f'{aa1}{ci_ + 1}{aa2}',
                   consequence=('synonymous' if aa1 == aa2 else ('stop_gained' if aa2 == '*' else 'missense')))
        # protein (for homology of coding genes)
        pseq = ''.join(CODON.get(dna[i:i + 3], 'X') for i in range(0, len(dna) - 2, 3)).rstrip('*')
        if g.strand == -1:
            prot_by_gene[rec['gene_id']] = pseq
        else:
            prot_by_gene[rec['gene_id']] = pseq
    else:
        near = sorted(gl, key=lambda g: min(abs(g.begin - pos), abs(g.end - pos)))[0]
        cand = near.begin if pos < near.begin else near.end
        dist = abs(cand - pos)
        rec.update(region='intergenic', gene_id=f'{contig}:{near.begin}-{near.end}({"+" if near.strand == 1 else "-"})',
                   aa_change='', consequence=f'intergenic({dist}bp)')
        dna = seq[near.begin - 1:near.end]
        if near.strand == -1: dna = rc(dna)
        pseq = ''.join(CODON.get(dna[i:i + 3], 'X') for i in range(0, len(dna) - 2, 3)).rstrip('*')
        prot_by_gene[rec['gene_id']] = pseq
    rows.append(rec)

out = pd.DataFrame(rows)
out.to_csv(os.path.join(D, 'annotation_102057_v3.tsv'), sep='\t', index=False)
print(out[['site', 'p', 'beta', 'af', 'region', 'gene_id', 'aa_change', 'consequence']].to_string(index=False))
# write protein fasta for unique genes
with open(os.path.join(D, 'candidate_genes_102057_v3.faa'), 'w') as f:
    for gid, pseq in prot_by_gene.items():
        f.write('>' + gid.replace(':', '_').replace('(', '_').replace(')', '_') + '\n')
        for i in range(0, len(pseq), 60):
            f.write(pseq[i:i + 60] + '\n')
print('proteins', len(prot_by_gene))
