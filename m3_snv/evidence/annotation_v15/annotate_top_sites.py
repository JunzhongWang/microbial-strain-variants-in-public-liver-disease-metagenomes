#!/usr/bin/env python3
"""Annotate top-8 LMM sites of the three Qin candidate species using reference.fna + pyrodigal."""
import gzip, pandas as pd
import pyrodigal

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

# snp_dict lookup (species globpos contig coerced pos col5 col6)
snp = {}
for line in open('top_sites_snpdict.tsv'):
    sp, glob, contig, pos, c5, c6 = line.rstrip('\n').split('\t')
    snp[(sp, glob)] = (contig, int(pos), c5, c6)
top = pd.read_csv('/tmp/top_sites_3sp.tsv', sep='\t', dtype={'species': str, 'site': str})
look = {}
for line in open('top_sites_lookup.txt'):
    sp, glob, a, b = line.split()
    look[(sp, glob)] = (a, b)

models = {}
def get_model(sp):
    if sp in models: return models[sp]
    seqs = {}; cur=None; buf=[]
    with gzip.open(f'ref_{sp}.fna.gz','rt') as f:
        for line in f:
            line=line.strip()
            if line.startswith('>'):
                if cur: seqs[cur]=''.join(buf)
                cur=line[1:].split()[0]; buf=[]
            else: buf.append(line.upper())
        seqs[cur]=''.join(buf)
    gf = pyrodigal.GeneFinder(meta=True)
    genes = {c: list(gf.find_genes(s.encode())) for c, s in seqs.items()}
    models[sp] = (seqs, genes)
    return models[sp]

rows = []
for _, r in top.iterrows():
    sp, glob, alleles = r.site.split('|')
    a, b = alleles.split('>')
    contig, pos0, c5, c6 = snp[(sp, glob)]
    seqs, genes = get_model(sp)
    seq = seqs[contig]; pos = pos0 + 1
    gb = seq[pos-1]
    ref_g, alt_g = (c5, c6) if gb == c5 else (c6, c5) if gb == c6 else (gb, c6)
    gl = genes[contig]
    overlay = [g for g in gl if g.begin <= pos <= g.end]
    rec = dict(species=sp, site=r.site, beta=r.beta, p_wald=r.p_wald, af=r.af, contig=contig,
               pos1=pos, genome_base=gb, dosage_allele=c6)
    if overlay:
        g = overlay[0]
        dna = seq[g.begin-1:g.end]
        if g.strand == -1: dna = rc(dna)
        cdspos = (pos - g.begin + 1) if g.strand == 1 else (g.end - pos + 1)
        ci = (cdspos - 1)//3; cp = (cdspos - 1) % 3
        codon = dna[ci*3:ci*3+3]
        alt_c = alt_g if g.strand == 1 else rc(alt_g)
        cod_alt = codon[:cp] + alt_c + codon[cp+1:]
        aa1 = CODON.get(codon, '?'); aa2 = CODON.get(cod_alt, '?')
        rec.update(region='coding', gene_id=f'{contig}:{g.begin}-{g.end}({ "+" if g.strand==1 else "-"})',
                   aa_change=f'{aa1}{ci+1}{aa2}', consequence=('synonymous' if aa1==aa2 else ('stop_gained' if aa2=='*' else 'missense') if aa2!='?' else 'coding_unknown'))
    else:
        near = sorted(gl, key=lambda g: min(abs(g.begin-pos), abs(g.end-pos)))[0]
        cand = near.begin if pos < near.begin else near.end
        dist = abs(cand-pos)
        rec.update(region='intergenic', gene_id=f'{contig}:{near.begin}-{near.end}({ "+" if near.strand==1 else "-"})',
                   aa_change='', consequence=f'intergenic({dist}bp)')
    rows.append(rec)

out = pd.DataFrame(rows)
out.to_csv('annotation_top_sites.tsv', sep='\t', index=False)
print(out[['species','site','af','beta','p_wald','region','gene_id','aa_change','consequence']].to_string(index=False))
