#!/usr/bin/env python3
"""Annotate lead Qin candidate sites (v1.5, item 4).
Coordinates: snp_dict field 4 is 0-based contig offset (validated against reference.fna:
genome base at field4+1 equals field5 for ~88% of sites and field6 for the rest).
Reference allele is taken from reference.fna; the dosage-counted allele is snp_dict field 6."""
import gzip, json
import pyrodigal

SITES = [
    # species, site key, contig, snp_dict pos (0-based), col5, col6, lmm p, beta
    ('101378', '101378|2059186|C>T', 'AF24-28LB.Scaf6', 139988, 'C', 'T', 5.996929e-05, -0.398285),
    ('101378', '101378|2059192|T>A', 'AF24-28LB.Scaf6', 139994, 'T', 'A', 7.057959e-05, -0.392198),
    ('102580', '102580|995031|A>G', 'NODE_31_length_165487_cov_49.1171', 139747, 'A', 'G', 2.062286e-03, 0.441742),
    ('103694', '103694|1994131|C>T', 'NODE_60_length_98213_cov_28.0965', 70433, 'C', 'T', 8.737713e-05, 0.585026),
]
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

out = {sp: [] for sp in ['101378','102580','103694']}
for sp in out:
    seqs = {}
    cur=None; buf=[]
    with gzip.open(f'ref_{sp}.fna.gz','rt') as f:
        for line in f:
            line=line.strip()
            if line.startswith('>'):
                if cur: seqs[cur]=''.join(buf)
                cur=line[1:].split()[0]; buf=[]
            else: buf.append(line.upper())
        seqs[cur]=''.join(buf)
    gf = pyrodigal.GeneFinder(meta=True)
    genes = {}
    for contig, seq in seqs.items():
        genes[contig] = list(gf.find_genes(seq.encode()))
    for sp_, key, contig, pos0, c5, c6, p, beta in [s for s in SITES if s[0]==sp]:
        seq = seqs[contig]; pos = pos0 + 1  # 1-based
        gb = seq[pos-1]
        if gb == c5:
            ref_g, alt_g = c5, c6
        elif gb == c6:
            ref_g, alt_g = c6, c5
        else:
            ref_g, alt_g = gb, (c6 if gb == c5 else c5)
        effect_allele = c6
        rec = dict(species=sp_, site=key, contig=contig, contig_pos_1based=pos,
                   snp_dict_col5=c5, snp_dict_col6=c6, genome_base=gb,
                   genome_ref=ref_g, genome_variant=alt_g, dosage_allele=effect_allele,
                   beta=beta, p_wald=p,
                   dosage_allele_is_genome_ref=(effect_allele == gb))
        # overlapping or nearest genes
        gl = genes[contig]
        overlay = [g for g in gl if g.begin <= pos <= g.end]
        near = sorted(gl, key=lambda g: min(abs(g.begin-pos), abs(g.end-pos)))[:2]
        rec['n_candidate_genes_contig'] = len(gl)
        if overlay:
            g = overlay[0]
            dna = seq[g.begin-1:g.end]
            if g.strand == -1: dna = rc(dna)
            prot = str(g.translate())
            cdspos = (pos - g.begin + 1) if g.strand == 1 else (g.end - pos + 1)
            ci = (cdspos - 1)//3; cp = (cdspos - 1) % 3
            codon = dna[ci*3:ci*3+3]
            alt_c = alt_g if g.strand == 1 else rc(alt_g)
            cod_alt = codon[:cp] + alt_c + codon[cp+1:]
            aa_ref = CODON.get(codon,'?'); aa_alt = CODON.get(cod_alt,'?')
            rec.update(dict(region='coding', gene_start=g.begin, gene_end=g.end, strand=g.strand,
                            gene_len_nt=g.end-g.begin+1, cds_pos=cdspos, codon=codon,
                            codon_pos=cp+1, codon_variant=cod_alt, aa_ref=aa_ref, aa_alt=aa_alt,
                            synonymous=(aa_ref==aa_alt),
                            consequence=('synonymous' if aa_ref==aa_alt else ('stop_gained' if aa_alt=='*' else 'missense')),
                            aa_pos=ci+1, protein_len=len(prot), protein=prot,
                            ref_base_in_codon_ok=(codon[cp]==gb)))
        else:
            gnext = None
            for g in near:
                cand = g.begin if pos < g.begin else g.end
                if gnext is None or abs(cand-pos) < abs(gnext[0]-pos):
                    gnext = (cand, g)
            dist = abs(gnext[0]-pos)
            side = 'upstream' if (pos < gnext[1].begin if gnext[1].strand==1 else pos > gnext[1].end) else 'downstream'
            rec.update(dict(region='intergenic', nearest_gene_start=gnext[1].begin,
                            nearest_gene_end=gnext[1].end, nearest_gene_strand=gnext[1].strand,
                            distance_to_nearest_gene_bp=dist, side=side,
                            consequence=f'intergenic ({dist} bp {"upstream" if side=="upstream" else "downstream"} of gene)'))
        out[sp].append(rec)

json.dump(out, open('annotation_sites.json','w'), indent=1)
for sp, rs in out.items():
    for r in rs:
        d = {k:v for k,v in r.items() if k not in ('protein',)}
        print(json.dumps(d, ensure_ascii=False))
# dump nucleotide & protein sequences of coding genes for homology search
with open('candidate_genes.faa','w') as fa, open('candidate_genes.fna','w') as fn:
    for sp, rs in out.items():
        for r in rs:
            if r['region']=='coding':
                fn.write(f">{sp}|{r['site']}|{r['gene_start']}-{r['gene_end']}\n{r['codon']}\n")
                fa.write(f">{sp}|{r['site']}|aa{r['aa_pos']}of{r['protein_len']}\n{r['protein']}\n")
print('WROTE candidate_genes.faa/fna')
