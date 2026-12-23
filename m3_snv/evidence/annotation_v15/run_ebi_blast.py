import urllib.parse, urllib.request, time, json, re, sys

def parse_faa(path):
    seqs={}; name=None; buf=[]
    for line in open(path):
        if line.startswith('>'):
            if name: seqs[name]=''.join(buf)
            name=line[1:].strip(); buf=[]
        else: buf.append(line.strip())
    seqs[name]=''.join(buf)
    return seqs

def submit(seq, db='uniprotkb_swissprot', email='m3audit@example.org'):
    data = {'email':email, 'program':'blastp', 'stype':'protein', 'database':db,
            'sequence':seq.split('*')[0], 'exp':'1e-5', 'alignments':'10', 'scores':'10',
            'threshold':'10', 'filter':'F', 'gapalign':'true', 'compstats':'true'}
    req = urllib.request.Request('https://www.ebi.ac.uk/Tools/services/rest/ncbiblast/run',
                                 data=urllib.parse.urlencode(data).encode())
    with urllib.request.urlopen(req, timeout=60) as r:
        return r.read().decode().strip()

def status(job):
    with urllib.request.urlopen(f'https://www.ebi.ac.uk/Tools/services/rest/ncbiblast/status/{job}', timeout=30) as r:
        return r.read().decode().strip()

def result(job, fmt='out'):
    with urllib.request.urlopen(f'https://www.ebi.ac.uk/Tools/services/rest/ncbiblast/result/{job}/{fmt}', timeout=60) as r:
        return r.read().decode(errors='replace')

if __name__ == '__main__':
    seqs = parse_faa('candidate_genes.faa')
    # unique proteins
    uniq = {}
    for name, s in seqs.items():
        uniq.setdefault(s, name)
    print('unique proteins', len(uniq))
    for s, name in uniq.items():
        job = submit(s)
        print('submitted', name[:40], job, flush=True)
        for i in range(60):
            st = status(job)
            if st == 'FINISHED': break
            if st in ('ERROR','FAILURE','NOT_FOUND'): break
            time.sleep(5)
        print(' status', st, flush=True)
        out = result(job, 'out')
        open(f'blast_{name.split("|")[0]}_{name.split("|")[-1].replace(" ","_")}.txt','w').write(out)
        # print summary lines of high-scoring pairs
        for line in out.splitlines():
            if line.startswith('>') or 'Score =' in line or 'Identities' in line:
                print('  ', line[:160])
