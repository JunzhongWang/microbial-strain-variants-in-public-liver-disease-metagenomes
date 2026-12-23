import urllib.parse, urllib.request, time, re, json

def submit(seq, db='swissprot', hitlist=10):
    seq=''.join(seq.split('*'))
    data={'CMD':'Put','PROGRAM':'blastp','DATABASE':db,'QUERY':seq,'HITLIST_SIZE':str(hitlist),
          'EXPECT':'1e-3','FORMAT_TYPE':'Text'}
    req=urllib.request.Request('https://blast.ncbi.nlm.nih.gov/Blast.cgi', data=urllib.parse.urlencode(data).encode())
    req.add_header('User-Agent','Mozilla/5.0')
    r=urllib.request.urlopen(req,timeout=60).read().decode(errors='replace')
    m=re.search(r'RID = (\S+)', r)
    if not m: raise RuntimeError('no RID')
    return m.group(1)

def wait(rid, maxwait=600):
    t0=time.time()
    while time.time()-t0<maxwait:
        url='https://blast.ncbi.nlm.nih.gov/Blast.cgi?CMD=Get&FORMAT_OBJECT=SearchInfo&RID='+rid
        req=urllib.request.Request(url); req.add_header('User-Agent','Mozilla/5.0')
        r=urllib.request.urlopen(req,timeout=60).read().decode(errors='replace')
        if 'Status=READY' in r: return 'READY'
        if 'Status=FAILED' in r or 'Status=UNKNOWN' in r:
            # UNKNOWN may mean expired; keep a bit
            if 'Status=FAILED' in r: return 'FAILED'
        time.sleep(10)
    return 'TIMEOUT'

def fetch(rid, fmt='Text'):
    url=f'https://blast.ncbi.nlm.nih.gov/Blast.cgi?CMD=Get&FORMAT_TYPE={fmt}&RID={rid}'
    req=urllib.request.Request(url); req.add_header('User-Agent','Mozilla/5.0')
    return urllib.request.urlopen(req,timeout=90).read().decode(errors='replace')

if __name__=='__main__':
    seqs={}; name=None; buf=[]
    for line in open('candidate_genes.faa'):
        if line.startswith('>'):
            if name: seqs.setdefault(''.join(buf), []).append(name)
            name=line[1:].strip(); buf=[]
        else: buf.append(line.strip())
    seqs.setdefault(''.join(buf), []).append(name)
    out={}
    for s, names in seqs.items():
        rid=submit(s)
        print('submitted', names[0][:50], rid, flush=True)
        st=wait(rid)
        print(' status', st, flush=True)
        if st=='READY':
            txt=fetch(rid)
            fn='blast_'+names[0].split('|')[0]+'.txt'
            open(fn,'w').write(txt)
            hits=[]
            for m in re.finditer(r'^>(\S+)\s+(.*)$', txt, re.M):
                hits.append((m.group(1), m.group(2).strip()))
            out[names[0]]={'rid':rid,'file':fn,'hits':hits[:10]}
            print('\n'.join(f'   {h}' for h in hits[:6]))
    json.dump(out, open('blast_summary.json','w'), indent=1)
