import numpy as np, pandas as pd, csv, sys
s = '102438'
MAT='results/v3_20261223/inputs/qin32_targets_dosage_primary.tsv'
META='results/v3_20261223/inputs/qin_meta_primary.tsv'
COV='results/v3_20261223/inputs/qin_cov_primary.tsv'
meta={}
with open(META) as f:
    hdr=f.readline().rstrip('\n').split('\t'); iid=hdr.index('run_id'); iy=hdr.index('outcome_binary')
    for line in f:
        p=line.rstrip('\n').split('\t')
        if len(p)>max(iid,iy) and p[iy] in ('0','1'): meta[p[iid]]=int(p[iy])
cov={}
with open(COV) as f:
    for row in csv.DictReader(f,delimiter='\t'): cov.setdefault(row['species'],{})[row['sample']]=float(row['mean_cov'])
chunks=[]
for ch in pd.read_csv(MAT,sep='\t',chunksize=100000,na_values=['NA'],dtype={'site':str},low_memory=False):
    sc=ch['site'].to_numpy(); sp=pd.Series(sc).str.split('|',n=1).str[0].to_numpy()
    m=sp==s
    if m.any(): chunks.append(ch[m])
d=pd.concat(chunks)
cols=[c for c in d.columns if c!='site']; y=np.array([meta.get(c,-1) for c in cols]); keep=y>=0
names=[c for c,k in zip(cols,keep) if k]; y=y[keep]
arr=d[names].to_numpy(dtype=np.float32)
cs=np.array([cov.get(s,{}).get(nm,np.nan) for nm in names])
okc=~np.isnan(cs)&(cs>0); lc=np.log10(np.where(okc,cs,np.nan)); cal=0.25*np.nanstd(lc)
ci=np.where((y==1)&okc)[0]; ki=np.where((y==0)&okc)[0]
ci=ci[np.argsort(lc[ci])]; ki=ki[np.argsort(lc[ki])]
used=set(); pairs=[]
for i in ci:
    best=None; bd=1e18
    for j in ki:
        if j in used: continue
        dd=abs(lc[i]-lc[j])
        if dd<bd: bd=dd; best=j
    if best is not None and bd<=cal: used.add(best); pairs.append((i,best))
print('pairs',len(pairs))
midx=np.array([x for p in pairs for x in p]); ym=y[midx]
Ds=np.nan_to_num(arr[:,midx]); Ms=(~np.isnan(arr[:,midx])).astype(np.float32)
nc=Ms[:,ym==1].sum(1); nk=Ms[:,ym==0].sum(1)
sel=np.where((nc>=5)&(nk>=5))[0]; print('elig',len(sel))
rng=np.random.default_rng(9090); sel=rng.choice(sel,4000,replace=False)
Ds=Ds[sel]; Ms=Ms[sel]
NPERM=2000
Y=np.empty((len(ym),NPERM),dtype=np.float32)
for k in range(NPERM):
    p_=ym.copy(); rng.shuffle(p_); Y[:,k]=p_
N1=Ms.sum(1,keepdims=True); S1=Ds.sum(1,keepdims=True)
Tk=np.empty(NPERM); Mk=np.empty(NPERM)
for a in range(0,NPERM,500):
    Yc=Y[:,a:a+500]
    NC=Ms@Yc; SC=Ds@Yc; NC0=N1-NC; SC0=S1-SC
    ok=(NC>=5)&(NC0>=5)
    p1=np.divide(SC,2*NC,out=np.zeros_like(SC),where=NC>0); p0=np.divide(SC0,2*NC0,out=np.zeros_like(SC0),where=NC0>0)
    dd=p1-p0; w=(2*NC*NC0/np.maximum(NC+NC0,1))*ok; den=w.sum(0)
    Tk[a:a+500]=np.divide((w*dd*dd).sum(0),den,out=np.zeros_like(den),where=den>0)
    Mk[a:a+500]=np.divide((w*dd).sum(0),den,out=np.zeros_like(den),where=den>0)
q20,qbon=np.quantile(Tk,[0.20,1-0.05/31])
print('my q20 %.6f qbon %.6f  probe 0.001700 0.006956'%(q20,qbon))
d80=np.sqrt(qbon-q20); print('d80',d80,'probe 0.0725')
print('Tk mean %.5f sd %.5f  Mk mean %.5f sd %.5f'%(Tk.mean(),Tk.std(),Mk.mean(),Mk.std()))
print('P(Tk>=q20)',(Tk>=q20).mean(),' P(Tk>=qbon)',(Tk>=qbon).mean())
for m in [0.75,1.0,1.25]:
    delta=m*d80
    print(m,'with cross', (Tk+2*delta*Mk+delta*delta>=qbon).mean(), 'no cross', (Tk+delta*delta>=qbon).mean())
print('probe d80 formula uses probe qbon; at delta=d80 analytic shift=delta^2:')
Tprobe_obs=0.003556
