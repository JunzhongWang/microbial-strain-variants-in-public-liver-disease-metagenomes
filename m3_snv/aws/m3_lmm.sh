#!/bin/bash
# M3 Loomba LMM: 等剂量矩阵就绪 -> 按物种分块 GEMMA LMM -> Bonferroni 汇总
# 注意: 本队列无公开的每样本 age/sex（cMD/ENA/论文补充表均无），v1 协变量仅物种覆盖度；
#       该偏离已记录 README。outcome: control=0, fatty_liver/cirrhosis=1（线性 LMM, 二元表型）
set -uo pipefail
P=/data/pipeline
GEMMA=/opt/m3/bin/gemma
LOG=$P/lmm.log
exec >> "$LOG" 2>&1
exec 9>$P/.lmm.lock
flock -n 9 || exit 0
st(){ echo "[$(date '+%F %T')] $*"; }

# 等待过滤完成（matrix 文件 > 10KB 且 filter.log 出现 ALL DONE）
for i in $(seq 1 720); do
  if [ -s $P/matrix/loomba_dosage.tsv.gz ] && [ $(stat -c%s $P/matrix/loomba_dosage.tsv.gz) -gt 10240 ] \
     && grep -q "ALL DONE" $P/filter.log 2>/dev/null; then break; fi
  sleep 30
done
[ -s $P/matrix/loomba_dosage.tsv.gz ] || { st "FATAL matrix 未生成"; exit 1; }
st "matrix ready"
# filter 跑完会预约 10 分钟后关机；LMM 要跑 1-2 小时，必须立刻取消
sudo shutdown -c 2>/dev/null || true
st "scheduled shutdown cancelled (if any)"

mkdir -p $P/lmm
# 样本表与物种覆盖度清洗（species_cov 有 86 个重复表头）
awk -F'\t' 'FNR==1 && NR>1 {next} {print}' $P/matrix/species_cov.tsv > $P/lmm/species_cov.clean.tsv

python3 - <<'PY'
import gzip, csv, os, subprocess, sys
P='/data/pipeline'; GEMMA='/opt/m3/bin/gemma'
samples=[]; sites=[]; vals={}
with gzip.open(f'{P}/matrix/loomba_dosage.tsv.gz','rt') as f:
    hdr=f.readline().rstrip('\n').split('\t'); samples=hdr[1:]
    for line in f:
        p=line.rstrip('\n').split('\t'); sites.append(p[0]); vals[p[0]]=p[1:]
print('samples',len(samples),'sites',len(sites))
meta={}
for line in open(f'{P}/metadata/loomba_samplesheet.tsv'):
    p=line.rstrip('\n').split('\t')
    if p[0]=='sample_id': continue
    meta[p[0]]=int(p[5])          # outcome_binary
cov={}
for line in open(f'{P}/lmm/species_cov.clean.tsv'):
    p=line.rstrip('\n').split('\t')
    if p[0] in ('sample',''): continue
    cov.setdefault(p[1],{})[p[0]]=float(p[2])
# 按物种分块
blocks={}
for s in sites: blocks.setdefault(s.split('|')[0], []).append(s)
blocks={k:v for k,v in blocks.items() if len(v)>=20}
blocks=sorted(blocks.items(), key=lambda x:-len(x[1]))
print('species blocks:', len(blocks))
res=open(f'{P}/lmm/lmm_results.tsv','w')
res.write('species\tsite\tn\taf\tbeta\tse\tp_wald\n')
ntested=0
for si,(sp,sp_sites) in enumerate(blocks):
    pres=[s for s in samples if cov.get(sp,{}).get(s,0)>=0.5]
    if len(pres)<30: continue
    # 基因型块: 样本 × 位点, NA 用块内均值填充
    cols={s:[] for s in pres}
    keep=[]
    for st in sp_sites:
        row=vals[st]
        v=[row[samples.index(s)] for s in pres]
        num=[float(x) for x in v if x!='NA']
        if len(num) < 0.8*len(pres): continue      # >=80% 样本有基因型才检验
        mu=sum(num)/len(num)
        v=[mu if x=='NA' else x for x in v]
        for i,s in enumerate(pres): cols[s].append(v[i])
        keep.append(st)
    if len(keep)<20: continue
    G=open(f'{P}/lmm/G.txt','w')
    for s in pres: G.write(' '.join(cols[s])+'\n')
    G.close()
    Pp=open(f'{P}/lmm/P.txt','w')
    Cc=open(f'{P}/lmm/C.txt','w')
    for s in pres:
        Pp.write(f'{meta[s]}\n'); Cc.write(f'1\t{cov[sp][s]:.4f}\n')
    Pp.close(); Cc.close()
    os.chdir(f'{P}/lmm')
    r1=subprocess.run([GEMMA,'-g','G.txt','-p','P.txt','-c','C.txt','-gk','1','-o',f'k_{sp}'],
                      capture_output=True,text=True)
    kfile=f'{P}/lmm/output/k_{sp}.cXX.txt'
    if not os.path.exists(kfile):
        print('gk FAIL', sp, r1.stderr[-200:]); continue
    r2=subprocess.run([GEMMA,'-g','G.txt','-p','P.txt','-c','C.txt','-k',kfile,'-lmm','1','-o',f'lmm_{sp}'],
                      capture_output=True,text=True)
    lf=f'{P}/lmm/output/lmm_{sp}.txt'
    if not os.path.exists(lf):
        print('lmm FAIL', sp, r2.stderr[-200:]); continue
    n=len(pres)
    with open(lf) as f:
        hdr=f.readline().rstrip('\n').split('\t')
        try:
            i_rs=hdr.index('rs'); i_af=hdr.index('af'); i_b=hdr.index('beta'); i_se=hdr.index('se'); i_pw=hdr.index('p_wald')
        except ValueError:
            continue
        for line in f:
            p=line.rstrip('\n').split('\t')
            try:
                res.write(f"{sp}\t{p[i_rs]}\t{n}\t{p[i_af]}\t{p[i_b]}\t{p[i_se]}\t{p[i_pw]}\n")
                ntested+=1
            except (ValueError,IndexError): continue
    if (si+1)%20==0:
        res.flush(); print(f'blocks {si+1}/{len(blocks)} tested={ntested}')
res.close()
# Bonferroni
tot=ntested
with open(f'{P}/lmm/lmm_results.tsv') as f, open(f'{P}/lmm/bonferroni_sig.tsv','w') as out:
    out.write('species\tsite\tn\taf\tbeta\tse\tp_wald\tp_bonf\n')   # Bonferroni across all tested sites
    for line in f:
        if line.startswith('species'): continue
        p=line.rstrip('\n').split('\t')
        pw=float(p[6]); pb=pw*tot
        p.append(f'{pb:.3e}')
        if pb<=0.05: out.write('\t'.join(p)+'\n')
print(f'DONE: tested={tot}')
PY
st "LMM ALL DONE"
sudo shutdown -h +30
