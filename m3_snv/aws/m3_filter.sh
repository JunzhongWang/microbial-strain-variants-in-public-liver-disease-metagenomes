#!/bin/bash
# M3 Loomba: GT-Pro raw -> parse(8列) -> 位点过滤(prev>=10%, MAF>=5%) -> 剂量矩阵
set -uo pipefail
P=/data/pipeline
D=/opt/m3/db/variants_main.covered.hq.snp_dict.tsv
GTP=/opt/m3/gtpro-src/GT_Pro
MINCOV=3      # 单样本单位点最小总覆盖度（低于此不判型，记 NA）
ALTPRES=0.2   # 判"携带 alt"的最低剂量
LOG=$P/filter.log
exec >> "$LOG" 2>&1
exec 9>$P/.filter.lock
flock -n 9 || { echo "已有过滤任务在跑"; exit 0; }
st(){ echo "[$(date '+%F %T')] $*"; }
sudo shutdown -c 2>/dev/null || true   # 取消任何待执行的自动关机

# STEP1: 每样本 parse + 过滤 -> parsed/<r>.dos.tsv.gz (site, dosage, cov)
st "STEP1 start"
rm -f $P/parsed/*.dos.tsv.gz
ls $P/results/*.sites.tsv.gz | sed 's/.*\///;s/\.sites\.tsv\.gz//' > $P/samples.txt
one(){
  local r=$1
  [ -s $P/parsed/$r.dos.tsv.gz ] && return 0
  zcat $P/results/$r.sites.tsv.gz > $P/parsed/$r.raw.tsv
  $GTP parse --dict $D --in $P/parsed/$r.raw.tsv --out $P/parsed/$r.full.tsv 2> $P/parsed/$r.err
  awk -v m=$MINCOV -v ap=$ALTPRES 'NR>1 && ($7+$8)>=m {cov=$7+$8; d=$8/cov; printf "%s|%s|%s>%s\t%.4f\t%d\n", $1,$2,$5,$6,d,cov}' $P/parsed/$r.full.tsv | gzip > $P/parsed/$r.dos.tsv.gz
  rm -f $P/parsed/$r.raw.tsv $P/parsed/$r.full.tsv
  if [ $(stat -c%s $P/parsed/$r.dos.tsv.gz 2>/dev/null || echo 0) -lt 1000 ]; then echo "FAIL $r"; rm -f $P/parsed/$r.dos.tsv.gz; fi
}
export -f one; export P D GTP MINCOV ALTPRES
cat $P/samples.txt | xargs -P 2 -I{} bash -c 'one {}'
st "STEP1 done: $(ls $P/parsed/*.dos.tsv.gz 2>/dev/null | wc -l)/86"

# STEP2: 跨样本位点 QC -> sites_pass.tsv (site, n_called, prevalence, maf)
st "STEP2 QC"
mkdir -p $P/matrix
zcat $P/parsed/*.dos.tsv.gz \
  | awk -v ap=$ALTPRES '{c[$1]++; s[$1]+=$2; alt[$1]+=($2>=ap)} END{for(k in c){m=s[k]/c[k]; f=alt[k]/c[k]; mm=(m<1-m)?m:1-m; if(f>=0.10 && mm>=0.05) printf "%s\t%d\t%.3f\t%.3f\n", k, c[k], f, mm}}' \
  > $P/matrix/sites_pass.tsv
st "STEP2 done: $(wc -l < $P/matrix/sites_pass.tsv) 位点通过过滤"

# STEP3: 每样本提取通过位点 -> <r>.mat.tsv
st "STEP3 matrix extract"
two(){ local r=$1
  zcat $P/parsed/$r.dos.tsv.gz | awk 'NR==FNR{p[$1];next}($1 in p){print $1"\t"$2}' $P/matrix/sites_pass.tsv - > $P/matrix/$r.mat.tsv
}
export -f two; export P
cat $P/samples.txt | xargs -P 2 -I{} bash -c 'two {}'
st "STEP3 done"

# STEP4: 组装矩阵（site x sample，缺失=NA）+ 物种覆盖度表
st "STEP4 assemble"
python3 - <<'PY'
import gzip, os, csv
P='/data/pipeline'
samples=[l.strip() for l in open(f'{P}/samples.txt') if l.strip()]
sites=[l.split('\t')[0] for l in open(f'{P}/matrix/sites_pass.tsv')]
d={}
for s in samples:
    dd={}
    for line in open(f'{P}/matrix/{s}.mat.tsv'):
        k,v=line.rstrip('\n').split('\t')
        dd[k]=v
    d[s]=dd
    os.remove(f'{P}/matrix/{s}.mat.tsv')
with gzip.open(f'{P}/matrix/loomba_dosage.tsv.gz','wt') as out:
    out.write('site\t'+'\t'.join(samples)+'\n')
    for k in sites:
        out.write(k+'\t'+'\t'.join(d[s].get(k,'NA') for s in samples)+'\n')
# 物种覆盖度代理
with open(f'{P}/matrix/species_cov.tsv','w') as out:
    out.write('sample\t'+'\t'.join(['species','mean_cov'])+'\n')
    for s in samples:
        agg={}
        with gzip.open(f'{P}/parsed/{s}.dos.tsv.gz','rt') as f:
            for line in f:
                k,_,cov=line.rstrip('\n').split('\t')
                sp=k.split('|')[0]
                a=agg.setdefault(sp,[0,0]); a[0]+=int(cov); a[1]+=1
        for sp,(cs,n) in sorted(agg.items()):
            out.write(f'{s}\t{sp}\t{cs/n:.2f}\n')
print('assemble done', len(samples), len(sites))
PY
st "ALL DONE: matrix=$P/matrix/loomba_dosage.tsv.gz"
sudo shutdown -h +30
