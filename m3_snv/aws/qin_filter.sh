#!/bin/bash
# M3 Qin stage1: GT-Pro raw -> parse(8列) -> 位点过滤(prev>=10%, MAF>=5%) -> 每样本通过位点提取
# 与 Loomba 版差异：独立目录 parsed_qin/ 与 matrix/qin/，不触碰 Loomba 任何产物；
# 不组装全矩阵（stage2 负责）；STEP1 输入严格限定 qin_runs.txt（results/ 里混有 Loomba 314+86）
set -uo pipefail
P=/data/pipeline
D=/opt/m3/db/variants_main.covered.hq.snp_dict.tsv
GTP=/opt/m3/gtpro-src/GT_Pro
MINCOV=3      # 单样本单位点最小总覆盖度
ALTPRES=0.2   # 判"携带 alt"的最低剂量
LOG=$P/filter_qin.log
exec >> "$LOG" 2>&1
exec 9>$P/.filter_qin.lock
flock -n 9 || { echo "已有过滤任务在跑"; exit 0; }
st(){ echo "[$(date '+%F %T')] $*"; }
sudo shutdown -c 2>/dev/null || true   # 取消任何待执行的自动关机

mkdir -p $P/parsed_qin $P/matrix/qin

# STEP1: 每样本 parse + 过滤 -> parsed_qin/<r>.dos.tsv.gz (site, dosage, cov)
st "STEP1 start"
sed 's/[[:space:]].*//' $P/qin_runs.txt | awk 'NF' > $P/samples_qin.txt
missing=0
while read r; do
  [ -s $P/results/$r.sites.tsv.gz ] || { echo "NORESULT $r"; missing=$((missing+1)); }
done < $P/samples_qin.txt
st "STEP1 input: $(wc -l < $P/samples_qin.txt) runs, missing_results=$missing"
one(){
  local r=$1
  [ -s $P/parsed_qin/$r.dos.tsv.gz ] && return 0
  zcat $P/results/$r.sites.tsv.gz > $P/parsed_qin/$r.raw.tsv
  $GTP parse --dict $D --in $P/parsed_qin/$r.raw.tsv --out $P/parsed_qin/$r.full.tsv 2> $P/parsed_qin/$r.err
  awk -v m=$MINCOV -v ap=$ALTPRES 'NR>1 && ($7+$8)>=m {cov=$7+$8; d=$8/cov; printf "%s|%s|%s>%s\t%.4f\t%d\n", $1,$2,$5,$6,d,cov}' $P/parsed_qin/$r.full.tsv | gzip > $P/parsed_qin/$r.dos.tsv.gz
  rm -f $P/parsed_qin/$r.raw.tsv $P/parsed_qin/$r.full.tsv
  if [ $(stat -c%s $P/parsed_qin/$r.dos.tsv.gz 2>/dev/null || echo 0) -lt 1000 ]; then echo "FAIL $r"; rm -f $P/parsed_qin/$r.dos.tsv.gz; fi
}
export -f one; export P D GTP MINCOV ALTPRES
cat $P/samples_qin.txt | xargs -P 2 -I{} bash -c 'one {}'
st "STEP1 done: $(ls $P/parsed_qin/*.dos.tsv.gz 2>/dev/null | wc -l)/$(wc -l < $P/samples_qin.txt)"

# STEP2: 跨样本位点 QC -> sites_pass_qin.tsv (site, n_called, prevalence, maf)
st "STEP2 QC"
zcat $P/parsed_qin/*.dos.tsv.gz \
  | awk -v ap=$ALTPRES '{c[$1]++; s[$1]+=$2; alt[$1]+=($2>=ap)} END{for(k in c){m=s[k]/c[k]; f=alt[k]/c[k]; mm=(m<1-m)?m:1-m; if(f>=0.10 && mm>=0.05) printf "%s\t%d\t%.3f\t%.3f\n", k, c[k], f, mm}}' \
  > $P/matrix/qin/sites_pass_qin.tsv
st "STEP2 done: $(wc -l < $P/matrix/qin/sites_pass_qin.tsv) 位点通过过滤"

# STEP3: 每样本提取通过位点 -> matrix/qin/<r>.mat.tsv（stage2 组装后删除）
st "STEP3 matrix extract"
two(){ local r=$1
  zcat $P/parsed_qin/$r.dos.tsv.gz | awk 'NR==FNR{p[$1];next}($1 in p){print $1"\t"$2}' $P/matrix/qin/sites_pass_qin.tsv - > $P/matrix/qin/$r.mat.tsv
}
export -f two; export P
cat $P/samples_qin.txt | xargs -P 2 -I{} bash -c 'two {}'
st "STEP3 done"
st "ALL DONE stage1"
sudo shutdown -h +60   # stage2 驱动就绪后会取消；60 分钟兜底防空转烧钱
