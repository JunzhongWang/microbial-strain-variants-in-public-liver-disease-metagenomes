#!/bin/bash
# M3 EPoS stage1: GT-Pro raw -> parse(8列) -> 位点过滤(prev>=10%, MAF>=5%) -> 每样本提取
# 与 Qin 版差异：独立目录 parsed_epos/ 与 matrix/epos/，只认 results_epos/ 与 epos_runs.txt
set -uo pipefail
P=/data/pipeline
D=/opt/m3/db/variants_main.covered.hq.snp_dict.tsv
GTP=/opt/m3/gtpro-src/GT_Pro
MINCOV=3
ALTPRES=0.2
LOG=$P/filter_epos.log
exec >> "$LOG" 2>&1
exec 9>$P/.filter_epos.lock
flock -n 9 || { echo "已有 EPoS 过滤任务在跑"; exit 0; }
st(){ echo "[$(date '+%F %T')] $*"; }

mkdir -p $P/parsed_epos $P/matrix/epos

st "STEP1 start"
awk -F'\t' '{print $1}' $P/epos_runs.tsv | awk 'NF' > $P/samples_epos.txt
missing=0
while read r; do
  [ -s $P/results_epos/$r.sites.tsv.gz ] || { echo "NORESULT $r"; missing=$((missing+1)); }
done < $P/samples_epos.txt
st "STEP1 input: $(wc -l < $P/samples_epos.txt) runs, missing_results=$missing"

one(){
  local r=$1
  [ -s $P/parsed_epos/$r.dos.tsv.gz ] && return 0
  [ -s $P/results_epos/$r.sites.tsv.gz ] || return 1
  zcat $P/results_epos/$r.sites.tsv.gz > $P/parsed_epos/$r.raw.tsv
  $GTP parse --dict $D --in $P/parsed_epos/$r.raw.tsv --out $P/parsed_epos/$r.full.tsv 2> $P/parsed_epos/$r.err
  awk -v m=$MINCOV -v ap=$ALTPRES 'NR>1 && ($7+$8)>=m {cov=$7+$8; d=$8/cov; printf "%s|%s|%s>%s\t%.4f\t%d\n", $1,$2,$5,$6,d,cov}' $P/parsed_epos/$r.full.tsv | gzip > $P/parsed_epos/$r.dos.tsv.gz
  rm -f $P/parsed_epos/$r.raw.tsv $P/parsed_epos/$r.full.tsv
  if [ $(stat -c%s $P/parsed_epos/$r.dos.tsv.gz 2>/dev/null || echo 0) -lt 1000 ]; then echo "FAIL $r"; rm -f $P/parsed_epos/$r.dos.tsv.gz; fi
}
export -f one; export P D GTP MINCOV ALTPRES
cat $P/samples_epos.txt | xargs -P 2 -I{} bash -c 'one {}'
st "STEP1 done: $(ls $P/parsed_epos/*.dos.tsv.gz 2>/dev/null | wc -l)/$(wc -l < $P/samples_epos.txt)"

st "STEP2 QC"
zcat $P/parsed_epos/*.dos.tsv.gz \
  | awk -v ap=$ALTPRES '{c[$1]++; s[$1]+=$2; alt[$1]+=($2>=ap)} END{for(k in c){m=s[k]/c[k]; f=alt[k]/c[k]; mm=(m<1-m)?m:1-m; if(f>=0.10 && mm>=0.05) printf "%s\t%d\t%.3f\t%.3f\n", k, c[k], f, mm}}' \
  > $P/matrix/epos/sites_pass_epos.tsv
st "STEP2 done: $(wc -l < $P/matrix/epos/sites_pass_epos.tsv) 位点通过过滤"

st "STEP3 matrix extract"
two(){ local r=$1
  zcat $P/parsed_epos/$r.dos.tsv.gz | awk 'NR==FNR{p[$1];next}($1 in p){print $1"\t"$2}' $P/matrix/epos/sites_pass_epos.tsv - > $P/matrix/epos/$r.mat.tsv
}
export -f two; export P
cat $P/samples_epos.txt | xargs -P 2 -I{} bash -c 'two {}'
st "EPOS STAGE1 ALL DONE"
