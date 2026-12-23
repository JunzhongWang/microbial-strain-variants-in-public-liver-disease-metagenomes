#!/bin/bash
# M3 EPoS (PRJEB55534) 分型流水线 —— ENA 直连下载版
# 输入 /data/pipeline/epos_runs.tsv: run<tab>url1<tab>url2
# 流程: wget(ENA fastq) → fastp → bowtie2 去宿主 → 双端合并 → GT-Pro genotype → 清理
set -uo pipefail
LOG=/data/pipeline/epos_run.log
exec >> "$LOG" 2>&1

exec 9>/data/pipeline/.epos_run.lock
if ! flock -n 9; then echo "[$(date '+%F %T')] 已有 EPoS 流水线在跑，退出"; exit 0; fi

st(){ echo "[$(date '+%F %T')] === $* ==="; }

GTP=/opt/m3/gtpro-src/GT_Pro
DB=/opt/m3/db/20190723_881species
DBF=/opt/m3/db/20190723_881species_optimized_db
HG=/opt/m3/db/GRCh38_noalt_as
P=/data/pipeline
JOBS=${JOBS:-2}
THREADS=${THREADS:-6}

st "WAIT resources"
for i in $(seq 1 60); do
  [ -s ${DBF}_kmer_index.bin ] && [ -s ${HG}.1.bt2 ] && break
  sleep 10
done
[ -s ${HG}.1.bt2 ] || { st "FATAL hg38 索引缺失（/opt/m3 未挂载？）"; exit 1; }
[ -d /data/pipeline ] || { st "FATAL /data 未挂载"; exit 1; }
st "resources ready"

mkdir -p $P/fq_epos $P/clean_epos $P/results_epos $P/done_epos

one(){
  local line="$1" r u1 u2
  IFS=$'\t' read -r r u1 u2 <<< "$line"
  [ -f $P/done_epos/$r.done ] && { st "SKIP $r"; return 0; }
  st "START $r"
  local log=$P/results_epos/$r.log

  if [ ! -s $P/fq_epos/${r}_1.fastq.gz ] || [ ! -s $P/fq_epos/${r}_2.fastq.gz ]; then
    for pair in "$u1 ${r}_1.fastq.gz" "$u2 ${r}_2.fastq.gz"; do
      set -- $pair
      aria2c -x 16 -s 16 -k 1M -q --allow-overwrite=true --auto-file-renaming=false \
             -d $P/fq_epos -o "$2" "$1" >> "$log" 2>&1
      if [ ! -s "$P/fq_epos/$2" ] || ! gzip -t "$P/fq_epos/$2" 2>/dev/null; then
        st "FAIL download $r $2"; rm -f "$P/fq_epos/$2"; return 1
      fi
    done
  fi

  # fastp 质控
  if [ ! -s $P/clean_epos/${r}_1.cl.fq.gz ] || [ ! -s $P/clean_epos/${r}_2.cl.fq.gz ]; then
    fastp -i $P/fq_epos/${r}_1.fastq.gz -I $P/fq_epos/${r}_2.fastq.gz \
          -o $P/clean_epos/${r}_1.cl.fq.gz -O $P/clean_epos/${r}_2.cl.fq.gz \
          -w 4 -q 20 -u 30 --detect_adapter_for_pe \
          -j $P/results_epos/$r.fastp.json -h $P/results_epos/$r.fastp.html >> "$log" 2>&1 \
      || { st "FAIL fastp $r"; return 1; }
  fi

  if [ ! -s $P/clean_epos/${r}_hf_1.fq.gz ] || [ ! -s $P/clean_epos/${r}_hf_2.fq.gz ]; then
    bowtie2 --mm -p ${THREADS} --very-fast -x "$HG" \
        -1 $P/clean_epos/${r}_1.cl.fq.gz -2 $P/clean_epos/${r}_2.cl.fq.gz \
        --un-conc-gz $P/clean_epos/${r}_hf_%.fq.gz -S /dev/null 2> $P/results_epos/$r.bt2.log \
      || bowtie2 --mm -p 3 --very-fast -x "$HG" \
        -1 $P/clean_epos/${r}_1.cl.fq.gz -2 $P/clean_epos/${r}_2.cl.fq.gz \
        --un-conc-gz $P/clean_epos/${r}_hf_%.fq.gz -S /dev/null 2>> $P/results_epos/$r.bt2.log \
      || { st "FAIL bowtie2 $r"; return 1; }
  fi
  [ -s $P/clean_epos/${r}_hf_1.fq.gz ] || { st "FAIL no-host-free-reads $r"; return 1; }

  if [ ! -s $P/results_epos/$r.sites.tsv.gz ]; then
    cat $P/clean_epos/${r}_hf_1.fq.gz $P/clean_epos/${r}_hf_2.fq.gz > $P/clean_epos/${r}_hf.fq.gz
    (
      flock -x 200
      sync; echo 1 > /proc/sys/vm/drop_caches 2>/dev/null
      zcat $P/clean_epos/${r}_hf.fq.gz | "$GTP" genotype -d "$DB" -t 12 2> $P/results_epos/$r.gtpro.log \
        | gzip -1 > $P/results_epos/$r.sites.tsv.gz
    ) 200>$P/.gtpro.lock || { st "FAIL gtpro $r"; return 1; }
    zcat $P/results_epos/$r.sites.tsv.gz | head -1 > /dev/null || { st "FAIL empty output $r"; return 1; }
  fi

  zcat $P/results_epos/$r.sites.tsv.gz | awk -v R=$r 'BEGIN{n=0;s=0}{n++;s+=$2}END{printf "%s\t%d\t%.2f\n",R,n,s/n}' >> $P/progress_epos.tsv
  rm -f $P/fq_epos/${r}_*.fastq.gz $P/clean_epos/${r}_*.fq.gz
  touch $P/done_epos/$r.done
  st "DONE $r"
}
export -f one st
export GTP DB HG THREADS P

st "PIPELINE start: $(grep -c . /data/pipeline/epos_runs.tsv) runs, JOBS=$JOBS THREADS=$THREADS"
tr -d '\r' < /data/pipeline/epos_runs.tsv | awk -F'\t' 'NF>=3' | xargs -P ${JOBS} -I{} bash -c 'one "{}"'
st "PIPELINE finished: $(ls $P/done_epos/*.done 2>/dev/null | wc -l) done"
st "RUN ALL DONE"
sudo shutdown -h +90   # driver 会取消；90 分钟兜底防空转
