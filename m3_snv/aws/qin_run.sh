#!/bin/bash
# M3 Qin 全量流水线（幂等版，可随 Spot 中断重跑）
# 流程: prefetch → fasterq-dump → fastp → bowtie2 去宿主 → 双端合并 → GT-Pro(stdout 管线) → 汇总
set -uo pipefail
LOG=/opt/pipeline/pipeline_qin.log
exec >> "$LOG" 2>&1

exec 9>/opt/pipeline/.run.lock
if ! flock -n 9; then echo "[$(date '+%F %T')] 已有流水线在跑，退出"; exit 0; fi

st(){ echo "[$(date '+%F %T')] === $* ==="; }

GTP=/opt/m3/gtpro-src/GT_Pro
DB=/opt/m3/db/20190723_881species
DBF=/opt/m3/db/20190723_881species_optimized_db
HG=/opt/m3/db/GRCh38_noalt_as
P=/data/pipeline
JOBS=${JOBS:-2}        # 2 个 worker
THREADS=${THREADS:-6}  # 每个 worker 的 bowtie2/fastp 线程（GT-Pro 实测 RSS 53GB 为 mmap 索引，勿按 22GB 估）

# ---------- 0. 等资源（DB/hg38 在旧 250GB 盘上，挂载可能晚于开机）----------
st "WAIT resources"
for i in $(seq 1 60); do
  [ -s ${DBF}_kmer_index.bin ] && [ -s ${HG}.1.bt2 ] && break
  sleep 10
done
[ -s ${DBF}_kmer_index.bin ] || { st "FATAL GT-Pro DB 缺失"; exit 1; }
[ -s ${HG}.1.bt2 ] || { st "FATAL hg38 索引缺失"; exit 1; }
[ -d /data/pipeline ] || { st "FATAL scratch 盘未挂载"; exit 1; }
st "resources ready"

mkdir -p $P/{sra,fq,clean,results,done,tmp}
[ -f /opt/m3/db/.optimized ] || {
  st "GT-Pro optimize(一次性)"
  cd /opt/m3/db && timeout 7200 "$GTP" optimize -d "$DB" -i /opt/m3/gtpro-src/test/SRR413665_2.fastq.gz \
    && touch /opt/m3/db/.optimized && st "optimize OK" \
    || st "optimize 失败，继续(变慢不影响正确性)"
}

# ---------- 单样本 ----------
one(){
  local r=$1
  [ -f $P/done/$r.done ] && { st "SKIP $r"; return 0; }
  st "START $r"
  local log=$P/results/$r.log

  # 1) 下载 + 解压
  if [ ! -s $P/fq/${r}_1.fastq.gz ] || [ ! -s $P/fq/${r}_2.fastq.gz ]; then
    prefetch --max-size 60G -O $P/sra "$r" > "$log" 2>&1 || { st "FAIL prefetch $r"; return 1; }
    fasterq-dump --threads 4 --temp $P/tmp -O $P/fq "$r" >> "$log" 2>&1 || { st "FAIL fasterq $r"; return 1; }
    pigz -p 4 -f $P/fq/${r}_1.fastq $P/fq/${r}_2.fastq
    rm -rf $P/sra/$r
  fi

  # 2) fastp 质控
  if [ ! -s $P/clean/${r}_1.cl.fq.gz ] || [ ! -s $P/clean/${r}_2.cl.fq.gz ]; then
    fastp -i $P/fq/${r}_1.fastq.gz -I $P/fq/${r}_2.fastq.gz \
          -o $P/clean/${r}_1.cl.fq.gz -O $P/clean/${r}_2.cl.fq.gz \
          -w 4 -q 20 -u 30 --detect_adapter_for_pe \
          -j $P/results/$r.fastp.json -h $P/results/$r.fastp.html >> "$log" 2>&1 \
      || { st "FAIL fastp $r"; return 1; }
  fi

  # 3) 去宿主
  if [ ! -s $P/clean/${r}_hf_1.fq.gz ] || [ ! -s $P/clean/${r}_hf_2.fq.gz ]; then
    bowtie2 --mm -p ${THREADS} --very-fast -x "$HG" \
        -1 $P/clean/${r}_1.cl.fq.gz -2 $P/clean/${r}_2.cl.fq.gz \
        --un-conc-gz $P/clean/${r}_hf_%.fq.gz -S /dev/null 2> $P/results/$r.bt2.log \
      || bowtie2 --mm -p 3 --very-fast -x "$HG" \
        -1 $P/clean/${r}_1.cl.fq.gz -2 $P/clean/${r}_2.cl.fq.gz \
        --un-conc-gz $P/clean/${r}_hf_%.fq.gz -S /dev/null 2>> $P/results/$r.bt2.log \
        || { st "FAIL bowtie2 $r"; return 1; }
  fi
  [ -s $P/clean/${r}_hf_1.fq.gz ] || { st "FAIL no-host-free-reads $r"; return 1; }

  # 4) 双端合并 → GT-Pro（stdout 管线，绕开 -o 大输出写盘 bug；全局锁保证内存不超）
  if [ ! -s $P/results/$r.sites.tsv.gz ]; then
    cat $P/clean/${r}_hf_1.fq.gz $P/clean/${r}_hf_2.fq.gz > $P/clean/${r}_hf.fq.gz
    (
      flock -x 200
      sync; echo 1 > /proc/sys/vm/drop_caches 2>/dev/null
      zcat $P/clean/${r}_hf.fq.gz | "$GTP" genotype -d "$DB" -t 12 2> $P/results/$r.gtpro.log \
        | gzip -1 > $P/results/$r.sites.tsv.gz
    ) 200>$P/.gtpro.lock || { st "FAIL gtpro $r"; return 1; }
    zcat $P/results/$r.sites.tsv.gz | head -1 > /dev/null || { st "FAIL empty output $r"; return 1; }
  fi

  # 5) 统计 + 清理
  zcat $P/results/$r.sites.tsv.gz | awk -v R=$r 'BEGIN{n=0;s=0}{n++;s+=$2}END{printf "%s\t%d\t%.2f\n",R,n,s/n}' >> $P/progress.tsv
  rm -f $P/fq/${r}_*.fastq.gz $P/clean/${r}_*.fq.gz
  touch $P/done/$r.done
  st "DONE $r"
}
export -f one st
export GTP DB HG THREADS P

# ---------- 并发执行 ----------
st "PIPELINE start: $(wc -w < /opt/pipeline/qin_runs.txt) runs, JOBS=$JOBS THREADS=$THREADS"
tr -d '\r' < /opt/pipeline/qin_runs.txt | grep -v '^$' | xargs -P ${JOBS} -I{} bash -c 'one {}'
st "PIPELINE finished: $(ls $P/done/*.done 2>/dev/null | wc -l) done"
st "ALL DONE"
sudo shutdown -h +30
