#!/bin/bash
# 单样本补跑脚本（专用于 fasterq 失败样本，如 ERR527173）
# 刻意不改 qin_run.sh：本脚本独立存在，只处理 $1 指定的一个 run，完成后写 done 标记并追加 progress.tsv
# 复用 qin_run.sh 第 41-93 行的完全相同步骤与参数（-t 12 / THREADS=6 / --very-fast / drop_caches / 全局 gtpro 锁）
set -uo pipefail
R="${1:?用法: qin_retry_one.sh <RUN_ID>}"
LOG=/opt/pipeline/pipeline_retry.log
exec >> "$LOG" 2>&1

st(){ echo "[$(date '+%F %T')] === $* ==="; }

GTP=/opt/m3/gtpro-src/GT_Pro
DB=/opt/m3/db/20190723_881species
HG=/opt/m3/db/GRCh38_noalt_as
P=/data/pipeline
THREADS=${THREADS:-6}

[ -f $P/done/$R.done ] && { st "SKIP $R 已有 done 标记"; exit 0; }

st "RETRY START $R"
rlog=$P/results/$R.retry.log
mkdir -p $P/{sra,fq,clean,results,done,tmp}

# 1) 下载 + 解压（显式传入 .sra 路径，绕开 fasterq 对 NCBI 外部服务的调用）
if [ ! -s $P/fq/${R}_1.fastq.gz ] || [ ! -s $P/fq/${R}_2.fastq.gz ]; then
  if [ ! -s $P/sra/$R/$R.sra ]; then
    st "prefetch $R（本地无 .sra，需重新下载）"
    prefetch --max-size 60G -O $P/sra "$R" > "$rlog" 2>&1 || { st "FAIL prefetch $R"; exit 1; }
  fi
  st "fasterq-dump $R（本地 .sra，显式路径）"
  fasterq-dump --threads 4 --temp $P/tmp -O $P/fq "$P/sra/$R/$R.sra" >> "$rlog" 2>&1 \
    || { st "FAIL fasterq $R"; exit 1; }
  # fasterq 输出可能落在 /data/pipeline/fq 下，命名随 layout 变化，做一次归位
  shopt -s nullglob
  if [ ! -s $P/fq/${R}_1.fastq ] && [ -s $P/fq/${R}.fastq ]; then
    mv $P/fq/${R}.fastq $P/fq/${R}_1.fastq
  fi
  [ -s $P/fq/${R}_1.fastq ] && [ -s $P/fq/${R}_2.fastq ] || { st "FAIL fasterq-output-missing $R"; exit 1; }
  pigz -p 4 -f $P/fq/${R}_1.fastq $P/fq/${R}_2.fastq || { st "FAIL pigz $R"; exit 1; }
  rm -rf $P/sra/$R
fi
st "fq 就绪 $R"

# 2) fastp
if [ ! -s $P/clean/${R}_1.cl.fq.gz ] || [ ! -s $P/clean/${R}_2.cl.fq.gz ]; then
  fastp -i $P/fq/${R}_1.fastq.gz -I $P/fq/${R}_2.fastq.gz \
        -o $P/clean/${R}_1.cl.fq.gz -O $P/clean/${R}_2.cl.fq.gz \
        -w 4 -q 20 -u 30 --detect_adapter_for_pe \
        -j $P/results/$R.fastp.json -h $P/results/$R.fastp.html >> "$rlog" 2>&1 \
    || { st "FAIL fastp $R"; exit 1; }
fi

# 3) 去宿主
if [ ! -s $P/clean/${R}_hf_1.fq.gz ] || [ ! -s $P/clean/${R}_hf_2.fq.gz ]; then
  bowtie2 --mm -p ${THREADS} --very-fast -x "$HG" \
      -1 $P/clean/${R}_1.cl.fq.gz -2 $P/clean/${R}_2.cl.fq.gz \
      --un-conc-gz $P/clean/${R}_hf_%.fq.gz -S /dev/null 2> $P/results/$R.bt2.log \
    || bowtie2 --mm -p 3 --very-fast -x "$HG" \
      -1 $P/clean/${R}_1.cl.fq.gz -2 $P/clean/${R}_2.cl.fq.gz \
      --un-conc-gz $P/clean/${R}_hf_%.fq.gz -S /dev/null 2>> $P/results/$R.bt2.log \
    || { st "FAIL bowtie2 $R"; exit 1; }
fi
[ -s $P/clean/${R}_hf_1.fq.gz ] || { st "FAIL no-host-free-reads $R"; exit 1; }

# 4) 双端合并 → GT-Pro（与主流水线共用 .gtpro.lock，保证同一时刻只有一路 gt_pro）
if [ ! -s $P/results/$R.sites.tsv.gz ]; then
  cat $P/clean/${R}_hf_1.fq.gz $P/clean/${R}_hf_2.fq.gz > $P/clean/${R}_hf.fq.gz
  (
    flock -x 200
    sync; echo 1 > /proc/sys/vm/drop_caches 2>/dev/null
    zcat $P/clean/${R}_hf.fq.gz | "$GTP" genotype -d "$DB" -t 12 2> $P/results/$R.gtpro.log \
      | gzip -1 > $P/results/$R.sites.tsv.gz
  ) 200>$P/.gtpro.lock || { st "FAIL gtpro $R"; exit 1; }
  gzip -t "$P/results/$R.sites.tsv.gz" || { st "FAIL empty output $R"; exit 1; }
fi

# 5) 统计 + 清理
zcat $P/results/$R.sites.tsv.gz | awk -v R=$R 'BEGIN{n=0;s=0}{n++;s+=$2}END{printf "%s\t%d\t%.2f\n",R,n,s/n}' >> $P/progress.tsv
rm -f $P/fq/${R}_*.fastq.gz $P/clean/${R}_*.fq.gz
touch $P/done/$R.done
st "DONE $R (retry)"
st "retry 后 done 总数: $(ls $P/done/*.done | wc -l)"
