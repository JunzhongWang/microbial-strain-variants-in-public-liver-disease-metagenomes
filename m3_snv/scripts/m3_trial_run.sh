#!/bin/bash
# M3 SNV 试跑主流程（服务器端执行，已修包名/权限/输出格式问题）
# 流程：prefetch → fasterq-dump → pigz → fastp → bowtie2 去宿主 → GT-Pro genotype → 汇总
set -uo pipefail
LOG=/opt/m3/trial.log
exec >> "$LOG" 2>&1

# 单实例锁：防止重复启动导致并发抢内存
exec 9>/opt/m3/.run.lock
if ! flock -n 9; then
  echo "[$(date '+%H:%M:%S')] 已有实例在运行，本次退出"
  exit 1
fi

st(){ echo "[$(date '+%H:%M:%S')] === $* ==="; }

GTP=/opt/m3/gtpro-src/GT_Pro
DB=/opt/m3/db/20190723_881species      # GT-Pro -d 参数（程序自动拼 _optimized_db_*.bin）
DBF=/opt/m3/db/20190723_881species_optimized_db   # 实际文件名前缀（用于存在性检查）
HG=/opt/m3/db/GRCh38_noalt_as
RUNS="${RUNS:-ERR527186 ERR527091 ERR528741}"   # 首批 3 个（已过 QC）；全量另设 RUNS 环境变量
THREADS=${THREADS:-4}   # --mm + 4线程实测峰值11GB，6线程会超30GB
JOBS=${JOBS:-1}   # gt_pro 单进程约 22GB 内存，32GB 机器只能串行

mkdir -p /opt/m3/{sra,fq,clean,results,tmp}

# ---------- 0. 等前置资源就绪 ----------
st "WAIT for DB + hg38"
for i in $(seq 1 180); do
  ok=1
  [ -s ${DBF}_kmer_index.bin ] || ok=0
  [ -s ${DBF}_snps.bin ] || ok=0
  [ -s /opt/m3/db/variants_main.covered.hq.snp_dict.tsv ] || ok=0
  [ -s ${HG}.1.bt2 ] || ok=0
  [ $ok -eq 1 ] && break
  sleep 20
done
[ -s ${HG}.1.bt2 ] || { st "FATAL hg38 索引缺失"; exit 1; }
[ -s ${DBF}_kmer_index.bin ] || { st "FATAL GT-Pro DB 缺失"; exit 1; }
st "resources ready"

# ---------- 1. GT-Pro optimize（一次性，失败不阻断）----------
if [ ! -f /opt/m3/db/.optimized ]; then
  st "GT-Pro optimize"
  cd /opt/m3/db
  if timeout 7200 "$GTP" optimize -d "$DB" -i /opt/m3/gtpro-src/test/SRR413665_2.fastq.gz; then
    touch /opt/m3/db/.optimized
    st "optimize OK"
  else
    st "optimize 失败/超时，继续（变慢但不影响正确性）"
  fi
fi

# ---------- 2. 单样本管线 ----------
one(){
  local r=$1
  cd /opt/m3
  [ -f results/$r.done ] && { st "SKIP $r"; return 0; }
  st "START $r"

  if [ ! -s fq/${r}_1.fastq.gz ] || [ ! -s fq/${r}_2.fastq.gz ]; then
    prefetch --max-size 60G -O /opt/m3/sra "$r" > results/$r.log 2>&1 \
      || { st "FAIL prefetch $r"; return 1; }
    fasterq-dump --threads 4 --temp /opt/m3/tmp -O /opt/m3/fq "$r" >> results/$r.log 2>&1 \
      || { st "FAIL fasterq $r"; return 1; }
    pigz -p 4 -f fq/${r}_1.fastq fq/${r}_2.fastq
    rm -rf sra/$r
  fi

  if [ -s clean/${r}_1.cl.fq.gz ] && [ -s clean/${r}_2.cl.fq.gz ]; then
    st "SKIP fastp (已有 clean) $r"
  else
  fastp -i fq/${r}_1.fastq.gz -I fq/${r}_2.fastq.gz \
        -o clean/${r}_1.cl.fq.gz -O clean/${r}_2.cl.fq.gz \
        -w 4 -q 20 -u 30 --detect_adapter_for_pe \
        -j results/${r}.fastp.json -h results/${r}.fastp.html >> results/$r.log 2>&1 \
    || { st "FAIL fastp $r"; return 1; }
  fi

  if [ -s clean/${r}_hf_1.fq.gz ] && [ -s clean/${r}_hf_2.fq.gz ]; then
    st "SKIP bowtie2 (已有去宿主结果) $r"
  elif ! bowtie2 --mm -p ${THREADS} --very-fast -x "$HG" \
      -1 clean/${r}_1.cl.fq.gz -2 clean/${r}_2.cl.fq.gz \
      --un-conc-gz clean/${r}_hf_%.fq.gz -S /dev/null 2> results/${r}.bt2.log; then
    st "bowtie2 首轮失败，降到2线程重试 $r"
    bowtie2 --mm -p 3 --very-fast -x "$HG" \
      -1 clean/${r}_1.cl.fq.gz -2 clean/${r}_2.cl.fq.gz \
      --un-conc-gz clean/${r}_hf_%.fq.gz -S /dev/null 2>> results/${r}.bt2.log \
      || { st "FAIL bowtie2 $r"; return 1; }
  fi
  [ -s clean/${r}_hf_1.fq.gz ] || { st "FAIL no-host-free-reads $r"; return 1; }

  sudo sh -c "sync; echo 1 > /proc/sys/vm/drop_caches" 2>/dev/null
  cd /opt/m3/results
  "$GTP" genotype -d "$DB" -t 8 -f \
      /opt/m3/clean/${r}_hf_1.fq.gz /opt/m3/clean/${r}_hf_2.fq.gz \
      >> /opt/m3/results/$r.gtpro.log 2>&1 \
    || { st "FAIL gtpro $r"; return 1; }

  cd /opt/m3
  rm -f fq/${r}_*.fastq.gz clean/${r}_*.fq.gz
  touch results/$r.done
  st "DONE $r"
}
export -f one st
export GTP DB HG THREADS

# ---------- 3. 并发执行 ----------
st "PIPELINE start: $(echo $RUNS | wc -w) samples, JOBS=$JOBS THREADS=$THREADS"
echo $RUNS | tr ' ' '\n' | xargs -P ${JOBS} -I{} bash -c 'one {}'
st "PIPELINE finished"

# ---------- 4. 汇总（GT-Pro 原始输出是两列：Genotype 编码 + Count）----------
st "SUMMARIZE"
python3 - <<'PY'
import subprocess, glob, os, csv, sys

rows = []
files = sorted(glob.glob('/opt/m3/results/*__gtpro__*.tsv.*'))
for f in files:
    sample = os.path.basename(f).split('_hf_1')[0].split('__')[0]
    opener = subprocess.Popen(['lz4', '-dc', f], stdout=subprocess.PIPE, text=True)
    n_lines = 0; covered = 0; total = 0; species = set()
    for line in opener.stdout:
        p = line.rstrip('\n').split('\t')
        if len(p) < 2:
            continue
        try:
            cnt = int(p[1])
        except ValueError:
            continue
        n_lines += 1
        if cnt > 0:
            covered += 1
            total += cnt
        species.add(p[0][:6])
    opener.wait()
    rows.append([sample, n_lines, covered,
                 round(covered / max(n_lines, 1) * 100, 2),
                 round(total / max(covered, 1), 2),
                 len(species)])

out = '/opt/m3/results/summary.tsv'
with open(out, 'w', newline='') as fh:
    w = csv.writer(fh, delimiter='\t')
    w.writerow(['sample', 'sites_total', 'sites_covered', 'pct_covered', 'mean_depth_covered', 'n_species'])
    w.writerows(rows)
print(open(out).read())
PY

st "ALL DONE — /opt/m3/results/summary.tsv"
# 完成后 1 小时自动关机兜底（结果在 EBS 上不会丢）
sudo shutdown -h +60
