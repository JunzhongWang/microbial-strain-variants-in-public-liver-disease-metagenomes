#!/bin/bash
# Zheng 2019 (PRJNA505228) ENA 下载脚本 —— 单点控制：WorkBuddy 会话 2026-11-09-13-06-57
# 前置条件：EPoS 流水线已完成取回（done_epos=173），实例 running，/data 已挂载，aria2c 可用
# 运行方式：nohup bash /data/pipeline/zheng_download.sh > /data/pipeline/zheng_download_driver.log 2>&1 &
set -u
P=/data/pipeline
Z=$P/fq_zheng
LOG=$P/zheng_download.log

exec 9>$P/zheng_download.lock
flock -n 9 || { echo "[zheng] another instance holds the lock, exit"; exit 1; }

mkdir -p $Z
# 1) 拉 run 表（含 ftp 路径与 md5）
curl -s "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJNA505228&result=read_run&fields=run_accession,fastq_ftp,fastq_md5,fastq_bytes&format=tsv&limit=0" -o $P/zheng_runs.tsv
N=$(tail -n +2 $P/zheng_runs.tsv | wc -l)
echo "[zheng $(date -u)] total runs: $N"

# 2) 生成 URL 列表（R1/R2 分号分隔展开）
# 注意：ENA 新版 filereport 的 fastq_ftp 不带协议前缀（ftp.sra.ebi.ac.uk/...），
# aria2c 会报 "Unrecognized URI" 直接退出（2026-11-24 实测踩坑），必须补 https://
tail -n +2 $P/zheng_runs.tsv | awk -F'\t' '{n=split($2,a,";"); for(i=1;i<=n;i++) if(a[i]!=""){u=a[i]; if(u !~ /^https?:\/\//) u="https://" u; print u}}' > $Z/urls.txt
echo "[zheng] url lines: $(wc -l < $Z/urls.txt)"

# 3) aria2 断点续传下载
# 参数口径（2026-11-24 实测）：ENA 按连接给带宽（单流 ~2.6 MB/s），但把段数堆到
# -j4 -x8（32 连接）实测只有 4.4 MB/s；改多文件少分片 -j8 -x4（32 连接但分散到 8 文件）更好。
aria2c -i $Z/urls.txt -d $Z -j 8 -x 4 -s 4 -k 1M -c --file-allocation=none \
  --console-log-level=warn --summary-interval=300 --max-tries=20 --retry-wait=10 \
  > $LOG 2>&1
RC=$?
echo "[zheng $(date -u)] aria2 exit: $RC" | tee -a $LOG

# 3b) 守卫：aria2 非 0 退出或有残留 .aria2 控制文件 → 一律视为未完成，
#     不得进入校验、不得写完成标志（2026-11-24 首轮曾被 pkill 后误判为 DONE）
if [ $RC -ne 0 ]; then
  echo "[zheng $(date -u)] ABORT: aria2 rc=$RC, download incomplete, NOT done" | tee -a $LOG
  exit 1
fi
if ls $Z/*.aria2 >/dev/null 2>&1; then
  echo "[zheng $(date -u)] ABORT: residual .aria2 control files, download incomplete" | tee -a $LOG
  exit 1
fi

# 4) 校验：gz 完整性 + 数量
FAIL=0
for f in $Z/*.fastq.gz; do
  gzip -t "$f" || { echo "[zheng] CORRUPT: $f"; FAIL=1; }
done
GZ=$(ls $Z/*.fastq.gz 2>/dev/null | wc -l)
echo "[zheng $(date -u)] downloaded fastq.gz: $GZ (expect 50, 1 fastq/run), corrupt=$FAIL" | tee -a $LOG

# 5) ENA 提供的 md5 对照（只报告，不删文件）
tail -n +2 $P/zheng_runs.tsv | while IFS=$'\t' read -r run ftp md5 by; do
  b=$(basename "$ftp"); f=$Z/$b
  [ -s "$f" ] || { echo "[zheng] MISSING: $b"; continue; }
  got=$(md5sum "$f" | awk '{print $1}')
  [ "$got" = "$md5" ] || echo "[zheng] MD5 MISMATCH: $b"
done | tee -a $LOG
echo "[zheng $(date -u)] md5 check finished (mismatches printed above, if any)" | tee -a $LOG

# 6) 总字节数 + 完成标志（唯一合法完成标记）
echo "[zheng $(date -u)] total bytes: $(du -sb $Z/*.fastq.gz 2>/dev/null | awk '{s+=$1} END {printf "%.1f GB", s/1e9}')" | tee -a $LOG
if [ "$FAIL" -eq 0 ] && [ "$GZ" -eq 50 ]; then
  echo "=== ZHENG ALL DONE $(date -u) ===" >> $LOG
else
  echo "[zheng $(date -u)] FINISHED WITH PROBLEMS: gz=$GZ corrupt=$FAIL" >> $LOG
fi
