#!/bin/bash
# M3 Qin stage2 驱动：等 stage1 完成 -> numpy 组装 + GEMMA LMM -> 成功则 15 分钟后自动关机
set -uo pipefail
P=/data/pipeline
LOG=$P/lmm_qin.log
exec >> "$LOG" 2>&1
mkdir -p $P/lmm_qin/output
exec 9>$P/.lmm_qin.lock
flock -n 9 || { echo "another LMM run holds the lock, exiting"; exit 0; }
st() { echo "[$(date '+%F %T')] $*"; }

ulimit -n 8192

for i in $(seq 1 480); do
  grep -q "ALL DONE stage1" $P/filter_qin.log 2>/dev/null && break
  sleep 15
done
grep -q "ALL DONE stage1" $P/filter_qin.log || { st "FATAL stage1 not done in 2h"; sudo shutdown -h +30; exit 1; }
st "stage1 done"

# stage1 可能排了兜底关机；stage2 需要机器数小时
sudo shutdown -c 2>/dev/null || true
st "pending shutdown cancelled (if any)"

python3 $P/qin_stage2.py
rc=$?
st "python exit=$rc"

if [ $rc -eq 0 ]; then
  st "QIN STAGE2 ALL DONE"
  sudo shutdown -h +15
else
  st "stage2 FAILED; keeping box 120min for debug, then shutdown"
  sudo shutdown -h +120
fi
