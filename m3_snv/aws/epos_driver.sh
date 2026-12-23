#!/bin/bash
# EPoS 全链路驱动：分型 → 过滤 → 矩阵 → D 路线（丰度匹配 + 种内分化 + 置换）
set -uo pipefail
P=/data/pipeline
LOG=$P/epos_pipeline.log
{
  echo "=== EPOS CHAIN START $(date -u) ==="

  bash $P/epos_run.sh
  sudo shutdown -c 2>/dev/null
  n=$(ls $P/done_epos/*.done 2>/dev/null | wc -l)
  echo "--- 分型完成 $n 例 $(date -u) ---"

  bash $P/epos_filter.sh
  sudo shutdown -c 2>/dev/null
  echo "--- 过滤完成 $(date -u) ---"

  python3 $P/epos_stage2lite.py
  rc=$?
  echo "--- 矩阵 rc=$rc $(date -u) ---"
  [ $rc -ne 0 ] && { echo "=== EPOS FAILED at stage2lite ==="; sudo shutdown -h +180; exit 1; }

  python3 $P/fst_probe_generic.py $P/matrix/epos_dosage.tsv.gz \
      $P/metadata/epos_samplesheet.tsv $P/matrix/epos/species_cov_epos.tsv \
      2000 $P/fst_probe/epos
  rc=$?
  echo "--- D 路线 rc=$rc $(date -u) ---"

  if [ $rc -eq 0 ]; then
    echo "=== EPOS ALL DONE $(date -u) ==="
    sudo shutdown -h +15
  else
    echo "=== EPOS FAILED at fst $(date -u) ==="
    sudo shutdown -h +180
  fi
} >> $LOG 2>&1
