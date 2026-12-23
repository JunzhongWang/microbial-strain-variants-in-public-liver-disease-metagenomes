#!/bin/bash
# =============================================================================
# M3 SNV calling 流程驱动（单研究）: QC -> 去宿主 -> GT-Pro 分型
# 用法: bash m3_call_snv.sh <study_id> <fastq_dir> <threads>
# 纪律: 本机试跑时 threads<=2 且 nice -n 15；生产在云/院系服务器跑
# 断点续传: 每样本产出 .done 标记; 重复执行自动跳过
# =============================================================================
set -euo pipefail
STUDY="${1:?usage: $0 <study_id> <fastq_dir> <threads>}"
FQDIR="${2:?missing fastq_dir}"
THREADS="${3:-4}"
BASE="$(cd "$(dirname "$0")/.." && pwd)"
OUT="${M3_OUT:-$BASE/results/m3}/${STUDY}"
PANEL="${BASE}/reference/gtpro_panel_v1"
mkdir -p "$OUT"/{qc,clean,gtpro,logs}

for R1 in "$FQDIR"/*_1.fastq.gz; do
    [ -e "$R1" ] || { echo "无 fastq: $FQDIR"; exit 1; }
    S=$(basename "$R1" _1.fastq.gz)
    R2="${FQDIR}/${S}_2.fastq.gz"

    # 1) QC + 去宿主（fastp -> bowtie2 -> unaligned only）
    if [ ! -f "$OUT/clean/${S}.done" ]; then
        nice -n 15 fastp -i "$R1" -I "$R2" \
            -o "$OUT/qc/${S}_1.fq.gz" -O "$OUT/qc/${S}_2.fq.gz" \
            -h "$OUT/qc/${S}.html" -j "$OUT/qc/${S}.json" -w "$THREADS" \
            >"$OUT/logs/${S}.fastp.log" 2>&1
        nice -n 15 bowtie2 -p "$THREADS" -x "${HOSTIDX:-/ref/hg38}" \
            -1 "$OUT/qc/${S}_1.fq.gz" -2 "$OUT/qc/${S}_2.fq.gz" \
            --un-conc-gz "$OUT/clean/${S}_%.fq.gz" \
            2>"$OUT/logs/${S}.host.log"
        touch "$OUT/clean/${S}.done"
        rm -f "$OUT/qc/${S}_1.fq.gz" "$OUT/qc/${S}_2.fq.gz"   # 滚动清理中间件
    fi

    # 2) 数据量门槛（≥5 Gb 有效数据，不达标记录并跳过 calling）
    bp=$(python3 - "$OUT/clean/${S}_1.fq.gz" "$OUT/clean/${S}_2.fq.gz" <<'PY'
import gzip, sys
tot = 0
for f in sys.argv[1:]:
    with gzip.open(f, 'rt') as fh:
        for i, line in enumerate(fh):
            if i % 4 == 1:
                tot += len(line.strip())
print(tot)
PY
)
    if [ "$bp" -lt 5000000000 ]; then
        echo "$S ${bp}bp below_5Gb" >> "$OUT/logs/sub5Gb_samples.tsv"
        continue
    fi

    # 3) GT-Pro 分型
    if [ ! -f "$OUT/gtpro/${S}.tsv.done" ]; then
        nice -n 15 gt-pro --input "$OUT/clean/${S}_1.fq.gz,$OUT/clean/${S}_2.fq.gz" \
            --threads "$THREADS" --tmp-dir "$OUT/tmp" \
            --output "$OUT/gtpro/${S}.tsv" --reference "$PANEL" \
            >"$OUT/logs/${S}.gtpro.log" 2>&1
        touch "$OUT/gtpro/${S}.tsv.done"
    fi
done

# 4) 汇总剂量矩阵（长表 -> 宽表）由 m3_filter_sites.py 接手
echo "== $STUDY calling 完成，下一步: python3 m3_filter_sites.py $STUDY =="
