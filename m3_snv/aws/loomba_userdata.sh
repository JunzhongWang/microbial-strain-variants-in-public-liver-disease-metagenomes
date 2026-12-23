#!/bin/bash
# Loomba 实例引导：装工具 → 挂盘（按容量识别 250G 数据盘 / 1T scratch）→ 等流水线脚本到位并启动
set -uo pipefail
exec > /var/log/loomba_userdata.log 2>&1

export DEBIAN_FRONTEND=noninteractive
apt-get update -y
apt-get install -y sra-toolkit bowtie2 fastp pigz lz4 python3 util-linux || {
  apt-get install -y sra-toolkit bowtie2 fastp pigz python3 util-linux
}

mkdir -p /opt/pipeline /opt/m3 /data

# 按容量识别并挂载 EBS 卷（250G=数据盘→/opt/m3；>=900G=scratch→/data；先等设备出现）
for i in $(seq 1 60); do
  M3DEV=""; DTDEV=""
  for d in /dev/nvme1n1 /dev/nvme2n1 /dev/nvme3n1; do
    [ -b "$d" ] || continue
    SZ=$(lsblk -b -dn -o SIZE "$d" 2>/dev/null || echo 0)
    if [ "$SZ" -ge 900000000000 ] && [ -z "$DTDEV" ]; then DTDEV=$d
    elif [ "$SZ" -ge 200000000000 ] && [ "$SZ" -lt 500000000000 ] && [ -z "$M3DEV" ]; then M3DEV=$d
    fi
  done
  [ -n "$M3DEV" ] && [ -n "$DTDEV" ] && break
  sleep 5
done
echo "M3DEV=$M3DEV DTDEV=$DTDEV"
# scratch 盘（无分区）
if [ -n "$DTDEV" ]; then
  mountpoint -q /data || { blkid -o value -s TYPE "$DTDEV" | grep -q . || mkfs.ext4 -F "$DTDEV"; mount "$DTDEV" /data; }
fi
# 数据盘（旧系统盘，带分区表；数据在第一个分区内的 /opt/m3）
if [ -n "$M3DEV" ]; then
  M3PART=$(lsblk -nro NAME "$M3DEV" | grep -v "^$(basename $M3DEV)$" | head -1)
  mkdir -p /mnt/oldroot /opt/m3
  if [ -n "$M3PART" ]; then
    mountpoint -q /mnt/oldroot || mount "/dev/$M3PART" /mnt/oldroot
    mountpoint -q /opt/m3 || mount --bind /mnt/oldroot/opt/m3 /opt/m3
  else
    mountpoint -q /opt/m3 || mount "$M3DEV" /opt/m3
  fi
fi

mkdir -p /data/pipeline
# Spot 重启后根盘是新的：优先从 /data 恢复，其次从 /opt/m3 备份恢复
if [ ! -s /opt/pipeline/loomba_run.sh ]; then
  if [ -s /data/pipeline/loomba_run.sh ]; then
    cp -f /data/pipeline/* /opt/pipeline/ && echo "scripts restored from /data/pipeline"
  elif [ -s /opt/m3/pipeline/loomba_run.sh ]; then
    cp -f /opt/m3/pipeline/* /opt/pipeline/ && echo "scripts restored from /opt/m3/pipeline"
  fi
fi
ls /opt/m3/db/20190723_881species_optimized_db_kmer_index.bin > /dev/null 2>&1 && echo "GT-Pro DB OK" || echo "WARN: GT-Pro DB 未找到"
ls /opt/m3/db/GRCh38_noalt_as.1.bt2 > /dev/null 2>&1 && echo "hg38 index OK" || echo "WARN: hg38 未找到"

# 等流水线脚本上传到位（最长 40 分钟），然后启动
for i in $(seq 1 240); do
  if [ -s /opt/pipeline/loomba_run.sh ] && [ -s /opt/pipeline/loomba_runs.txt ]; then
    chmod +x /opt/pipeline/loomba_run.sh
    nohup flock -n /opt/pipeline/.boot.lock bash /opt/pipeline/loomba_run.sh > /dev/null 2>&1 &
    echo "PIPELINE LAUNCHED"
    exit 0
  fi
  sleep 10
done
echo "TIMEOUT: pipeline script 未上传，放弃启动"
