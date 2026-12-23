#!/bin/bash
# M3 试跑引导脚本：EC2 User data 专用（Ubuntu 24.04，c6i.4xlarge 16vCPU/32GB）
# 全流程：装环境 → GT-Pro 编译+数据库 → hg38 索引 → 10 个 Qin 样本下载
#        → fastp QC → bowtie2 去宿主 → GT-Pro 分型 → 汇总结果
# 日志：/var/log/m3trial.log（控制台可看），结果：/opt/m3/results/summary.tsv
set -uo pipefail
LOG=/var/log/m3trial.log
exec > >(tee -a "$LOG") 2>&1
export DEBIAN_FRONTEND=noninteractive

st() { echo "[$(date '+%H:%M:%S')] === $* ==="; }
st "M3 TRIAL START"

# ---------- 1. 基础环境 ----------
apt-get update -y -q
apt-get install -y -q build-essential git wget curl pigz bowtie2 fastp sra-tools unzip python3
mkdir -p /opt/m3/{raw,fq,clean,db,results,tmp}

# ---------- 2. 编译 GT-Pro ----------
st "build GT-Pro"
git clone --depth 1 https://github.com/zjshi/gt-pro.git /opt/m3/gtpro-src
cd /opt/m3/gtpro-src && make -j"$(nproc)" && chmod 755 GT_Pro || { st "GT-Pro 编译失败"; exit 1; }
GTP=/opt/m3/gtpro-src/GT_Pro

# ---------- 3. 下载 GT-Pro 数据库（CZ Biohub 官方目录）----------
st "download GT-Pro DB (~14GB)"
B="https://fileshare.czbiohub.org/s/waXQzQ9PRZPwTdk"
cd /opt/m3/db
for f in 20190723_881species_optimized_db_snps.bin \
         20190723_881species_optimized_db_kmer_index.bin \
         variants_main.covered.hq.snp_dict.tsv \
         species_taxonomy_ext.tsv; do
  wget -c -q --tries=30 --timeout=120 --waitretry=10 "$B/$f" \
    || { st "DB 下载失败: $f"; exit 1; }
done
DB=/opt/m3/db/20190723_881species_optimized_db

# ---------- 4. hg38 去宿主索引（AWS 上直接可用）----------
st "download hg38 index"
cd /opt/m3/db
wget -c -q --tries=20 "https://genome-idx.s3.amazonaws.com/bt/GRCh38_noalt_as.zip" \
  && unzip -oq GRCh38_noalt_as.zip || { st "hg38 索引下载失败"; exit 1; }
HG=/opt/m3/db/GRCh38_noalt_as/GRCh38_noalt_as

# ---------- 5. 10 个 Qin 2014 样本（PRJEB6337，取体积较大的 10 个）----------
st "prefetch 10 Qin runs"
cat > /opt/m3/runs.txt <<'EOF'
ERR526291
ERR527019
ERR527026
ERR527030
ERR527033
ERR527038
ERR527042
ERR527048
ERR527052
ERR527054
EOF
cd /opt/m3/raw
while read -r r; do
  prefetch --max-size 60G -O /opt/m3/raw "$r" || st "prefetch 失败 $r（继续）"
done < /opt/m3/runs.txt

# ---------- 6. GT-Pro 数据库 optimize（一次性）----------
st "GT-Pro optimize"
S1=$(head -1 /opt/m3/runs.txt)
cd /opt/m3/db
"$GTP" optimize -d "$DB" -i /opt/m3/gtpro-src/test/SRR413665_2.fastq.gz \
  || "$GTP" optimize --db "$DB" --in /opt/m3/gtpro-src/test/SRR413665_2.fastq.gz --out /opt/m3/db \
  || st "optimize 失败，直接进入 genotype（可能变慢）"

# ---------- 7. 单样本管线 ----------
one() {
  r=$1
  st "START $r"
  fasterq-dump --threads 6 --temp /opt/m3/tmp -O /opt/m3/fq "$r" >/dev/null 2>&1 \
    || { st "fasterq-dump 失败 $r"; return 1; }
  pigz -p 6 -f /opt/m3/fq/${r}_1.fastq /opt/m3/fq/${r}_2.fastq
  fastp -i /opt/m3/fq/${r}_1.fastq.gz -I /opt/m3/fq/${r}_2.fastq.gz \
        -o /opt/m3/clean/${r}_1.clean.fq.gz -O /opt/m3/clean/${r}_2.clean.fq.gz \
        -w 6 -q 20 -u 30 --detect_adapter_for_pe \
        -j /opt/m3/results/${r}.fastp.json -h /opt/m3/results/${r}.fastp.html >/dev/null 2>&1
  bowtie2 -p 6 --very-fast -x "$HG" \
          -1 /opt/m3/clean/${r}_1.clean.fq.gz -2 /opt/m3/clean/${r}_2.clean.fq.gz \
          --un-conc-gz /opt/m3/clean/${r}_hf_%1.fq.gz \
          -S /dev/null 2> /opt/m3/results/${r}.bt2.log
  cd /opt/m3/results
  "$GTP" genotype -d "$DB" /opt/m3/clean/${r}_hf_1.fq.gz /opt/m3/clean/${r}_hf_2.fq.gz \
    >> /opt/m3/results/${r}.gtpro.log 2>&1
  rm -f /opt/m3/clean/${r}_*.clean.fq.gz
  st "DONE $r"
}
export -f one st
export GTP DB HG
nohup bash -c 'cat /opt/m3/runs.txt | xargs -P 2 -I{} bash -c "one {}"' \
  > /opt/m3/results/pipeline.log 2>&1
wait

# ---------- 8. 汇总 ----------
st "summarize"
python3 - <<'PY'
import gzip, glob, os, csv
rows=[]
for f in sorted(glob.glob('/opt/m3/results/*gtpro*.tsv.gz')):
    n_sites=0; cov_sum=0; covered=0; species=set()
    with gzip.open(f,'rt') as fh:
        for line in fh:
            p=line.rstrip('\n').split('\t')
            if len(p)<8: continue
            n_sites+=1
            try: c1,c2=int(p[6]),int(p[7])
            except ValueError: continue
            d=c1+c2
            if d>0: covered+=1
            cov_sum+=d
            species.add(p[0])
    rows.append([os.path.basename(f).split('__')[0], n_sites, covered,
                 round(covered/max(n_sites,1)*100,1),
                 round(cov_sum/max(covered,1),2), len(species)])
with open('/opt/m3/results/summary.tsv','w',newline='') as fh:
    w=csv.writer(fh, delimiter='\t')
    w.writerow(['sample','sites_total','sites_covered','pct_covered','mean_depth_covered','n_species'])
    w.writerows(rows)
print(open('/opt/m3/results/summary.tsv').read())
PY

st "ALL DONE — 结果在 /opt/m3/results/summary.tsv"
# 成本保险：3 小时后自动关机（结果保存在磁盘，不会丢）
shutdown -h +180
