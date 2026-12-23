#!/bin/bash
# M3 试跑修复续跑脚本（在 EC2 网页终端整体粘贴执行）
# 修复点：sra-toolkit 包名、fastp 静态二进制兜底、跳过已完成步骤
set -uo pipefail
LOG=/var/log/m3trial.log
exec > >(tee -a "$LOG") 2>&1
export DEBIAN_FRONTEND=noninteractive

st() { echo "[$(date '+%H:%M:%S')] === $* ==="; }
st "REPAIR START"

# 1. 补装软件（正确包名 sra-toolkit）
apt-get install -y -q build-essential git wget curl pigz bowtie2 unzip python3 sra-toolkit
apt-get install -y -q fastp || {
  st "apt 无 fastp，改用官方静态二进制"
  wget -qO /usr/local/bin/fastp https://opengene.org/fastp/fastp && chmod +x /usr/local/bin/fastp
}
command -v prefetch >/dev/null || st "警告: prefetch 不可用"
command -v fastp >/dev/null || st "警告: fastp 不可用"

mkdir -p /opt/m3/{raw,fq,clean,db,results,tmp}

# 2. 编译 GT-Pro（源码已克隆过，直接 make）
st "build GT-Pro"
cd /opt/m3/gtpro-src && make -j"$(nproc)" && chmod 755 GT_Pro || { st "GT-Pro 编译失败"; exit 1; }
GTP=/opt/m3/gtpro-src/GT_Pro

# 3. 下载 GT-Pro 数据库
if [ ! -s /opt/m3/db/20190723_881species_optimized_db_snps.bin ]; then
  st "download GT-Pro DB (~14GB)"
  B="https://fileshare.czbiohub.org/s/waXQzQ9PRZPwTdk"
  cd /opt/m3/db
  for f in 20190723_881species_optimized_db_snps.bin \
           20190723_881species_optimized_db_kmer_index.bin \
           variants_main.covered.hq.snp_dict.tsv \
           species_taxonomy_ext.tsv; do
    wget -c -q --tries=30 --timeout=120 --waitretry=10 "$B/$f" || { st "DB 下载失败: $f"; exit 1; }
  done
fi
DB=/opt/m3/db/20190723_881species_optimized_db

# 4. hg38 索引
if [ ! -s /opt/m3/db/GRCh38_noalt_as/GRCh38_noalt_as.1.bt2 ]; then
  st "download hg38 index"
  cd /opt/m3/db
  wget -c -q --tries=20 "https://genome-idx.s3.amazonaws.com/bt/GRCh38_noalt_as.zip" && unzip -oq GRCh38_noalt_as.zip \
    || { st "hg38 索引下载失败"; exit 1; }
fi
HG=/opt/m3/db/GRCh38_noalt_as/GRCh38_noalt_as

# 5. 10 个 Qin 样本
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
st "prefetch 10 Qin runs"
cd /opt/m3/raw
while read -r r; do
  [ -s "/opt/m3/raw/$r/$r.sra" ] || prefetch --max-size 60G -O /opt/m3/raw "$r" || st "prefetch 失败 $r（继续）"
done < /opt/m3/runs.txt

# 6. GT-Pro optimize（一次性）
st "GT-Pro optimize"
cd /opt/m3/db
"$GTP" optimize -d "$DB" -i /opt/m3/gtpro-src/test/SRR413665_2.fastq.gz \
  || "$GTP" optimize --db "$DB" --in /opt/m3/gtpro-src/test/SRR413665_2.fastq.gz --out /opt/m3/db \
  || st "optimize 失败，直接 genotype（可能变慢）"

# 7. 单样本管线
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
cat /opt/m3/runs.txt | xargs -P 2 -I{} bash -c 'one {}'

# 8. 汇总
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
shutdown -h +180
