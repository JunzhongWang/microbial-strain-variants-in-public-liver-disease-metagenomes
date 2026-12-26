#!/bin/bash
# v4 canonical probe re-run: BSE=2000 + null mean/sd + delta_RMS
set -u
S=/home/ubuntu/m3v4
M=/mnt/vol250r/opt/m3/salvaged_data1000g_20261124
cd "$S" || exit 1
if [ ! -s qin32_targets_dosage_primary.tsv ]; then
  gunzip -kf qin32_targets_dosage_primary.tsv.gz || exit 1
fi
mkdir -p canon logs
date >> logs/status.log
nice -n 10 python3 probe_canon_bse2000.py qin "$S/qin32_targets_dosage_primary.tsv" "$S/qin_meta_primary.tsv" "$S/qin_cov_primary.tsv" "$S/canon/qin" 20000 > logs/qin.log 2>&1
echo "EXIT qin $?" >> logs/status.log
nice -n 10 python3 probe_canon_bse2000.py loomba "$M/matrix/loomba_dosage.tsv.gz" "$M/metadata/loomba_samplesheet.tsv" "$M/matrix/species_cov.tsv" "$S/canon/loomba" 20000 > logs/loomba.log 2>&1
echo "EXIT loomba $?" >> logs/status.log
nice -n 10 python3 probe_canon_bse2000.py epos "$M/matrix/epos_dosage.tsv.gz" "$M/metadata/epos_samplesheet.tsv" "$M/matrix/epos/species_cov_epos.tsv" "$S/canon/epos" 20000 > logs/epos.log 2>&1
echo "EXIT epos $?" >> logs/status.log
date >> logs/status.log
echo ALLDONE >> logs/status.log
