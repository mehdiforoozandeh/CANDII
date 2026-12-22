#!/bin/bash
#SBATCH --account=def-maxwl
#SBATCH --job-name=epi4d_pack_cold
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=12:00:00
#SBATCH --output=/scratch/mforooz/pack_cold_%j.out
# PI 2026-12-22 "Pack all six": each cold folder becomes <name>.tar beside it; the original is
# removed only when the tar lists exactly as many entries as the folder holds.
set -u
cd /scratch/mforooz
for d in onion crux crux-bench sagaconf_pd3 t412 tmp; do
  [ -d $d ] || { echo "$d: absent"; continue; }
  [ -e $d.tar ] && { echo "$d: $d.tar exists, skipped"; continue; }
  n=$(find $d | wc -l)
  tar -cf $d.tar.part $d || { echo "$d: tar failed rc $?, kept"; rm -f $d.tar.part; continue; }
  m=$(tar -tf $d.tar.part | wc -l)
  if [ "$n" -eq "$m" ]; then
    mv $d.tar.part $d.tar && rm -rf $d && echo "$d: packed $n entries into $d.tar ($(du -h $d.tar | cut -f1)), folder removed"
  else
    echo "$d: entry count mismatch (folder $n, tar $m); folder kept, tar left as $d.tar.part"
  fi
done
diskusage_report --scratch | grep scratch
