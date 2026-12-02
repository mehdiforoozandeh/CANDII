#!/bin/bash
# t400: submit the full ENCODE-convention recount of the 2,740 eic_v1_2 rows on Fir.
# Run on a Fir login node: bash <kit>/slurm/t400/submit_full.sh <kit dir>
# Reuses the t392 plans (task -> measurement) and the extracted tagAligns of `rs_untar.sh`
# (/scratch/mforooz/t400/work) and the testbed read sets (/scratch/mforooz/rs392/work/testbed).
set -euo pipefail
K="${1:?usage: submit_full.sh <kit dir>}"
R=/scratch/mforooz/t400
P=/scratch/mforooz/rs392/plan
OUT=/scratch/mforooz/onion/measurements_ext
L=$R/logs
mkdir -p "$OUT"
ntask() { awk -F'\t' 'NR>1{print $1}' "$1" | sort -n | tail -1; }
for t in onion-work__000 onion-work__001 onion-work__002 onion-work__003 onion-work__004 \
         onion-work__005 testbed; do
  n=$(ntask "$P/plan_$t.tsv")
  extra=()
  [ "$t" = testbed ] && extra=(--testbed-root /scratch/mforooz/rs392/work/testbed)
  a=$(sbatch --parsable --job-name="t400_recount_$t" --array="1-$n%8" --cpus-per-task=2 \
      --mem=16000M --time=02:00:00 --output="$L/%x_%A_%a.out" \
      "$K/slurm/t400/ext_recount.sh" "$K" "$P/plan_$t.tsv" --ext-table "$R/plan/ext.tsv" \
      --work-root "$R/work" --out "$OUT" "${extra[@]}")
  printf '%s\tt400_recount_%s\t%s\t1-%s%%8\n' "$a" "$t" "$(date -u +%FT%TZ)" "$n" | tee -a "$R/plan/jobs.tsv"
done
