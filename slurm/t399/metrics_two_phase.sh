#!/bin/bash
# t399: score the anchored seed 0 on the p256 same-view eval set in the two-step form (the metric
# phase reads the prediction store written by the predict shards 8059765-8059773), as the recipe
# runs were scored. Run once on the Fir login node:  bash metrics_two_phase.sh <baselines dir>
# No ONION_SCORE_SAME_VIEW: the store holds 1574 requests, without the same-view ones (the recipe
# runs' stores held 1674), because the predict shards ran without it, as t401's did.
# 128000M: the eic_v1_2 metrics job 5402501 peaked at 62.5 GB of 64 GB.
# The store is kept (ONION_KEEP_PRED_STORE=1). Out: a separate dir p256_sv_2phase, so a result of the
# single-step job 8247669 in p256_sv stays as it is.
set -euo pipefail
REFS=${1:?baselines dir (eval/eic_v1_3/baselines)}
ONION=/project/def-maxwl/mforooz/ONION
KS=/project/def-maxwl/mforooz/onion_kit/RCP9
RUNS=$ONION/runs_t399/rcp_combo_w2x_unet_ext_anchor
OUT=$RUNS/seed0
STORE=$ONION/pred_store_t399/rcp_combo_w2x_unet_ext_anchor/same_view/seed0/p256_sv
# DEP=<job ids, colon-separated>: the jobs that build REFS; then REFS need not exist yet.
D=(); [ -n "${DEP:-}" ] && D=(--dependency=afterok:$DEP --kill-on-invalid-dep=yes)
{ [ -n "${DEP:-}" ] || [ -d "$REFS" ]; } && [ -f "$STORE/STORE.json" ] || { echo "missing $REFS or $STORE/STORE.json" >&2; exit 2; }
grep -q '^metrics_s0_2phase' "$RUNS/jobs.tsv" && { echo "already submitted; never resubmit" >&2; exit 2; }
mkdir -p "$OUT/p256_sv_2phase"
cd "$ONION"
export ONION_SCORE_PHASE=metrics ONION_PRED_STORE=$STORE ONION_REFS_FROM=$REFS ONION_KEEP_PRED_STORE=1
id=$(env -u TMPDIR sbatch --account=def-maxwl --parsable --exclude=fc10713,fc10715 --gres=none \
  --export=ALL --job-name=t399_anc_s0_m2 --time=06:00:00 --cpus-per-task=16 --mem=128000M "${D[@]}" \
  --output=$OUT/p256_sv_2phase/metrics_%j.out \
  $KS/slurm/onion_eval/score.sh $KS $ONION/eval/eic_v1_3/evalset.json $OUT/p256_sv_2phase run $OUT)
printf 'metrics_s0_2phase\t%s\n' "$id" >> "$RUNS/jobs.tsv"
echo "$id"
