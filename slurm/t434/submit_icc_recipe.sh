#!/bin/bash
# t434 C27: score the frozen recipe's transferable steps on the imputation-correction-calibration
# board, reusing the KEPT prediction stores of C9 (ONION_KEEP_PRED_STORE=1) instead of predicting
# again. The PI's worst case of 672 CPU-h assumed a fresh predict (8 shards x 28 CPU-h x 3 seeds);
# the stores survive, so each arm costs one metrics job instead.
#
#   bash slurm/t434/submit_icc_recipe.sh ensemble    the recipe's 3-seed arithmetic ensemble of
#                                                    the kept seed stores (THE PROBE: one job at
#                                                    real scale, measured before anything else)
#   bash slurm/t434/submit_icc_recipe.sh cap <recipe.json>   the recipe's ceiling, on the ensemble
#   DRY_RUN=1 ...                                    print the sbatch lines, submit nothing
#
# A gate request is tasks x CPUs x the TIME LIMIT, never the expected cost.
# ssh exit 69 or 255: the tunnel is down; run `hpc up fir` and rerun. Never authenticate in a job.
set -euo pipefail
REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
H=fir
KITID=${KITID:-T434C27}
KIT=/project/def-maxwl/mforooz/onion_kit/$KITID
O=/project/def-maxwl/mforooz/ONION
RUN=base_mm_nd_trainonly
SRC=/scratch/mforooz/onion/pred_store/runs_t434/$RUN/same_view
W=/scratch/mforooz/t434/icc_recipe
EXCL=fc10713,fc10715,fc30601,fc30568,fc30605,fc30564,fc30654,fc30435,fc30562,fc30355,fc30570,fc30455,fc30659,fc30565,fc30613,fc30649,fc30238
COMMON="--account=def-maxwl --parsable --exclude=$EXCL --nice=100 --gres=none --export=ALL"
JOBS=$REPO/cruxvault/results/t434/icc/JOBS.tsv
PY=(env PYTHONPATH="$REPO/src:$REPO" /Users/mforooz/miniforge3/envs/candii/bin/python)
DRY=${DRY_RUN:-0}
die() { echo "submit_icc_recipe: $*" >&2; exit 2; }

remote() {
  local rc=0
  ssh -o BatchMode=yes "$H" "$1" </dev/null 2>/dev/null || rc=$?
  if [ "$rc" = 69 ] || [ "$rc" = 255 ]; then
    echo "ssh $H exited $rc: the tunnel is down. Run 'hpc up $H', then rerun." >&2; exit 69
  fi
  return "$rc"
}
recorded() { [ -f "$JOBS" ] && awk -F'\t' -v n="$1" 'NR>1 && $1==n{print $3}' "$JOBS" | tail -1 || true; }

submit() {  # submit <name> <cpus> <time> <mem> <cap> <out> [--env "K=V K=V"] <command...>
  local name=$1 cpus=$2 tl=$3 mem=$4 cap=$5 out=$6; shift 6
  local envs=""
  if [ "${1:-}" = --env ]; then envs=$2; shift 2; fi
  [ -z "$(recorded "$name")" ] || { echo "$name: recorded $(recorded "$name"), skip"; return; }
  local mb=${mem%M}
  [ "$mb" -le $((cpus * 4000)) ] || die "$name: mem $mem above 4000M x $cpus CPUs"
  local line="sbatch $COMMON --job-name=$name --cpus-per-task=$cpus --time=$tl --mem=$mem --output=$out $*"
  if [ "$DRY" = 1 ]; then echo "DRY budget gate --add $cap; ${envs:+export $envs; }$line"; return; fi
  (cd "$REPO" && "${PY[@]}" -m tools.t434.budget gate --add "$cap") \
    || die "budget gate refused $name (+$cap CPU-h); nothing more submitted"
  local id
  # env values hold no comma (sbatch-export-comma-split); --export=ALL carries them to the job
  id=$(remote "mkdir -p $W/logs && cd $O/runs_t434 && ${envs:+export $envs && }$line" | tail -1 | cut -d';' -f1)
  [[ "$id" =~ ^[0-9]+$ ]] || die "$name: sbatch gave '$id'"
  [ -f "$JOBS" ] || printf 'name\tcluster\tjob_id\tarray\tcpus\ttime_limit\tcpu_h_cap\tsubmitted_utc\n' > "$JOBS"
  printf '%s\tfir\t%s\t\t%s\t%s\t%s\t%s\n' "$name" "$id" "$cpus" "$tl" "$cap" \
    "$(date -u +%Y-%m-%dT%H:%M:%SZ)" >> "$JOBS"
  echo "$name: $id"
}

[ "$DRY" = 1 ] || remote "test -d $KIT/tools/t434 && test -e $KIT/tools/t434/icc_recipe.py" \
  || die "kit $KIT is missing or has no icc_recipe.py (run tools/onion_kit/push_kit.sh T434C27)"

case "${1:-}" in
  ensemble)
    for s in 0 1 2; do
      [ "$DRY" = 1 ] || remote "test -s $SRC/seed$s/STORE.json" || die "no kept store at $SRC/seed$s"
    done
    # 4 CPUs x 3 h = 12 CPU-h worst case. Reference: icc_dist write (4 CPUs, 1584 requests read and
    # written) measured 10:45 elapsed, Fir 10662641; this reads 3 stores and writes one.
    # NAME_SUFFIX rebuilds the store under a fresh ledger name: submit() refuses a duplicate,
    # and the first ens3 store was deleted by score.sh on 2026-12-15 (see the metrics note below).
    submit "t434_iccrcp_ensemble${NAME_SUFFIX:-}" 4 3:00:00 16000M 12 "$W/logs/ensemble_%j.out" \
      "$KIT/slurm/t434/icc_recipe_job.sh" ensemble "$KIT" "$W/ens3" \
      "$SRC/seed0" "$SRC/seed1" "$SRC/seed2" ;;
  cap)
    RECIPE=${2:?usage: submit_icc_recipe.sh cap <recipe.json>}
    [ -s "$REPO/$RECIPE" ] || [ -s "$RECIPE" ] || die "no recipe at $RECIPE"
    tag=$(basename "$RECIPE" .json)
    # Nearly every request is hard-linked (only 3 assays carry a ceiling), so 2 CPUs x 1 h = 2.
    # NAME_SUFFIX: a retry under a fresh ledger name (11380140 failed: the ens3 store was gone).
    submit "t434_iccrcp_cap_$tag${NAME_SUFFIX:-}" 2 1:00:00 8000M 2 "$W/logs/cap_${tag}_%j.out" \
      "$KIT/slurm/t434/icc_recipe_job.sh" cap "$KIT" "$W/ens3" \
      "$KIT/$RECIPE" "$KIT/cruxvault/results/t434/valboard/targets.tsv" "$W/cap_$tag" ;;
  dist)
    # The recipe's calibrated distribution step on a store under $W (icc_dist write, arm
    # calibrated_nb). The fit is seed 0's (fork 13: $FITS); `icc_dist fit` takes one model run, so
    # no fit on the 3-seed ensemble exists. The row's label must say so. 4 CPUs x 2 h = 8.
    SRC_NAME=${2:?usage: submit_icc_recipe.sh dist <store name under $W>}
    FITS=/scratch/mforooz/t434/fork13/base_s0/fits.json
    [ "$DRY" = 1 ] || remote "test -s $W/$SRC_NAME/STORE.json && test -s $FITS" || die "no store $W/$SRC_NAME or no fits $FITS"
    submit "t434_iccrcp_dist_$SRC_NAME" 4 2:00:00 16000M 8 "$W/logs/dist_${SRC_NAME}_%j.out" \
      "$KIT/slurm/t434/icc_dist_job.sh" write "$KIT" "$O/runs_t434/$RUN/seed0" "$W/$SRC_NAME" \
      "$FITS" calibrated_nb "$W/${SRC_NAME}_calibrated_nb" ;;
  metrics)
    # The unchanged metric phase on a written store, exactly as fork 13 scored its arms.
    # ONION_KEEP_PRED_STORE=1 is NOT optional: score.sh deletes the store it scored without it,
    # which is how the first ens3 store was lost on 2026-12-15 ("removed the prediction store
    # ... (KEEP_PRED_STORE unset)" in metrics_ens3_10937665.out). The scores survived; the store
    # had to be rebuilt. submit_icc.sh carries the same flag for the same reason.
    # (arms/fork13/runall.sh: 24 CPUs, 96000M = 4000M a core, 2:30:00, cap 60; t408 job 9165867
    # measured 6420 s on 16 CPUs with MaxRSS 74 GB).
    STORE_NAME=${2:?usage: submit_icc_recipe.sh metrics <store name under $W>}
    [ "$DRY" = 1 ] || remote "test -s $W/$STORE_NAME/STORE.json" || die "no store at $W/$STORE_NAME"
    submit "t434_iccrcp_metrics_$STORE_NAME" 24 2:30:00 96000M 60 \
      "$W/logs/metrics_${STORE_NAME}_%j.out" \
      --env "ONION_SCORE_PHASE=metrics ONION_PRED_STORE=$W/$STORE_NAME ONION_REFS_FROM=$O/eval/eic_v1_3/baselines ONION_SCORE_WORKERS=16 ONION_KEEP_PRED_STORE=1" \
      "$KIT/slurm/onion_eval/score.sh" "$KIT" "$O/eval/eic_v1_3/evalset.json" \
      "$W/scores/$STORE_NAME" run "$O/runs_t434/$RUN/seed0" ;;
  *) die "usage: submit_icc_recipe.sh ensemble|cap <recipe.json>|metrics <store name>" ;;
esac
