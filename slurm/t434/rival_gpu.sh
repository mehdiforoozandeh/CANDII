#!/bin/bash
# t434 C11g (decision D25): Avocado and eDICE trained on one Fir GPU to their published recipes
# (Avocado 60 epochs, README section 3; eDICE 50 epochs, the paper), then predicted, stored and
# scored on the ICC board exactly as the CPU paths do (C11 rival_avocado.sh, C12 rival_edice.sh,
# C10 rival_score.sh). Runs on the laptop; called by cruxvault/results/t434/rivals/gpu/runall.sh,
# never by hand. Every call: refuse a name already in JOBS.tsv; `python -m tools.t434.budget gate
# --add <cpu-h cap>` (the budget STOP; a GPU job holds 1 CPU and counts that CPU); sbatch on Fir
# over `ssh -o BatchMode=yes`; one JOBS.tsv row (plan I6) and, for a GPU job, one GPU.tsv row
# (GPU-h cap = walltime, one MIG slice); print the job id. DRY_RUN=1 prints the remote command.
#
# GPU: AGENTS.md invariant 13 fixes the gres to `gpu:nvidia_h100_80gb_hbm3_1g.10gb:1`; the Fir
# slice carries 1 CPU and 41G, so every GPU job asks 1 CPU and 40000M. fc10713, fc10715 excluded.
#
#   rival_gpu.sh probe avocado          t434_gpu_avocado_probe: icc.py train --smoke-steps $SMOKE on
#                                       the C11 panel (prints steps/s, writes nothing). 2 h.
#   rival_gpu.sh probe edice            t434_gpu_edice_probe: gpu.py probe, $SMOKE steps from scratch
#                                       in $G/edice/probe on the C12 panel -> gpu_probe.json. 2 h.
#   rival_gpu.sh train avocado <epochs> <hours>   icc.py train on the C11 panel; --max-hours h-0.5
#   rival_gpu.sh train edice <steps> <hours>      gpu.py train to <steps> in $G/edice/work
#   rival_gpu.sh predict avocado [<dep>]  CPU, as rival_avocado.sh predict (16 CPUs, 4 h, cap 24)
#   rival_gpu.sh predict edice [<dep>]    CPU, as rival_edice.sh predict (8 CPUs, 3 h, cap 24)
#   rival_gpu.sh store <rival> [--pairs-from <store>]   as rival_score.sh store
#   rival_gpu.sh metrics <rival> [<dep>]                as rival_score.sh metrics
#
# The same panel: avocado reads $C/avocado/panel (built by C11's probe, the panel_columns guard);
# eDICE's work dirs hold symlinks to $C/edice/work/panel.{npy,json} (built by C12's probe, the
# check_tracks guard, which gpu.py re-runs before any step). Neither is rebuilt here.
# Fir paths: G=/scratch/mforooz/t434/rivals/gpu/<rival>/{ckpt|work,pred,fit.json,store,score,logs}.
# Identity run: the t408 train-only seed 0 (as C10-C12; its checkpoint is never read).
# ssh exit 69 or 255: the tunnel is down; run `hpc up fir`.
set -euo pipefail
REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
PY=${PY:-/Users/mforooz/miniforge3/envs/candii/bin/python}
H=fir
# T434_RIVAL_* variables point this script at another table version (cruxvault/results/t434/final/
# RIVALS_REBUILD.md); the defaults are the eic_v1_3 board.
PFX=${T434_RIVAL_PREFIX:-t434_}
KIT=${T434_RIVAL_KITDIR:-/project/def-maxwl/mforooz/onion_kit/T434C11G}
O=/project/def-maxwl/mforooz/ONION
EV=${T434_RIVAL_EV:-$O/eval/eic_v1_3/evalset.json}
BASE=${T434_RIVAL_BASE:-$O/eval/eic_v1_3/baselines}
RUN=${T434_RIVAL_RUN:-$O/runs_t408/rcp_combo_w2x_unet_ext_mm/seed0}
C=${T434_RIVAL_ROOT:-/scratch/mforooz/t434/rivals}
G=$C/gpu
AV_PANEL=$C/avocado/panel
ED_SRC=$C/edice/work
EXCL=fc10713,fc10715,fc30601,fc30568,fc30605,fc30564,fc30654,fc30435,fc30562,fc30355,fc30570,fc30455,fc30659,fc30565,fc30613,fc30649,fc30238
CPU_SB="--account=def-maxwl --gres=none --export=ALL --nice=100 --exclude=$EXCL"
GRES=gpu:nvidia_h100_80gb_hbm3_1g.10gb:1
GPU_SB="--account=def-maxwl --gres=$GRES --export=ALL --exclude=fc10713,fc10715"
LDIR=${T434_C11G_LEDGER_DIR:-$REPO/${T434_RIVAL_LEDGERS:-cruxvault/results/t434/rivals}/gpu}   # tests point it elsewhere
LEDGER=$LDIR/JOBS.tsv
GLEDGER=$LDIR/GPU.tsv
SMOKE=${T434_C11G_SMOKE:-300}
RUNPY="$KIT/slurm/onion_kit/run.sh $KIT"

remote() {
  local rc=0
  ssh -o BatchMode=yes "$H" "$1" 2>/dev/null || rc=$?
  if [ "$rc" = 69 ] || [ "$rc" = 255 ]; then
    echo "ssh $H exited $rc: the tunnel is down. Run 'hpc up $H', then rerun." >&2; exit "$rc"
  fi
  return "$rc"
}
recorded() { [ -f "$LEDGER" ] && awk -F'\t' -v k="$1" 'NR>1 && $1==k{f=1} END{exit !f}' "$LEDGER"; }
gate() { (cd "$REPO" && PYTHONPATH="$REPO/src:$REPO" "$PY" -m tools.t434.budget gate --add "$1") >&2; }
record() {  # name job_id cpus time cap
  mkdir -p "$(dirname "$LEDGER")"
  [ -f "$LEDGER" ] || printf 'name\tcluster\tjob_id\tarray\tcpus\ttime_limit\tcpu_h_cap\tsubmitted_utc\n' > "$LEDGER"
  printf '%s\tfir\t%s\t\t%s\t%s\t%s\t%s\n' "$1" "$2" "$3" "$4" "$5" "$(date -u +%Y-%m-%dT%H:%M:%SZ)" >> "$LEDGER"
}
grecord() {  # name job_id hours
  [ -f "$GLEDGER" ] || printf 'name\tjob_id\tgres\ttime_limit_h\tgpu_h_cap\n' > "$GLEDGER"
  printf '%s\t%s\t%s\t%s\t%s\n' "$1" "$2" "$GRES" "$3" "$3" >> "$GLEDGER"
}
# submit name cpus mem hours cap gpu(0|1) env-prefix sbatch-tail
submit() {
  local name=$1 cpus=$2 mem=$3 hrs=$4 cap=$5 gpu=$6 envs=$7 tail=$8 sb=$CPU_SB
  [ "$gpu" = 1 ] && sb=$GPU_SB
  if recorded "$name"; then echo "refused: $name is already in $LEDGER" >&2; exit 1; fi
  local cmd="mkdir -p $G/logs && $envs sbatch --parsable $sb --job-name=$name --cpus-per-task=$cpus \
--mem=$mem --time=$hrs:00:00 --output=$G/logs/%x_%j.out $tail"
  if [ "${DRY_RUN:-0}" = 1 ]; then echo "$cmd" >&2; echo "DRY_$name"; return; fi
  gate "$cap" || { echo "budget gate refused $name (+$cap CPU-h)" >&2; exit 1; }
  local j
  j=$(remote "$cmd")
  j=${j%%;*}
  [[ "$j" =~ ^[0-9]+$ ]] || { echo "sbatch gave no job id for $name: $j" >&2; exit 1; }
  record "$name" "$j" "$cpus" "$hrs:00:00" "$cap"
  [ "$gpu" = 1 ] && grecord "$name" "$j" "$hrs"
  echo "$j"
}
edlink() {  # the eDICE work dir: symlinks to the C12 panel, never a copy or a rebuild
  echo "test -f $ED_SRC/panel.npy && test -f $ED_SRC/panel.json && mkdir -p $1 && \
ln -sfn $ED_SRC/panel.npy $1/panel.npy && ln -sfn $ED_SRC/panel.json $1/panel.json &&"
}
dep() { [ -n "${1:-}" ] && echo "--dependency=afterok:$1 --kill-on-invalid-dep=yes" || true; }
GENV="export OMP_NUM_THREADS=1 &&"

MODE=${1:?usage: rival_gpu.sh probe|train|predict|store|metrics <avocado|edice> ...}
RIVAL=${2:?rival: avocado or edice}
shift 2
case "$RIVAL" in avocado|edice) ;; *) echo "rival must be avocado or edice" >&2; exit 2 ;; esac
R=$G/$RIVAL
case "$MODE:$RIVAL" in
  probe:avocado)
    submit ${PFX}gpu_avocado_probe 1 40000M 2 2 1 "test -f $AV_PANEL/panel.json && $GENV" \
      "$RUNPY competitors/avocado/icc/icc.py train --panel $AV_PANEL --out $R/ckpt/probe.pt \
--smoke-steps $SMOKE --eval-every 100000" ;;
  probe:edice)
    submit ${PFX}gpu_edice_probe 1 40000M 2 2 1 "$(edlink $R/probe) $GENV" \
      "$RUNPY competitors/edice/icc/gpu.py probe --run $RUN --evalset $EV --work $R/probe \
--steps $SMOKE" ;;
  train:avocado)
    EP=${1:?epochs}; HR=${2:?hours}
    [[ "$EP" =~ ^[0-9]+$ && "$HR" =~ ^[0-9]+$ ]] || { echo "epochs, hours: integers" >&2; exit 2; }
    MAXH=$(awk -v h="$HR" 'BEGIN{printf "%.1f", h - 0.5}')
    submit ${PFX}gpu_avocado_train 1 40000M "$HR" "$HR" 1 "mkdir -p $R/ckpt $R/logs && $GENV" \
      "$RUNPY competitors/avocado/icc/icc.py train --panel $AV_PANEL --out $R/ckpt/avocado.pt \
--epochs $EP --max-hours $MAXH --eval-every 1000 --log $R/logs/train.jsonl" ;;
  train:edice)
    S=${1:?steps}; HR=${2:?hours}
    [[ "$S" =~ ^[0-9]+$ && "$HR" =~ ^[0-9]+$ ]] || { echo "steps, hours: integers" >&2; exit 2; }
    submit ${PFX}gpu_edice_train 1 40000M "$HR" "$HR" 1 "$(edlink $R/work) $GENV" \
      "$RUNPY competitors/edice/icc/gpu.py train --run $RUN --evalset $EV --work $R/work --steps $S" ;;
  predict:avocado)
    submit ${PFX}gpu_avocado_predict 16 64000M 4 24 0 "export OMP_NUM_THREADS=16 MKL_NUM_THREADS=16 &&" \
      "$(dep "${1:-}") $RUNPY competitors/avocado/icc/icc.py predict --run $RUN --evalset $EV \
--panel $AV_PANEL --ckpt $R/ckpt/avocado.pt --out $R/pred" ;;
  predict:edice)
    submit ${PFX}gpu_edice_predict 8 32000M 3 24 0 "export OMP_NUM_THREADS=8 &&" \
      "$(dep "${1:-}") $RUNPY competitors/edice/icc/run_icc.py predict --run $RUN --evalset $EV \
--work $R/work --out $R/pred" ;;
  store:*)
    ARGS=""
    while [ $# -gt 0 ]; do
      case "$1" in
        --pairs-from) ARGS="$ARGS --pairs-from ${2:?store}"; shift 2 ;;
        *) echo "unknown store option $1" >&2; exit 2 ;;
      esac
    done
    # OMP 1: the pair workers fork; no OpenMP pool may start before the fork
    submit "${PFX}gpu_${RIVAL}_store" 8 32000M 4 16 0 "export OMP_NUM_THREADS=1 &&" \
      "$RUNPY -m tools.t434.rival_store prepare$ARGS --pred $R/pred \
--run $RUN --evalset $EV --dispersion $R/fit.json --out $R/store --workers 8" ;;
  metrics:*)
    submit "${PFX}gpu_${RIVAL}_metrics" 20 80000M 3 36 0 \
      "export ONION_SCORE_PHASE=metrics ONION_PRED_STORE=$R/store ONION_REFS_FROM=$BASE \
ONION_SCORE_SAME_VIEW=1 ONION_KEEP_PRED_STORE=1 ONION_SCORE_WORKERS=16 ONION_STAGE=1 &&" \
      "$(dep "${1:-}") $KIT/slurm/onion_eval/score.sh $KIT $EV $R/score run $RUN" ;;
  *) echo "mode must be probe, train, predict, store or metrics" >&2; exit 2 ;;
esac
