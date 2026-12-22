#!/bin/bash
# t434 final, 2026-12-23 (D300): the clusters disconnect at the end of the day, so every remaining
# step must already be queued on Fir with SLURM dependencies. This script adds, once:
#   - the stores and metrics of the two GPU rivals (Avocado, eDICE), behind their live predicts;
#   - a second pass behind each job whose single timeout would strand a chain. A second pass P2 of
#     a job J is submitted `afternotok:J --kill-on-invalid-dep=yes` (SLURM cancels it when J ends
#     well); the step after them waits `afterany:J:P2` and checks the files itself. Array steps
#     that skip finished work (blend, entry, all-cell ridge) get a whole second chain `afterany`.
# Every sbatch passes the budget gate first; a name already in a ledger is refused. Run from the
# laptop: `bash slurm/t434/chain_eod.sh` (DRY_RUN=1 prints). It never touches a queued job.
set -euo pipefail
REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
PY=${PY:-/Users/mforooz/miniforge3/envs/candii/bin/python}
D=$REPO/cruxvault/results/t434/final
F=/scratch/mforooz/t434/final
K=$F/kit_T434F2
KIT=/project/def-maxwl/mforooz/onion_kit/T434AUDITFIX
R2=/scratch/mforooz/t434_rebuild_v2
TABLES=$R2/tables/eic_v1_7_acc34of34
EV=$R2/eval/eic_v1_7_acc34of34/evalset.json
RUN0=$F/runs/final_mm_nd_trainonly/seed0
ICC=$F/icc; W=$F/board; NN=$F/board_nn; JB=$F/jobs/finalboard_job.sh; T=$W/targets.tsv
RR=base_mm_nd_trainonly                  # the recipe's model_run name (store views)
RECIPE_SHA=$(shasum -a 256 "$REPO/cruxvault/results/t434/recipe/recipe_v2.json" | cut -d' ' -f1)
# the standing exclude list, plus the two nodes of the 16 h trainings (D299)
EX=fc10713,fc10715,fc30601,fc30568,fc30605,fc30564,fc30654,fc30435,fc30562,fc30355,fc30570,fc30455,fc30659,fc30565,fc30613,fc30649,fc30238,fc30343,fc30308
SB="sbatch --parsable --account=def-maxwl --gres=none --export=ALL --exclude=$EX"
DRY=${DRY_RUN:-0}
jid() { awk -F'\t' -v k="$2" 'NR>1 && $1==k{print $3}' "$1" | tail -1; }
# q <ledger> <name> <tasks> <cpus> <h:mm:ss> <mem> <array or -> <dependency or -> <logs> <env or -> <command>
q() {
  local L=$1 name=$2 n=$3 cpus=$4 tl=$5 mem=$6 arr=$7 dep=$8 logs=$9 envs=${10} cmd=${11}
  local have; have=$(jid "$L" "$name")
  if [ -n "$have" ]; then echo "$have"; echo "$name: recorded $have, skip" >&2; return 0; fi
  local cap; cap=$(awk -v n="$n" -v c="$cpus" -v t="$tl" 'BEGIN{split(t,p,":"); x=n*c*(p[1]+p[2]/60); printf "%d", (x==int(x))?x:int(x)+1}')
  local a="" out="$logs/%x_%j.out" dp="" e=""
  [ "$arr" = - ] || { a="--array=$arr"; out="$logs/%x_%A_%a.out"; }
  [ "$dep" = - ] || dp="--dependency=$dep --kill-on-invalid-dep=yes"
  [ "$envs" = - ] || e="export $envs && "
  local line="mkdir -p $logs && ${e}$SB --job-name=$name $a --cpus-per-task=$cpus --mem=$mem --time=$tl $dp --output=$out $cmd"
  if [ "$DRY" = 1 ]; then echo "DRY_$name"; echo "DRY +$cap: $line" >&2; return 0; fi
  (cd "$REPO" && PYTHONPATH="$REPO/src:$REPO" "$PY" -m tools.t434.budget gate --add "$cap") >&2 \
    || { echo "BUDGET GATE REFUSED $name (+$cap CPU-h)" >&2; exit 3; }
  local id; id=$(ssh -o BatchMode=yes fir "$line" </dev/null 2>/dev/null | tail -1 | cut -d';' -f1)
  [[ "$id" =~ ^[0-9]+$ ]] || { echo "sbatch gave no id for $name: '$id'" >&2; exit 1; }
  printf '%s\tfir\t%s\t%s\t%s\t%s\t%s\t%s\n' "$name" "$id" "${arr/#-/}" "$cpus" "$tl" "$cap" "$(date -u +%Y-%m-%dT%H:%M:%SZ)" >> "$L"
  echo "$name: $id (+$cap)" >&2; echo "$id"
}

# ---- 1. training: a second resume behind the seed-0 resume ------------------------------------
L=$D/JOBS.tsv; TV=$F/runs/final_mm_nd_trainval/seed0
q "$L" t434_final_tv_s0_r3 1 12 12:00:00 48000M - "afternotok:$(jid "$L" t434_final_tv_s0_r2)" "$TV" - \
  "$K/slurm/minicandi/train.sh $K $F/configs/final_mm_nd_trainval.json $TABLES 0 $TV cpu" >/dev/null

# ---- 2. GPU rivals: second-pass predict, store, metrics ----------------------------------------
L=$D/rivals/gpu/JOBS.tsv; G=$F/rivals/gpu; RP="$K/slurm/onion_kit/run.sh $K"
AP=$(jid "$L" t434_frival_gpu_avocado_predict); EP=$(jid "$L" t434_frival_gpu_edice_predict); ET=$(jid "$L" t434_frival_gpu_edice_train)
A2=$(q "$L" t434_frival_gpu_avocado_predict_p2 1 16 10:00:00 64000M - "afternotok:$AP" "$G/logs" "OMP_NUM_THREADS=16 MKL_NUM_THREADS=16" \
  "$RP competitors/avocado/icc/icc.py predict --run $RUN0 --evalset $EV --panel $F/rivals/avocado/panel --ckpt $G/avocado/ckpt/avocado.pt --out $G/avocado/pred")
# eDICE: the second predict runs only when the training ended well (a mid-training ckpt.pt exists)
E2=$(q "$L" t434_frival_gpu_edice_predict_p2 1 8 10:00:00 32000M - "afternotok:$EP,afterok:$ET" "$G/logs" "OMP_NUM_THREADS=8" \
  "$RP competitors/edice/icc/run_icc.py predict --run $RUN0 --evalset $EV --work $G/edice/work --out $G/edice/pred")
for rv in avocado edice; do
  case $rv in avocado) p1=$AP; p2=$A2 ;; *) p1=$EP; p2=$E2 ;; esac
  s=$(q "$L" t434_frival_gpu_${rv}_store 1 8 10:00:00 32000M - "afterany:$p1:$p2" "$G/logs" "OMP_NUM_THREADS=1" \
    "$RP -m tools.t434.rival_store prepare --pairs-from $F/rivals/average/store --pred $G/$rv/pred --run $RUN0 --evalset $EV --dispersion $G/$rv/fit.json --out $G/$rv/store --workers 8")
  q "$L" t434_frival_gpu_${rv}_metrics 1 20 6:00:00 80000M - "afterok:$s" "$G/logs" \
    "ONION_SCORE_PHASE=metrics ONION_PRED_STORE=$G/$rv/store ONION_REFS_FROM=$ICC/baselines ONION_SCORE_SAME_VIEW=1 ONION_KEEP_PRED_STORE=1 ONION_SCORE_WORKERS=16 ONION_STAGE=1" \
    "$K/slurm/onion_eval/score.sh $K $EV $G/$rv/score run $RUN0" >/dev/null
done

# ---- 3. board 4: second passes of the three jobs still queued -----------------------------------
L=$D/icc/JOBS.tsv; RUNS=$F/runs/final_mm_nd_trainonly
MENV="ONION_SCORE_PHASE=metrics ONION_REFS_FROM=$ICC/baselines ONION_SCORE_WORKERS=16 ONION_KEEP_PRED_STORE=1"
q "$L" t434_ficc_s1_metrics_p2 1 20 8:00:00 80000M - "afternotok:$(jid "$L" t434_ficc_s1_metrics_r2)" "$ICC/logs" \
  "$MENV ONION_PRED_STORE=$ICC/pred_store/seed1" "$KIT/slurm/onion_eval/score.sh $KIT $EV $RUNS/seed1/p256_sv run $RUNS/seed1" >/dev/null
E1=$(jid "$L" t434_ficc_ensemble_r2); M1=$(jid "$L" t434_ficc_metrics_ens3_r2)
EN2=$(q "$L" t434_ficc_ensemble_p2 1 4 10:00:00 16000M - "afternotok:$E1" "$ICC/logs" - \
  "$KIT/slurm/t434/icc_recipe_job.sh ensemble $KIT $ICC/ens3 $ICC/pred_store/seed0 $ICC/pred_store/seed1 $ICC/pred_store/seed2")
q "$L" t434_ficc_metrics_ens3_p2 1 24 6:00:00 96000M - "afternotok:$M1,afterany:$EN2" "$ICC/logs" \
  "$MENV ONION_PRED_STORE=$ICC/ens3" "$KIT/slurm/onion_eval/score.sh $KIT $EV $ICC/scores/ens3 run $RUNS/seed0" >/dev/null

# ---- 4. validation board: a second chain behind the first collect (finished work is skipped) ----
L=$D/board/JOBS.tsv; LG=$W/logs; FUSED=$W/cores_late; VIEW=$W/store_view; AVGCTL=$F/avg_control_v17.h5
WEIGHT=$("$PY" -c 'import json,sys; print(json.load(open(sys.argv[1]))["cross_cell"]["weight"])' "$REPO/cruxvault/results/t434/recipe/recipe_v2.json")
FENV="KIT=$KIT WEIGHT=$WEIGHT TABLES=$TABLES AVERAGE=$R2/aux/eic_v1_7_acc34of34_average.h5"
C1=$(jid "$L" t434_fboard_collect_r2)
# the mean again only if the first mean failed (a rerun beside a reader of its files is unsafe)
MN=$(q "$L" t434_fboard_coremean_p2 1 2 8:00:00 8000M - "afternotok:$(jid "$L" t434_fboard_coremean_r1)" "$LG" - \
  "$KIT/slurm/t434/core_job.sh mean $KIT $F/cores final_mm_nd_trainonly 0,1,2 val arithmetic")
chain2() {  # chain2 <suffix of the names> <fused> <view> <entry dir> <dependency of the blend>
  local b e
  b=$(q "$L" t434_fboard_${1}blend_p2$5 45 4 1:30:00 16000M "0-44%12" "$6" "$LG" "STEPS=blend FUSED=$2 $FENV" \
    "$KIT/slurm/t434/fusion_job.sh $3 $RR val all $T")
  e=$(q "$L" t434_fboard_${1}entry_p2$5 45 5 1:30:00 20000M "0-44%12" "afterany:$b" "$LG" - \
    "$JB entry $KIT $4 $3 $2 $T $TABLES $AVGCTL $RECIPE_SHA")
  q "$L" t434_fboard_${1}collect_p2$5 1 2 1:00:00 8000M - "afterany:$e" "$LG" - "$JB collect $KIT $4 45" >/dev/null
}
chain2 "" "$FUSED" "$VIEW" "$W/entry_v2" "" "afterany:$C1:$MN"
# the three extra arms: the all-cell ridge again for the tasks not yet finished at submission
# (a finished target is skipped), then blend, entry, collect behind each arm's first collect
RD=$(jid "$L" t434_fboard_nn_ridge)
RD2=$(q "$L" t434_fboard_nn_ridge_p2 23 10 6:00:00 40000M "22-44%12" "afterany:$RD" "$NN/logs" - \
  "$JB nnridge $KIT $F/jobs/nn_ridge.py $T $TABLES $R2/aux/eic_v1_7_acc34of34_average.h5 $NN/ridge_all")
LG=$NN/logs
for a in allcell_mean3 allcell_seed0 shipped_seed0; do
  case $a in *mean3) v=$NN/view_mean3 ;; *) v=$NN/view_seed0 ;; esac
  c=$(jid "$L" t434_fboard_nn_collect_$a)
  case $a in allcell*) dp="afterany:$c:$RD2" ;; *) dp="afterany:$c" ;; esac
  chain2 "nn_" "$NN/fused_$a" "$v" "$NN/entry_$a" "_$a" "$dp"
done
echo "chain_eod: done" >&2
