#!/bin/bash
# t434 FINAL blind entry: recipe v2 with the final train+val models (tables eic_v1_7_acc34of34)
# on the EIC blind boards MOESM2 and MOESM4. Looks blind2_moesm2 and blind2_moesm4. Runs on the
# laptop. NOT run until the PI registers the two looks: text and commands in
# cruxvault/results/t434/final/BLIND_REGISTRATION.md.
#
#   bash slurm/t434/submit_finalblind.sh          plan: the order verdict, the settings, the steps;
#                                                 no ssh, nothing submitted
#   bash slurm/t434/submit_finalblind.sh run      one pass of the chain; repeat until it prints
#                                                 `blind2: done` (each pass does what is due and
#                                                 exits; PENDING = a job or a Globus task runs)
#   bash slurm/t434/submit_finalblind.sh status   one line per recorded job; submits nothing
#
# REFUSAL. `run` first runs cruxvault/results/t434/blind2/order.py check: both looks are rows of
# prereg/LOOKS.tsv, they register recipe_v2.json's sha256, and the registration commit is on
# origin/exp/t434-final-recipe and older than every blind job. If the check refuses, the script
# exits 2 before any ssh: no job, no transfer, no folder. This is stricter than entry 1, whose
# ridge ran before the registration.
#
# Steps of one `run` pass, in order. Nothing here waits on a person once the looks are registered
# and the freeze file names the three run copies (BLIND_REGISTRATION.md section 5).
#   1 training   Fir: the three train+val jobs t434_final_tv_s<k>[_r1] (final/JOBS.tsv) are COMPLETED
#   2 ridge      Fir: submit_blind.sh blind2 ridge on kit T434AUDITFIX with TABLES and AVERAGE of
#                the new tables (training rows only; 51 tasks)
#   3 Average    Fir job t434_b2_avg_blind: the blind leave-one-cell-out Average of the new tables
#                (the command submit_final.sh deferred; its DROP list is read from that file)
#   4 stats      covariates.json and measurements.tsv of the training tables -> Nibi, the same
#                path (two metadata files; the class-typical covariates read them, D29)
#   5 chain      cruxvault/results/t434/blind2/runall.sh with the final names: kit push to Nibi,
#                checkpoints, Globus CLI moves (blind Average, ridge folder; no manual stop), the
#                blind role check of the Average, run copies, freeze check, gates, stamps, probe,
#                cores, mean, blend, entry, collect, pull
# Fir /project is at its file limit: on Fir this entry reads kit T434AUDITFIX and writes only
# under /scratch. On Nibi the kit and the six small run folders go to /project, as entry 1.
# Budget: every sbatch passes `python -m tools.t434.budget gate --add <cap>` (here and in
# submit_blind.sh, submit_core.sh, runall.sh). ssh exit 69 or 255: run `hpc up <cluster>`.
set -euo pipefail
REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
PY=${PY:-/Users/mforooz/miniforge3/envs/candii/bin/python}
MODE=${1:-plan}
D=$REPO/cruxvault/results/t434/blind2
LEDGER=$D/JOBS.tsv
TRAIN_LEDGER=$REPO/cruxvault/results/t434/final/JOBS.tsv
die() { echo "submit_finalblind: $*" >&2; exit 2; }

export KITID=${KITID:-T434FINALB}            # Nibi kit, pushed from this checkout by runall.sh
export KITID_FIR=T434AUDITFIX                # Fir kit: exists; never pushed (file limit)
export TVNAME=final_mm_nd_trainval
export RUN=${TVNAME}_blindavg                # the run copies the blind cores read
export TV_FIR=/scratch/mforooz/t434/final/runs/$TVNAME
export BAVGNAME=eic_v1_7_acc34of34_nd_trainval_blind_average.h5
export MMT=/scratch/mforooz/t434/final/runs/mm_tracks_eic_v1_7_acc34of34_nd.tsv
TABLES=/scratch/mforooz/t434_rebuild_v2/tables/eic_v1_7_acc34of34
export STATS_TABLES=$TABLES
export RIDGE_ENV="TABLES=$TABLES AVERAGE=/scratch/mforooz/t434_rebuild_v2/aux/eic_v1_7_acc34of34_average.h5"
# blind tables, evaluation set and freeze file on the complete dataset (built 2026-12-22, D290)
export TABLES_BLIND=/scratch/mforooz/t399/blind/tables/eic_v1_7_acc34of34_blind_t434_cap50M
export EVALSET=/scratch/mforooz/t399/blind/eval_tv_cap50M_v17/evalset_blind.json
export FREEZE=/scratch/mforooz/t399/blind/eval_tv_cap50M_v17/FREEZE.md
export AVGCTL=/scratch/mforooz/t434/final/avg_control_v17.h5   # control rebuilt on the new tables (D281)
export RIDGE_TIME=2:00:00                    # as the validation ridge of the new tables
export KIT_FIR=/project/def-maxwl/mforooz/onion_kit/$KITID_FIR
AUX=/scratch/mforooz/t434/aux
BAVG=$AUX/$BAVGNAME
CFG_TV=/scratch/mforooz/t434/final/configs/final_mm_nd_trainval.json
EXCL_FIR=fc10713,fc10715,fc30601,fc30568,fc30605,fc30564,fc30654,fc30435,fc30562,fc30355,fc30570,fc30455,fc30659,fc30565,fc30613,fc30649,fc30238
SB="bash $REPO/slurm/t434/submit_blind.sh blind2"
FETCH=(); [ -n "${NO_FETCH:-}" ] && FETCH=(--no-fetch)
export PYTHONPATH="$REPO/src:$REPO"

order_check() { (cd "$REPO" && "$PY" "$D/order.py" check --ledger "$LEDGER" ${FETCH[@]+"${FETCH[@]}"}); }
remote() {  # cluster command
  local rc=0
  ssh -o BatchMode=yes "$1" "$2" </dev/null 2>/dev/null || rc=$?
  if [ "$rc" = 69 ] || [ "$rc" = 255 ]; then
    echo "ssh $1 exited $rc: the tunnel is down. Run 'hpc up $1', then rerun." >&2; exit 69
  fi
  return "$rc"
}
jobid() { [ -f "$1" ] && awk -F'\t' -v k="$2" 'NR>1 && $1==k{print $3}' "$1" | tail -1 || true; }
state() { remote fir "sacct -j $1 -X -n -P -o State" | awk '{print $1}' | sort -u | tr '\n' ' ' || true; }
live() { case " $1" in *" PENDING "*|*" RUNNING "*|*" CONFIGURING "*|*" REQUEUED "*|*" COMPLETING "*) return 0 ;; esac; return 1; }

case "$MODE" in
  plan)
    echo "== submit_finalblind: plan (no ssh; nothing is submitted, moved or recorded)"
    if order_check; then echo "order: passed"; else echo "order: REFUSED (run refuses, exit 2, until the looks are registered and pushed)"; fi
    echo "looks: blind2_moesm2 blind2_moesm4; registration text: cruxvault/results/t434/final/BLIND_REGISTRATION.md"
    echo "model: fir:$TV_FIR/seed{0,1,2} -> nibi:/project/def-maxwl/mforooz/ONION/runs_t434/$RUN/seed{0,1,2}"
    echo "kits: fir $KITID_FIR (existing), nibi $KITID (pushed by the chain)"
    echo "tables: $TABLES; ridge env: $RIDGE_ENV; ridge limit $RIDGE_TIME"
    echo "blind Average: fir:$BAVG (job t434_b2_avg_blind), then Globus CLI -> nibi, the same path"
    sed -n '/^#   1 training/,/^#                cores, mean/p' "${BASH_SOURCE[0]}"
    DRY_RUN=1 $SB plan | sed 's/^/  /'
    exit 0 ;;
  status) exec bash "$D/runall.sh" --status ;;
  run) ;;
  stage) STAGE_ONLY=1 ;;   # D300: only the steps that read no blind data and need no look:
                           # the ridge and the blind Average on Fir (training rows only), the
                           # training tables' metadata, the finished checkpoints and the kit on Nibi
  *) die "usage: submit_finalblind.sh [plan|stage|run|status]" ;;
esac
STAGE_ONLY=${STAGE_ONLY:-0}
if [ "$STAGE_ONLY" = 0 ]; then

# The refusal comes first: before any ssh, any sbatch and any transfer.
order_check >&2 || die "the blind looks are not registered (cruxvault/results/t434/final/BLIND_REGISTRATION.md section 5); nothing was done"

# 1 training: a seed is finished when its run folder holds DONE and ckpt.pt (a seed can end in a
# resume job, so the job state of the first submission does not decide; D299, D300)
for s in 0 1 2; do
  remote fir "test -s $TV_FIR/seed$s/ckpt.pt && test -e $TV_FIR/seed$s/DONE" \
    || { echo "PENDING training seed $s: fir:$TV_FIR/seed$s has no DONE yet (jobs t434_final_tv_s${s}_r*: $TRAIN_LEDGER)"; exit 0; }
done
fi   # STAGE_ONLY
remote fir "test -s $KIT_FIR/slurm/t406/final_job.sh && test -s $TABLES/measurements.tsv && test -s $CFG_TV" \
  || { echo "STOP: fir kit $KIT_FIR, $TABLES or $CFG_TV is missing" >&2; exit 1; }

# 2 ridge (training rows only)
[ -n "$(jobid "$LEDGER" t434_b2_ridge)" ] || $SB ridge

# 3 blind Average on Fir
if [ -z "$(jobid "$LEDGER" t434_b2_avg_blind)" ] && ! remote fir "test -s $BAVG && test -s $BAVG.digest.json"; then
  DROP=$(awk -F= '/^DROP=/{print $2}' "$REPO/slurm/t434/submit_final.sh")
  [ -n "$DROP" ] || { echo "STOP: no DROP list in slurm/t434/submit_final.sh" >&2; exit 1; }
  (cd "$REPO" && "$PY" -m tools.t434.budget gate --add 9) >&2 || die "budget gate refused t434_b2_avg_blind (+9 CPU-h)"
  j=$(remote fir "mkdir -p $AUX /scratch/mforooz/t434/blind2/logs && sbatch --parsable --account=def-maxwl --gres=none --export=ALL --exclude=$EXCL_FIR --job-name=t434_b2_avg_blind --cpus-per-task=3 --mem=12000M --time=3:00:00 --output=/scratch/mforooz/t434/blind2/logs/%x_%j.out $KIT_FIR/slurm/t406/final_job.sh avgtool $KIT_FIR $KIT_FIR 'build --tables $TABLES --config $CFG_TV --out $BAVG --drop $DROP' 'digest --average $BAVG --out $BAVG.digest.json'")
  j=${j%%;*}; [[ "$j" =~ ^[0-9]+$ ]] || { echo "STOP: sbatch gave no id for t434_b2_avg_blind: $j" >&2; exit 1; }
  [ -f "$LEDGER" ] || printf 'name\tcluster\tjob_id\tarray\tcpus\ttime_limit\tcpu_h_cap\tsubmitted_utc\n' > "$LEDGER"
  printf 't434_b2_avg_blind\tfir\t%s\t\t3\t3:00:00\t9\t%s\n' "$j" "$(date -u +%Y-%m-%dT%H:%M:%SZ)" >> "$LEDGER"
  echo "t434_b2_avg_blind $j"
fi
id=$(jobid "$LEDGER" t434_b2_avg_blind)
if [ -n "$id" ]; then
  st=$(state "$id")
  if live "$st"; then echo "PENDING blind Average ($id: $st)"; [ "$STAGE_ONLY" = 1 ] || exit 0; fi
  live "$st" || remote fir "test -s $BAVG && test -s $BAVG.digest.json" || { echo "STOP: blind Average job $id ended '$st' without $BAVG" >&2; exit 1; }
fi

# 4 the training tables' two metadata files on Nibi (never a dataset)
for f in covariates.json measurements.tsv; do
  a=$(remote fir "md5sum $TABLES/$f" | awk '{print $1}')
  b=$(remote nibi "md5sum $TABLES/$f 2>/dev/null" | awk '{print $1}' || true)
  [ -n "$a" ] || { echo "STOP: fir:$TABLES/$f missing" >&2; exit 1; }
  if [ "$a" != "$b" ]; then
    t=$(mktemp -d); rsync -a -e 'ssh -o BatchMode=yes' "fir:$TABLES/$f" "$t/"
    remote nibi "mkdir -p $TABLES" >/dev/null
    rsync -a -e 'ssh -o BatchMode=yes' "$t/$f" "nibi:$TABLES/$f"; rm -rf "$t"
    b=$(remote nibi "md5sum $TABLES/$f" | awk '{print $1}')
    [ "$a" = "$b" ] || { echo "STOP: $f md5 differs after the copy" >&2; exit 1; }
    echo "copied $f of the training tables to Nibi (md5 $a)"
  fi
done

if [ "$STAGE_ONLY" = 1 ]; then
  # finished train-plus-validation checkpoints -> Nibi (models, never a dataset), as runall.sh P2
  TVN=/project/def-maxwl/mforooz/ONION/runs_t434/$TVNAME
  for s in 0 1 2; do
    remote fir "test -e $TV_FIR/seed$s/DONE" || { echo "seed $s: training not finished; not staged"; continue; }
    a=$(remote fir "md5sum $TV_FIR/seed$s/ckpt.pt" | awk '{print $1}')
    b=$(remote nibi "md5sum $TVN/seed$s/ckpt.pt 2>/dev/null" | awk '{print $1}' || true)
    if [ "$a" != "$b" ]; then
      t=$(mktemp -d); rsync -a -e 'ssh -o BatchMode=yes' "fir:$TV_FIR/seed$s/ckpt.pt" "fir:$TV_FIR/seed$s/run.json" "fir:$TV_FIR/seed$s/DONE" "$t/"
      remote nibi "mkdir -p $TVN/seed$s" >/dev/null; rsync -a -e 'ssh -o BatchMode=yes' "$t/" "nibi:$TVN/seed$s/"; rm -rf "$t"
      b=$(remote nibi "md5sum $TVN/seed$s/ckpt.pt" | awk '{print $1}')
    fi
    [ "$a" = "$b" ] && echo "seed $s checkpoint on Nibi (md5 $a)" || { echo "STOP: ckpt seed $s md5 differs" >&2; exit 1; }
  done
  echo "stage: done. Not staged: the Nibi kit $KITID (pushed by run), the transfers of the ridge and the blind Average (they follow their jobs), every job that needs a look."
  exit 0
fi
# 5 the chain
exec bash "$D/runall.sh"
