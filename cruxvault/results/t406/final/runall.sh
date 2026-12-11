#!/bin/bash
# t406 E6: the final EIC entry (PI 2026-12-11, DECISIONS.md "train the final EIC entry now").
# miniCANDI t401 extended-counts recipe trained on EIC train+val (seeds 0, 1, 2) -> the fair blind
# predict per seed -> the per-bin mean of mu over seeds -> the truth-matched render + mixed control of
# E5 -> one MOESM2 + MOESM4 score. Rebuilds this folder:
#   bash runall.sh     (no arguments; skip-if-exists; every job is in JOBS.txt and never resubmitted)
#   0. Fir: no `train_s0` line: slurm/t406/final_train.sh (train+val Average and blind Average builds,
#      pre-flight, 3 training jobs). Round 1 (r1_* lines) failed at its pre-flight; never resubmit it.
#   1. Fir -> Nibi: when smoke.json says ok and seed*/DONE exist: copy each seed's run files (ckpt 4 MB)
#      through the laptop, check the tables hash and config. Gate: the blind Average is on Nibi (Globus,
#      by a person) with the Fir digest; a Nibi job recomputes the digest and the blind role check (0 bad
#      ids). Then 3 rundir jobs (checkpoint config average_h5 -> the blind Average).
#   2. Nibi (PI yes 2026-12-11 to ~1,450 CPU-h; stop limit ~1,500 CPU-h for predict, render, score;
#      fair predict measured 483.8 CPU-h per seed, FP_blind 29905882 + 29953856): 3 predict arrays, the seed-average array, the spread array, the render array, collect.
#      Round 1 of step 2 (predict_s*, avg, spread, render, collect lines) failed: PredictRefused, the runs were not
#      in FREEZE.md; cancelled, the runs added to FREEZE.md (2026-12-11, PI yes), resubmitted as *_r2. Never resubmit round 1.
#   3. pull board_stats.tsv, board_moesm2.tsv, board_moesm4.tsv, nmse.tsv, covariates.tsv, spread;
#      tables (tools/t406/final_report.py); cost; MANIFEST.tsv.
# ssh exit 69/255: `hpc up fir` / `hpc up nibi`.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
REPO=$(cd ../../../.. && pwd)
PY=${PY:-/Users/mforooz/miniforge3/envs/candii/bin/python}
FR=/project/def-maxwl/mforooz/ONION/runs_t406_final/combo_w2x_ext_trainval_r2   # Fir runs (round 2)
NR=/project/def-maxwl/mforooz/ONION/runs_t406_final/combo_w2x_ext_trainval_r2   # Nibi copies
O=/scratch/mforooz/t406/E6                                                       # Nibi work
FP=/scratch/mforooz/t406/FP_blind
KIT=/scratch/mforooz/t399/kit/T399
TABLES=/scratch/mforooz/t399/blind/tables/eic_v1_3_blind_t399_cap50M
STATS=/project/def-maxwl/mforooz/ONION/tables/eic_v1_3
EV=/scratch/mforooz/t399/blind/eval_tv_cap50M/evalset_blind.json
FREEZE=/scratch/mforooz/t399/blind/eval_tv_cap50M/FREEZE.md
SCORER=/scratch/mforooz/t399/entry/code
SRC=/scratch/mforooz/t406/entry/blind_t401_seed0_cap50M_fair        # grid lengths only (read)
ENTRY=/scratch/mforooz/t406/entry/blind_final_trainval_3seed_truthmatched
BAVG=$O/aux/eic_v1_3_trainval_blind_average.h5   # train+val blind Average, built on Fir (blindavg job), moved by Globus
FBAVG=/scratch/mforooz/t406/E6/aux/eic_v1_3_trainval_blind_average.h5   # its Fir path
AVGC=/scratch/mforooz/t406/E5/avg_sum.h5                             # E5 class-average control
TSHA=8a1b1b32bed6cd00b6713bd9e12222d1abc080813e37d2b05fb732feaf58e068  # train-only seed-0 tables
N=51
PTIME=${PTIME:-12:00:00}   # FP_blind predict: 2 of 51 tasks hit its 8 h limit
REASON="t406 E6: final EIC model (train+val, 3 seeds), fair protocol; DECISIONS.md 2026-12-11"
TMP=${TMPDIR:-/tmp}/t406_e6_runs

remote() {
  local h=$1 rc=0
  ssh -o BatchMode=yes "$h" "$2" 2>/dev/null || rc=$?
  if [ "$rc" = 69 ] || [ "$rc" = 255 ]; then
    echo "ssh $h exited $rc: the tunnel is down. Run 'hpc up $h', then rerun." >&2; exit "$rc"
  fi
  return "$rc"
}
jobline() { [ -f JOBS.txt ] && awk -F'\t' -v k="$1" '$1==k{print $2}' JOBS.txt | tail -1 || true; }
record() { printf '%s\t%s\n' "$1" "$2" >> JOBS.txt; }
live() { case "$1" in *PENDING*|*RUNNING*|*REQUEUED*|*CONFIGURING*|*COMPLETING*) return 0 ;; esac; return 1; }
states() { { remote "$1" "squeue -h -j $2 -o %T" || true; remote "$1" "sacct -S 2026-12-11 -j $2 -X -n -o State%20" || true; } </dev/null | tr -s ' \n' ' '; }
sub() { remote nibi "cd $O && sbatch --parsable --gres=none $1" | cut -d';' -f1; }

# 0. Fir: pre-flight + training
if [ -z "$(jobline train_s0)" ]; then
  bash "$REPO/slurm/t406/final_train.sh"
  remote fir "cat $FR/jobs.tsv" >> JOBS.txt; exit 0
fi

# 1. training done -> run dirs on Nibi
if [ -z "$(jobline rundir_s0)" ]; then
  remote fir "grep -q '\"ok\": true' $FR/smoke.json" || { echo "PENDING/FAILED smoke $(jobline smoke): $(states fir "$(jobline smoke)")"; exit 0; }
  for s in 0 1 2; do
    if ! remote fir "test -e $FR/seed$s/DONE"; then
      echo "PENDING train_s$s $(jobline train_s$s): $(states fir "$(jobline train_s$s)") last: $(remote fir "tail -1 $FR/seed$s/log.jsonl 2>/dev/null | cut -c1-120" || true)"; exit 0
    fi
  done
  mkdir -p "$TMP"
  for s in 0 1 2; do
    rsync -a -e 'ssh -o BatchMode=yes' "fir:$FR/seed$s/ckpt.pt" "fir:$FR/seed$s/run.json" "fir:$FR/seed$s/DONE" "fir:$FR/seed$s/log.jsonl" "$TMP/seed$s/"
    "$PY" -c "import json,sys; d=json.load(open('$TMP/seed$s/run.json')); c=d['config']; \
sys.exit(0 if d['tables_sha256']=='$TSHA' and c.get('train_on_validation') is True and d['steps']==d['total_steps']==20000 and d['seed']==$s else 1)" \
      || { echo "seed $s: run.json fails the tables / config / steps check" >&2; exit 1; }
    remote nibi "mkdir -p $NR/seed$s"
    rsync -a -e 'ssh -o BatchMode=yes' "$TMP/seed$s/" "nibi:$NR/seed$s/"
  done
  remote nibi "mkdir -p $O/code/tools/t406 $O/logs $O/aux $O/check"
  rsync -a --delete --exclude __pycache__ -e 'ssh -o BatchMode=yes' "$REPO/tools/t406/" "nibi:$O/code/tools/t406/"
  rsync -a -e 'ssh -o BatchMode=yes' "$REPO/slurm/t406/final_job.sh" "nibi:$O/final_job.sh"
  FD=$(remote fir "cat $FBAVG.digest.json" || true)
  if [ -z "$FD" ] || ! remote nibi "test -e $BAVG"; then
    echo "WAITING: Globus fir:$FBAVG -> nibi:$BAVG (alliancecan#fir-globus -> alliancecan#nibi), done by a person" >&2; exit 0
  fi
  if [ -z "$(jobline bavgcheck)" ]; then
    printf '%s\n' "$FD" > fir_blind_average.digest.json
    rsync -a -e 'ssh -o BatchMode=yes' fir_blind_average.digest.json "nibi:$O/check/fir_blind_average.digest.json"
    rsync -a -e 'ssh -o BatchMode=yes' "$REPO/tools/minicandi/configs/t406/final_combo_w2x_ext_trainval.json" "nibi:$O/config/"
    J=$(sub "--job-name=t406_e6_bavgcheck --time=1:00:00 --cpus-per-task=2 --mem=16G --output=$O/logs/%x_%j.out \
      $O/final_job.sh avgtool $O/code $KIT 'digest --average $BAVG --out $O/check/nibi_blind_average.digest.json' \
      'check --tables $TABLES --config $O/config/final_combo_w2x_ext_trainval.json --mode blind --average $BAVG --out $O/check/nibi_blindavg_vs_final_blind.tsv'")
    record bavgcheck "$J"; echo "SUBMITTED bavgcheck $J (Nibi)"; exit 0
  fi
  s=$(states nibi "$(jobline bavgcheck)"); if live "$s"; then echo "PENDING bavgcheck"; exit 0; fi
  remote nibi "cmp -s $O/check/fir_blind_average.digest.json $O/check/nibi_blind_average.digest.json" \
    || { echo "blind Average digest on Nibi differs from Fir" >&2; exit 1; }
  rsync -a -e 'ssh -o BatchMode=yes' "nibi:$O/check/nibi_blindavg_vs_final_blind.tsv" rolecheck_nibi_blindavg_vs_final_blind.tsv
  awk -F'\t' 'NR>1{b+=$3} END{exit (b==0)?0:1}' rolecheck_nibi_blindavg_vs_final_blind.tsv \
    || { echo "the blind Average fails the blind role check" >&2; exit 1; }
  for s in 0 1 2; do
    J=$(sub "--job-name=t406_e6_rundir --time=0:30:00 --cpus-per-task=1 --mem=8G --output=$O/logs/%x_%j.out \
      $O/final_job.sh rundir $O/code $KIT $NR/seed$s $BAVG $NR/seed${s}_blindavg")
    record "rundir_s$s" "$J"; echo "SUBMITTED rundir_s$s $J (Nibi)"
  done
  exit 0
fi

# 2. predict -> average -> render -> collect (budget gate)
if [ -z "$(jobline predict_r2_s0)" ]; then
  for s in 0 1 2; do remote nibi "test -e $NR/seed${s}_blindavg/SOURCE.md" || { echo "rundir_s$s not done" >&2; exit 1; }; done
  if remote nibi "test -e $ENTRY/raw"; then echo "$ENTRY/raw exists: already built; never resubmit" >&2; exit 1; fi
  remote nibi "cd $O/code && python3 tools/t406/fair_protocol.py cov --tables $TABLES --stats-tables $STATS \
    --evalset $EV --split blind --pred $O/pred_avg --out $O/cov_fair.tsv" >&2
  # the fair covariates must equal the current entry's except the predicted-control path (column 6)
  remote nibi "diff <(cut -f1-5,7- $O/cov_fair.tsv) <(cut -f1-5,7- $SRC/covariates.tsv)" \
    || { echo "cov_fair.tsv differs from the current fair entry beyond the control path" >&2; exit 1; }
  remote nibi "mkdir -p $ENTRY/logs && awk -F'\t' 'BEGIN{OFS=FS} NR==1{print; next} \$2==\"chip\"{\$3=60000000; \$5=(\$11==\"narrow_histone\")?210:180; \$15=\$5; \$7=60000000; \$16=150; \$6=\"mixed: 0.5 predicted + 0.5 class-average training control ($AVGC)\"} \$2!=\"chip\"{\$3=100000000; \$5=73; \$15=73} {\$12=\"truthmatched_class\"; print}' $O/cov_fair.tsv > $ENTRY/covariates.tsv"
  P=()
  for s in 0 1 2; do
    J=$(sub "--job-name=t406_e6_pred_s$s --time=$PTIME --cpus-per-task=4 --mem=16000M --array=0-$((N - 1))%12 \
      --output=$O/logs/%x_%A_%a.out $FP/submit_fair_val.sh predict $O/code $KIT --run $NR/seed${s}_blindavg \
      --tables $TABLES --stats-tables $STATS --evalset $EV --split blind --allow-blind --freeze $FREEZE \
      --out $O/pred_s$s --repeat-blind-reason \"$REASON\"")
    record "predict_r2_s$s" "$J"; P+=("$J")
  done
  DEP=$(IFS=:; echo "${P[*]}")
  PS="$O/pred_s0 $O/pred_s1 $O/pred_s2"
  A=$(sub "--job-name=t406_e6_avg --time=1:00:00 --cpus-per-task=1 --mem=16G --array=0-$((N - 1))%12 \
    --dependency=afterok:$DEP --output=$O/logs/%x_%A_%a.out $O/final_job.sh avg $O/code $O/pred_avg $PS")
  record avg_r2 "$A"
  SP=$(sub "--job-name=t406_e6_spread --time=1:00:00 --cpus-per-task=1 --mem=16G --array=0-$((N - 1))%12 \
    --dependency=afterok:$DEP --output=$O/logs/%x_%A_%a.out $O/final_job.sh spread $O/code $O/spread $PS")
  record spread_r2 "$SP"
  R=$(sub "--job-name=t406_e6_render --time=3:00:00 --cpus-per-task=2 --mem=48G --array=0-$((N - 1))%12 \
    --dependency=aftercorr:$A --output=$O/logs/%x_%A_%a.out \
    $O/final_job.sh render $O/code $O/cov_fair.tsv $O/pred_avg $SRC $ENTRY $AVGC $SCORER")
  record render_r2 "$R"
  C=$(sub "--job-name=t406_e6_collect --time=0:30:00 --cpus-per-task=2 --mem=8G --dependency=afterany:$R \
    --output=$O/logs/%x_%j.out $FP/submit_fair_val.sh collect $FP/code $SCORER blind $ENTRY")
  record collect_r2 "$C"
  echo "SUBMITTED predict ${P[*]} avg $A spread $SP render $R collect $C (Nibi)"; exit 0
fi

# 3. progress, pull, tables
C=$(jobline collect_r2)
s=$(states nibi "$C")
if live "$s"; then
  echo "PENDING collect $C; predicted $(remote nibi "ls $O/pred_s0/done $O/pred_s1/done $O/pred_s2/done 2>/dev/null | grep -c json" || echo 0) of $((3 * N)); scored $(remote nibi "ls $ENTRY/scores 2>/dev/null | grep -c moesm4_" || echo 0) of $N"; exit 0
fi
case "$s" in *COMPLETED*) ;; *) echo "collect $C: $s" >&2; exit 1 ;; esac
for f in board_stats.tsv board_moesm2.tsv board_moesm4.tsv nmse.tsv covariates.tsv; do
  [ -f "$f" ] || rsync -a -e 'ssh -o BatchMode=yes' "nibi:$ENTRY/$f" "$f"
done
mkdir -p spread && rsync -a -e 'ssh -o BatchMode=yes' "nibi:$O/spread/" spread/
awk -F'\t' '$1=="moesm2"&&$2=="all_published"{n=$7} END{if (n!=51) {print "n_scored " n " of 51" > "/dev/stderr"; exit 1}}' board_stats.tsv
[ -f compare_board.tsv ] || (cd "$REPO" && PYTHONPATH="$REPO" "$PY" -m tools.t406.final_report tables \
  --current cruxvault/results/t406/truthmatched --final cruxvault/results/t406/final \
  --spread cruxvault/results/t406/final/spread --out cruxvault/results/t406/final)
if ! grep -q '^cost_cpu_h_nibi' JOBS.txt; then
  IDS=$(awk -F'\t' '$1 ~ /^(rolecheck_nibi|bavgcheck|rundir_s|predict_s|avg|spread|render|collect)/{print $2}' JOBS.txt | paste -sd, -)
  record cost_cpu_h_nibi "$(remote nibi "sacct -S 2026-12-11 -j $IDS -X -n -P -o ElapsedRaw,AllocCPUS" | awk -F'|' '{s+=$1*$2} END{printf "%.1f", s/3600}')"
  FIDS=$(awk -F'\t' '$1 ~ /^(rolecheck_fir|avgbuild|blindavg|smoke|train_s|r1_smoke)/{print $2}' JOBS.txt | paste -sd, -)
  record cost_cpu_h_fir "$(remote fir "sacct -S 2026-12-11 -j $FIDS -X -n -P -o ElapsedRaw,AllocCPUS" | awk -F'|' '{s+=$1*$2} END{printf "%.1f", s/3600}')"
fi
find . -type f ! -name MANIFEST.tsv ! -name BLIND.md ! -name runall.sh ! -name JOBS.txt | sort | \
  while read -r f; do printf '%s\t%s\n' "$f" "$(shasum -a 256 "$f" | cut -d' ' -f1)"; done > MANIFEST.tsv
echo "PULLED; write BLIND.md from compare_board.tsv, compare_measures.tsv, spread_summary.tsv"
