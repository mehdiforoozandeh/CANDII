#!/bin/bash
# t406 E5: one blind score of the truth-matched render of the fair blind predictions (re-scoring only;
# tools/t406/truthmatched.py; pre-registration in BLIND.md). Rebuilds this folder:
#   bash runall.sh     (no arguments; skip-if-exists; every job is recorded in JOBS.txt and never resubmitted)
#   0. Fir: no `avgsum` line: copy tools/t406 to $FO/code, submit the avg-sum job (sum-only class-average
#      training control from F3's avg_control.h5, all 54 training controls).
#   1. Nibi: no `check` line: copy tools/t406 to $O/code, submit the 4-task check array (the fair
#      conversion recomputed by this code must equal the stored fair raw track).
#   2. Gate: $O/avg_sum.h5 must exist on Nibi with the md5 of the Fir copy. It moves Fir -> Nibi by
#      Globus (alliancecan#fir-globus -> alliancecan#nibi), done by a person; this script never moves it.
#   3. Nibi: no `render` line: refuse if $ENTRY/raw exists; submit the render array (51, %12) and the
#      collect job (afterany; the fair entry's collect: score_ext collect, relabel-moesm4, board_stats.py).
#   4. pull board_stats.tsv, board_moesm2.tsv, board_moesm4.tsv, nmse.tsv, checks; tables; MANIFEST.tsv.
# ssh exit 69/255: `hpc up fir` / `hpc up nibi`.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
REPO=$(cd ../../../.. && pwd)
PY=${PY:-/Users/mforooz/miniforge3/envs/candii/bin/python}
FO=/scratch/mforooz/t406/E5                    # Fir
O=/scratch/mforooz/t406/E5                     # Nibi
FP=/scratch/mforooz/t406/FP_blind
SCORER=/scratch/mforooz/t399/entry/code
SRC=/scratch/mforooz/t406/entry/blind_t401_seed0_cap50M_fair
ENTRY=/scratch/mforooz/t406/entry/blind_t401_seed0_cap50M_truthmatched
N=51
EXCL=fc10713,fc10715,fc30601,fc30568,fc30605,fc30564,fc30654,fc30435,fc30562,fc30355,fc30570,fc30455,fc30659,fc30565,fc30613,fc30649,fc30238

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
states() { { remote "$1" "squeue -h -j $2 -o %T" || true; remote "$1" "sacct -S 2026-12-10 -j $2 -X -n -o State%20" || true; } </dev/null | tr -s ' \n' ' '; }
push_code() {
  remote "$1" "mkdir -p $2/code/tools/t406 $2/logs"
  rsync -a --delete --exclude __pycache__ -e 'ssh -o BatchMode=yes' "$REPO/tools/t406/" "$1:$2/code/tools/t406/"
  rsync -a -e 'ssh -o BatchMode=yes' job.sh "$1:$2/"
}

# 0. Fir: sum-only class-average control
if [ -z "$(jobline avgsum)" ]; then
  push_code fir "$FO"
  A=$(remote fir "sbatch --parsable --account=def-maxwl --gres=none --exclude=$EXCL --job-name=t406_e5_avg \
    --time=0:30:00 --cpus-per-task=1 --mem=8000M --output=$FO/logs/%x_%j.out $FO/job.sh avgsum $FO/code" | cut -d';' -f1)
  record avgsum "$A"; echo "SUBMITTED avgsum $A (Fir)"
fi

# 1. Nibi: fair re-conversion check on 4 targets
if [ -z "$(jobline check)" ]; then
  push_code nibi "$O"
  K=$(remote nibi "sbatch --parsable --job-name=t406_e5_check --time=1:30:00 --cpus-per-task=2 --mem=32G \
    --gres=none --array=0-3 --output=$O/logs/%x_%A_%a.out \
    $O/job.sh check $O/code $SRC/covariates.tsv $FP/pred $SRC $O/check" | cut -d';' -f1)
  record check "$K"; echo "SUBMITTED check $K (Nibi)"; exit 0
fi

# 2. gate: the avg control on Nibi, the check passed
if [ -z "$(jobline render)" ]; then
  s=$(states nibi "$(jobline check)"); if live "$s"; then echo "PENDING check $(jobline check)"; exit 0; fi
  remote nibi "cat $O/check/checks/*.json" > checks_fair_reconvert.jsonl || true
  [ "$(wc -l < checks_fair_reconvert.jsonl)" -ge 2 ] || { echo "check: fewer than 2 targets done" >&2; exit 1; }
  "$PY" -c "import json,sys; v=[json.loads(l)['fair_reconvert_maxabs'] for l in open('checks_fair_reconvert.jsonl')]; sys.exit(0 if max(v) <= 1e-4 else 1)" \
    || { echo "check failed: fair re-conversion differs from the stored track" >&2; exit 1; }
  FM=$(remote fir "cut -d' ' -f1 $FO/avg_sum.h5.md5" || true)
  NM=$(remote nibi "md5sum $O/avg_sum.h5 2>/dev/null | cut -d' ' -f1" || true)
  if [ -z "$FM" ] || [ "$FM" != "$NM" ]; then
    echo "WAITING: Globus $FO/avg_sum.h5 (Fir) -> $O/avg_sum.h5 (Nibi); md5 Fir '$FM' Nibi '$NM'" >&2; exit 0
  fi
  if remote nibi "test -e $ENTRY/raw"; then echo "$ENTRY/raw exists: already built; never resubmit" >&2; exit 1; fi
  push_code nibi "$O"
  remote nibi "mkdir -p $ENTRY/logs && awk -F'\t' 'BEGIN{OFS=FS} NR==1{print; next} \$2==\"chip\"{\$3=60000000; \$5=(\$11==\"narrow_histone\")?210:180; \$15=\$5; \$7=60000000; \$16=150; \$6=\"mixed: 0.5 predicted + 0.5 class-average training control ($O/avg_sum.h5)\"} \$2!=\"chip\"{\$3=100000000; \$5=73; \$15=73} {\$12=\"truthmatched_class\"; print}' $SRC/covariates.tsv > $ENTRY/covariates.tsv"
  R=$(remote nibi "cd $O && sbatch --parsable --job-name=t406_e5_render --time=3:00:00 --cpus-per-task=2 \
    --mem=48G --gres=none --array=0-$((N - 1))%12 --output=$O/logs/%x_%A_%a.out \
    $O/job.sh render $O/code $SRC/covariates.tsv $FP/pred $SRC $ENTRY $O/avg_sum.h5 $SCORER" | cut -d';' -f1)
  C=$(remote nibi "cd $O && sbatch --parsable --job-name=t406_e5_collect --time=0:30:00 --cpus-per-task=2 \
    --mem=8G --gres=none --dependency=afterany:$R --output=$O/logs/%x_%j.out \
    $FP/submit_fair_val.sh collect $FP/code $SCORER blind $ENTRY" | cut -d';' -f1)
  record render "$R"; record collect "$C"
  echo "SUBMITTED render $R collect $C (Nibi)"; exit 0
fi

# 3. progress. collect 30059311 failed: the rendered .npy.json files lacked `lambda_source`, which
#    score_entry collect reads for SUMMARY.md. Fix (metadata only; tracks untouched): `truthmatched
#    annotate` on the login node, then one new collect job, recorded as collect2.
C=$(jobline collect)
if [ -z "$(jobline collect2)" ]; then
  s=$(states nibi "$C"); if live "$s"; then echo "PENDING collect $C"; exit 0; fi
  case "$s" in *COMPLETED*) ;; *)
    push_code nibi "$O"
    remote nibi "module load StdEnv/2023 python/3.11 scipy-stack >/dev/null 2>&1; cd $O/code && \
      PYTHONPATH=$O/code python -m tools.t406.truthmatched annotate --entry $ENTRY"
    C2=$(remote nibi "cd $O && sbatch --parsable --job-name=t406_e5_collect2 --time=0:30:00 --cpus-per-task=2 \
      --mem=8G --gres=none --output=$O/logs/%x_%j.out \
      $FP/submit_fair_val.sh collect $FP/code $SCORER blind $ENTRY" | cut -d';' -f1)
    record collect2 "$C2"; echo "SUBMITTED collect2 $C2 (Nibi)"; exit 0 ;;
  esac
fi
[ -n "$(jobline collect2)" ] && C=$(jobline collect2)
s=$(states nibi "$C")
if live "$s"; then echo "PENDING collect $C; scored $(remote nibi "ls $ENTRY/scores 2>/dev/null | grep -c moesm4_" || echo 0) of $N"; exit 0; fi
case "$s" in *COMPLETED*) ;; *) echo "collect $C: $s" >&2; exit 1 ;; esac

# 4. pull and tables
for f in board_stats.tsv board_moesm2.tsv board_moesm4.tsv nmse.tsv covariates.tsv; do
  [ -f "$f" ] || rsync -a -e 'ssh -o BatchMode=yes' "nibi:$ENTRY/$f" "$f"
done
awk -F'\t' '$1=="moesm2"&&$2=="all_published"{n=$7} END{if (n!=51) {print "n_scored " n " of 51" > "/dev/stderr"; exit 1}}' board_stats.tsv
[ -f compare_board.tsv ] || (cd "$REPO" && PYTHONPATH="$REPO" "$PY" -m tools.t406.truthmatched tables \
  --fair cruxvault/results/t406/fair/blind --shrink cruxvault/results/t406/shrink_blind \
  --tm cruxvault/results/t406/truthmatched --out cruxvault/results/t406/truthmatched)
if ! grep -q '^cost_cpu_h' JOBS.txt; then
  COST=$(remote nibi "sacct -S 2026-12-10 -j $(jobline check),$(jobline render),$(jobline collect),$C -X -n -P -o ElapsedRaw,AllocCPUS" | awk -F'|' '{s+=$1*$2} END{printf "%.1f", s/3600}')
  record cost_cpu_h_nibi "$COST"
fi
find . -type f ! -name MANIFEST.tsv ! -name BLIND.md ! -name runall.sh ! -name job.sh ! -name JOBS.txt | sort | \
  while read -r f; do printf '%s\t%s\n' "$f" "$(shasum -a 256 "$f" | cut -d' ' -f1)"; done > MANIFEST.tsv
echo "PULLED; verdict $(cat verdict.txt)"
