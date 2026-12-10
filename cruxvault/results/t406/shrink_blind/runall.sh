#!/bin/bash
# t406 E3: one blind score of "fair protocol + shrink" (re-scoring only; tools/t406/shrink_blind.py).
# Rebuilds this folder:   bash runall.sh     (no arguments; Nibi; skip-if-exists; never resubmits)
#   1. rho_blind.tsv (plan: mark group and fitted rho per blind target, from ../tracks.tsv and
#      ../recipe/fit_rho_fair.tsv) if absent.
#   2. no `shrink_score` line in JOBS.txt: copy tools/t406 to $O/code, then submit the array (shrink the
#      fair raw track into the NEW entry, score MOESM2 and MOESM4 on it, raw, no QN) and the collect job
#      (afterany; the fair entry's own collect: score_ext collect, relabel-moesm4, board_stats.py).
#      Refuses if the new entry already holds raw/. Never writes into the fair entry.
#   3. jobs live: print the progress (scored targets of 51) and stop.
#   4. pull board_stats.tsv, board_moesm2.tsv, board_moesm4.tsv, nmse.tsv and the per-target shrink
#      records (shrink_meta.tsv); `shrink_blind tables` writes compare_measures.tsv, compare_board.tsv.
# ssh exit 69/255: `hpc up nibi`.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
REPO=$(cd ../../../.. && pwd)
PY=${PY:-/Users/mforooz/miniforge3/envs/candii/bin/python}
H=nibi
O=/scratch/mforooz/t406/E3_shrink
FP=/scratch/mforooz/t406/FP_blind
SCORER=/scratch/mforooz/t399/entry/code
SRC=/scratch/mforooz/t406/entry/blind_t401_seed0_cap50M_fair
ENTRY=/scratch/mforooz/t406/entry/blind_t401_seed0_cap50M_fair_shrink
N=51

remote() {
  local rc=0
  ssh -o BatchMode=yes "$H" "$1" 2>/dev/null || rc=$?
  if [ "$rc" = 69 ] || [ "$rc" = 255 ]; then
    echo "ssh $H exited $rc: the tunnel is down. Run 'hpc up $H', then rerun." >&2; exit "$rc"
  fi
  return "$rc"
}
jobline() { [ -f JOBS.txt ] && awk -F'\t' -v k="$1" '$1==k{print $2}' JOBS.txt | tail -1 || true; }
live() { case "$1" in *PENDING*|*RUNNING*|*REQUEUED*|*CONFIGURING*|*COMPLETING*) return 0 ;; esac; return 1; }

# 1. plan
[ -f rho_blind.tsv ] || (cd "$REPO" && PYTHONPATH="$REPO" "$PY" -m tools.t406.shrink_blind plan \
  --tracks cruxvault/results/t406/tracks.tsv --rho cruxvault/results/t406/recipe/fit_rho_fair.tsv \
  --out cruxvault/results/t406/shrink_blind/rho_blind.tsv)

# 2. submit once
if [ -z "$(jobline shrink_score)" ]; then
  if remote "test -e $ENTRY/raw"; then echo "$ENTRY/raw exists: already built; never resubmit" >&2; exit 1; fi
  remote "mkdir -p $O/code/tools/t406 $O/logs $ENTRY/logs"
  rsync -a --delete --exclude __pycache__ -e 'ssh -o BatchMode=yes' "$REPO/tools/t406/" "$H:$O/code/tools/t406/"
  rsync -a -e 'ssh -o BatchMode=yes' job.sh rho_blind.tsv "$H:$O/"
  remote "cp $SRC/covariates.tsv $ENTRY/covariates.tsv"
  A=$(remote "cd $O && sbatch --parsable --job-name=t406_e3_shrink --time=2:00:00 --cpus-per-task=2 \
    --mem=48G --gres=none --array=0-$((N - 1))%12 --output=$O/logs/%x_%A_%a.out \
    $O/job.sh $O/code $O/rho_blind.tsv $SRC $ENTRY $SCORER" | cut -d';' -f1)
  C=$(remote "cd $O && sbatch --parsable --job-name=t406_e3_collect --time=0:30:00 --cpus-per-task=2 \
    --mem=8G --gres=none --dependency=afterany:$A --output=$O/logs/%x_%j.out \
    $FP/submit_fair_val.sh collect $FP/code $SCORER blind $ENTRY" | cut -d';' -f1)
  printf 'shrink_score\t%s\ncollect\t%s\n' "$A" "$C" >> JOBS.txt
  echo "SUBMITTED shrink_score $A collect $C (Nibi)"; exit 0
fi

# 3. progress
C=$(jobline collect)
s=$(remote "squeue -h -j $C -o %T; sacct -j $C -X -n -o State%20" </dev/null | tr -s ' \n' ' ' || true)
if live "$s"; then
  echo "PENDING collect $C; scored $(remote "ls $ENTRY/scores 2>/dev/null | grep -c moesm4_" || echo 0) of $N"; exit 0
fi
case "$s" in *COMPLETED*) ;; *) echo "collect $C: $s" >&2; exit 1 ;; esac

# 4. pull and tables
for f in board_stats.tsv board_moesm2.tsv board_moesm4.tsv nmse.tsv; do
  [ -f "$f" ] || rsync -a -e 'ssh -o BatchMode=yes' "$H:$ENTRY/$f" "$f"
done
[ -f shrink_meta.tsv ] || remote "cd $ENTRY/raw && python3 -c \"
import glob, json
k = ('group', 'rho', 'm', 'n_bins_moesm2', 'mean_after_moesm2', 'n_bins_moesm4', 'mean_fair_moesm4', 'mean_after_moesm4')
print('track\t' + '\t'.join(k))
for p in sorted(glob.glob('*/*.npy.json')):
    s = json.load(open(p))['shrink']
    print(p.split('/')[0] + '\t' + '\t'.join(str(s[x]) for x in k))
\"" > shrink_meta.tsv
awk -F'\t' '$1=="moesm2"&&$2=="all_published"{n=$7} END{if (n!=51) {print "n_scored " n " of 51" > "/dev/stderr"; exit 1}}' board_stats.tsv
[ -f compare_board.tsv ] || (cd "$REPO" && PYTHONPATH="$REPO" "$PY" -m tools.t406.shrink_blind tables \
  --fair cruxvault/results/t406/fair/blind --shrink cruxvault/results/t406/shrink_blind \
  --out cruxvault/results/t406/shrink_blind)
echo "PULLED $(ls *.tsv | wc -l | tr -d ' ') tables"
