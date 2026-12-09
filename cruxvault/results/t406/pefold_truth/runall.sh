#!/bin/bash
# t406 PF1b: truths of the PE fold and of the 236 out-of-fold fit targets, the normalized-truth
# analog and the p-value Average pool (tools/t406/pe_truth.py; TRUTH.md). Rebuilds this folder:
#
#   bash runall.sh
#
# No arguments, no environment variables. Fir only. Every step skips when its output exists;
# jobs are never resubmitted (each id is in JOBS.txt). Steps:
#   0. code     $C/code absent: the frozen per-chunk code copy (tools/t406, the job body,
#               HOLDOUT_EXPERIMENTS.txt, sparse/assignment.tsv). Never deploy.sh, never refreshed.
#   1. smoke    no `smoke` line: one job = the format check (C25M21 chr21 by this chunk's
#               3-chromosome route vs /scratch/mforooz/eicx/val/score_cache, byte for byte) and the
#               genome-wide pavg of H4K20me1 (2 members) and the norm of its fold track C25M32,
#               timed; it measures the per-track cost of both
#   2. submit   no `pavg` line, the smoke COMPLETED and check/format.tsv OK: pefold truth (1 job,
#               4 workers), oof truth array (24 tasks), pavg array (34 assays), norm array (14
#               tracks, afterok on pavg), then a final job (afterany on all) that runs the floor
#               and pavg checks and writes $R/truth_index.tsv
#   3. pending  $R/truth_index.tsv missing -> `PENDING <live ids>`, exit 0
#   4. pull     truth_index.tsv and the three check tables (printed). Last line `PULLED <n> files`.
# Outputs: /scratch/mforooz/t406/pefold/{truth,pavg,check}. ssh exit 69 or 255: run `hpc up fir`.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
REPO=$(cd ../../../.. && pwd)
H=fir
R=/scratch/mforooz/t406/pefold
C=$R/PF1b
CODE=$C/code
JOB=$CODE/slurm/t406/submit_pefold_truth.sh
LOGS=$C/logs
BASE=(--account=def-maxwl --gres=none --exclude=fc10713,fc10715,fc30238 --output=$LOGS/%x_%A_%a.out)

remote() {  # remote <command>
  local rc=0
  ssh -o BatchMode=yes "$H" "$1" 2>/dev/null || rc=$?
  if [ "$rc" = 69 ] || [ "$rc" = 255 ]; then
    echo "ssh $H exited $rc: the tunnel is down. Run 'hpc up $H', then rerun." >&2
    exit "$rc"
  fi
  return "$rc"
}
jobline() { [ -f JOBS.txt ] && awk -F'\t' -v k="$1" '$1==k{print $2}' JOBS.txt | tail -1 || true; }
states() { remote "sacct -j $1 -X -n -o State" </dev/null | tr -s ' \n' ' '; }
sub() {  # sub <name> <sbatch args...> -- <job args...>
  local j
  j=$(remote "sbatch --parsable ${BASE[*]} --job-name=$*")
  echo "${j%%;*}"
}

# 0. code
if ! remote "test -f $CODE/tools/t406/pe_truth.py"; then
  remote "mkdir -p $CODE/tools/t406 $CODE/slurm/t406 $LOGS"
  rsync -a --exclude __pycache__ -e 'ssh -o BatchMode=yes' "$REPO/tools/t406/" "$H:$CODE/tools/t406/"
  rsync -a -e 'ssh -o BatchMode=yes' "$REPO/slurm/t406/submit_pefold_truth.sh" "$H:$JOB"
  rsync -a -e 'ssh -o BatchMode=yes' ../pefold/HOLDOUT_EXPERIMENTS.txt ../sparse/assignment.tsv "$H:$CODE/"
  echo "0 code: frozen copy at $CODE" >&2
fi

# 1. smoke
if [ -z "$(jobline smoke)" ]; then
  J=$(sub "t406_pf1b_smoke --time=3:00:00 --cpus-per-task=6 --mem=24000M $JOB smoke $CODE H4K20me1 C25M32")
  printf 'smoke\t%s\n' "$J" >> JOBS.txt
  echo "1 smoke: job $J (format check, pavg H4K20me1 genome-wide, norm C25M32)" >&2
fi
SM=$(jobline smoke)

# 2. submit
if [ -z "$(jobline pavg)" ]; then
  st=$(states "$SM")
  case "$st" in
    *COMPLETED*) ;;
    *PENDING*|*RUNNING*|*REQUEUED*|*CONFIGURING*|*COMPLETING*) echo "PENDING $SM"; exit 0 ;;
    *) echo "smoke $SM finished ($st); see $LOGS" >&2; exit 1 ;;
  esac
  remote "grep -q 'OK' $R/check/format.tsv" || { echo "format check failed: $R/check/format.tsv" >&2; exit 1; }
  T=$(sub "t406_pf1b_pefold --time=6:00:00 --cpus-per-task=4 --mem=32000M $JOB truth $CODE --set pefold --workers 4")
  printf 'pefold\t%s\n' "$T" >> JOBS.txt
  O=$(sub "t406_pf1b_oof --time=3:00:00 --cpus-per-task=2 --mem=8000M --array=0-23%12 $JOB truth $CODE --set oof --ntasks 24")
  printf 'oof\t%s\n' "$O" >> JOBS.txt
  P=$(sub "t406_pf1b_pavg --time=24:00:00 --cpus-per-task=4 --mem=16000M --array=0-33%12 $JOB pavg $CODE")
  printf 'pavg\t%s\n' "$P" >> JOBS.txt
  N=$(sub "t406_pf1b_norm --time=3:00:00 --cpus-per-task=6 --mem=24000M --array=0-13%12 --dependency=afterok:$P $JOB norm $CODE")
  printf 'norm\t%s\n' "$N" >> JOBS.txt
  F=$(remote "sbatch --parsable ${BASE[*]} --job-name=t406_pf1b_final --time=1:00:00 --cpus-per-task=2 \
    --mem=8000M --dependency=afterany:$T:$O:$P:$N --wrap='bash $JOB check $CODE --what floor; \
    bash $JOB check $CODE --what pavg; bash $JOB index $CODE --out $R/truth_index.tsv'")
  F=${F%%;*}
  printf 'final\t%s\n' "$F" >> JOBS.txt
  echo "2 submit: pefold $T, oof $O, pavg $P, norm $N (afterok pavg), final $F (afterany)" >&2
fi

# 3. pending
if ! remote "test -s $R/truth_index.tsv"; then
  live=""
  for k in pefold oof pavg norm final; do
    j=$(jobline "$k")
    case "$(states "$j")" in
      *PENDING*|*RUNNING*|*REQUEUED*|*CONFIGURING*|*COMPLETING*) live+="${live:+ }$j" ;;
    esac
  done
  if [ -n "$live" ]; then echo "PENDING $live"; exit 0; fi
  echo "no job live and $R/truth_index.tsv missing; see $LOGS" >&2
  exit 1
fi

# 4. pull
rsync -a -e 'ssh -o BatchMode=yes' "$H:$R/truth_index.tsv" truth_index.tsv
for w in format floor pavg; do
  remote "cat $R/check/$w.tsv" | tail -1 >&2 || echo "check $w: no table" >&2
done
awk -F'\t' 'NR>1 && $7==""{m++} END{if(m) print m " index rows have no cache" > "/dev/stderr"}' truth_index.tsv
echo "PULLED 1 files"
