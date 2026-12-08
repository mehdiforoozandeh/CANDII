#!/bin/bash
# t406 FP, step 2: the EIC-fair protocol on the 51 blind targets (Nibi). PREPARED, NOT SUBMITTED.
# The foreman runs it once, from the repo root on the Mac, after the validation gate table
# (cruxvault/results/t406/fair/) is committed and the PI's yes to one blind score stands:
#
#   GO=1 bash slurm/t406/submit_fair_blind.sh
#
# Without GO=1 it prints the plan (paths and the sbatch lines) and submits nothing. It never
# resubmits: an existing $O/JOBS.txt stops it.
# Same run, tables and eval set as Nibi array 29501961 (the 0.357 blind entry); same protocol and
# code as the validation pass (tools/t406/fair_protocol.py, job body slurm/t406/submit_fair_val.sh):
#   C' = the class training-typical setup from the RUN'S training tables (eic_v1_3 on Nibi, sha
#   identical to Fir's; the blind tables add 66 train rows, so they are not used for the setup),
#   depth 50 M; ChIP-seq p-values from the model's predicted control; d = class training median;
#   MOESM2 and MOESM4 both scored on the raw track (no QN); board_stats.py scope all_published is
#   the number to quote.
# Ledger: predict.py's blind ledger (BLIND_PASSES.tsv beside the eval set), key predict:<run>, with
# --repeat-blind-reason (the run already has a pass on this eval set).
set -euo pipefail
REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
H=nibi
O=/scratch/mforooz/t406/FP_blind
KIT=/scratch/mforooz/t399/kit/T399
RUN=/project/def-maxwl/mforooz/ONION/runs_t399_blind/t401_seed0_blindavg
TABLES=/scratch/mforooz/t399/blind/tables/eic_v1_3_blind_t399_cap50M
STATS=/project/def-maxwl/mforooz/ONION/tables/eic_v1_3
EV=/scratch/mforooz/t399/blind/eval_tv_cap50M/evalset_blind.json
FREEZE=/scratch/mforooz/t399/blind/eval_tv_cap50M/FREEZE.md
SCORER=/scratch/mforooz/t399/entry/code
ENTRY=/scratch/mforooz/t406/entry/blind_t401_seed0_cap50M_fair
N=51
REASON="t406 FP: EIC-fair protocol (training-typical C', predicted control, class-median d, raw MOESM4); DECISIONS.md 2026-12-08"
PARGS="--run $RUN --tables $TABLES --stats-tables $STATS --evalset $EV --split blind --allow-blind --freeze $FREEZE"
# time: validation smoke chr21 x 66.1 + setup, x2 margin (see cruxvault/results/t406/fair/JOBS.txt)
PTIME=${PTIME:-8:00:00}

remote() {
  local rc=0
  ssh -o BatchMode=yes "$H" "$1" 2>/dev/null || rc=$?
  if [ "$rc" = 69 ] || [ "$rc" = 255 ]; then
    echo "ssh $H exited $rc: the tunnel is down. Run 'hpc up $H', then rerun." >&2; exit "$rc"
  fi
  return "$rc"
}
if remote "test -e $O/JOBS.txt"; then echo "$O/JOBS.txt exists: already submitted; never resubmit" >&2; exit 1; fi

P1="sbatch --parsable --job-name=t406_fpb_pred --time=$PTIME --cpus-per-task=4 --mem=16000M --gres=none --array=0-$((N - 1))%12 --output=$O/logs/%x_%A_%a.out $O/submit_fair_val.sh predict $O/code $KIT $PARGS --out $O/pred --repeat-blind-reason \"$REASON\""
P2="sbatch --parsable --job-name=t406_fpb_score --time=3:00:00 --cpus-per-task=2 --mem=48G --gres=none --array=0-$((N - 1))%12 --dependency=aftercorr:\$A --output=$O/logs/%x_%A_%a.out $O/submit_fair_val.sh score $O/code $SCORER blind $O/pred $ENTRY/covariates.tsv $ENTRY"
P3="sbatch --parsable --job-name=t406_fpb_collect --time=0:30:00 --cpus-per-task=2 --mem=8G --gres=none --dependency=afterany:\$B --output=$O/logs/%x_%j.out $O/submit_fair_val.sh collect $O/code $SCORER blind $ENTRY"
if [ "${GO:-0}" != 1 ]; then
  printf 'DRY RUN (GO=1 to submit)\n  1. code copy -> %s/code; covariates -> %s/covariates.tsv (fair_protocol cov, %d rows)\n  2. %s\n  3. %s\n  4. %s\n' \
    "$O" "$ENTRY" "$N" "$P1" "$P2" "$P3"
  exit 0
fi

remote "mkdir -p $O/code/tools/t406 $O/logs $ENTRY/logs"
rsync -a --delete --exclude __pycache__ -e 'ssh -o BatchMode=yes' "$REPO/tools/t406/" "$H:$O/code/tools/t406/"
rsync -a -e 'ssh -o BatchMode=yes' "$REPO/slurm/t406/submit_fair_val.sh" "$H:$O/submit_fair_val.sh"
remote "cd $O/code && python3 tools/t406/fair_protocol.py cov --tables $TABLES --stats-tables $STATS \
  --evalset $EV --split blind --pred $O/pred --out $ENTRY/covariates.tsv" >&2
NC=$(remote "awk 'NR>1' $ENTRY/covariates.tsv | wc -l" | tr -d ' ')
[ "$NC" = "$N" ] || { echo "covariates.tsv has $NC rows, want $N" >&2; exit 1; }
A=$(remote "cd $O && $P1" | cut -d';' -f1)
B=$(remote "cd $O && ${P2//\$A/$A}" | cut -d';' -f1)
C=$(remote "cd $O && ${P3//\$B/$B}" | cut -d';' -f1)
remote "printf 'predict\t%s\nscore\t%s\ncollect\t%s\n' $A $B $C > $O/JOBS.txt"
echo "SUBMITTED predict $A score $B collect $C (Nibi); record them in cruxvault/results/t406/fair/JOBS.txt"
echo "headline: $ENTRY/board_stats.tsv rows scope all_published (moesm2, moesm4 raw)"
