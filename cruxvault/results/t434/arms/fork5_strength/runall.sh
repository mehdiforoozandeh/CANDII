#!/bin/bash
# t434 C19 fork 5 arm: the base trained with the enrichment strength (log nsc) as an output-side
# request input, train-only, 3 seeds (DECISIONS.md). From any directory on the Mac:
#
#   bash runall.sh            push kit T434C19 if Fir lacks it; submit every job name not yet in
#                             JOBS.tsv (slurm/t434/submit_strength.sh: budget gate, never
#                             resubmits); pull the small evidence that exists and is not here
#   bash runall.sh --status   one line per JOBS.tsv row (sacct state, elapsed); exits 0
set -euo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REPO=$(cd "$HERE/../../../../.." && pwd)
JOBS=$HERE/JOBS.tsv
KIT=/project/def-maxwl/mforooz/onion_kit/T434C19
RUNS=/project/def-maxwl/mforooz/ONION/runs_t434
SSH=(ssh -o BatchMode=yes)

case "${1:-}" in
  --status)
    [ -f "$JOBS" ] || { echo "fork5_strength: no JOBS.tsv yet"; exit 0; }
    ids=$(tail -n +2 "$JOBS" | cut -f3 | paste -sd, -)
    acct=$("${SSH[@]}" fir "sacct -j $ids -X -n -P -o JobID,State,Elapsed" 2>/dev/null) || acct=""
    printf '%s\n' "$acct" | awk -F'|' 'NR==FNR{if(NF>=3)s[$1]=$2" "$3; next}
      FNR>1{print $1, $2, $3, ($3 in s ? s[$3] : "UNKNOWN"), "cap=" $7, "submitted=" $8}' - FS='\t' "$JOBS"
    exit 0 ;;
  "") ;;
  *) echo "usage: runall.sh [--status]" >&2; exit 2 ;;
esac

rc=0; "${SSH[@]}" fir "test -e $KIT/tools/minicandi/strength_input.py" 2>/dev/null || rc=$?
if [ "$rc" = 255 ] || [ "$rc" = 69 ]; then echo "tunnel to fir is down: run 'hpc up fir'" >&2; exit 69; fi
if [ "$rc" != 0 ]; then (cd "$REPO" && bash tools/onion_kit/push_kit.sh --cluster fir T434C19); fi
bash "$REPO/slurm/t434/submit_strength.sh"

# small evidence, pulled once each when it exists on Fir
pull() {  # pull <remote path> <local name>
  [ -e "$HERE/$2" ] && return
  if "${SSH[@]}" fir "test -s $1" 2>/dev/null; then
    rsync -q -e 'ssh -o BatchMode=yes' "fir:$1" "$HERE/$2" && echo "pulled $2"
  fi
}
pull "$RUNS/strength_smoke/smoke.json" smoke.json
pull "$RUNS/strength_eic_v1_3.tsv" strength_eic_v1_3.tsv
pull "$RUNS/strength_eic_v1_3.tsv.stats.json" strength_eic_v1_3.stats.json
for s in 0 1 2; do pull "$RUNS/strength_trainonly/seed$s/run.json" "run_strength_trainonly_s$s.json"; done
echo "fork5_strength runall: done"
