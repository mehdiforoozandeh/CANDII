#!/bin/bash
# t434: build NEW blind tables and a NEW blind eval set whose input side is the complete dataset
# (tables eic_v1_7_acc34of34). Why: cruxvault/results/t434/final/BLIND_TABLES_CHECK.md. Runs on
# the laptop. The PI decides whether this runs; no agent runs `run` without that decision.
#
#   bash slurm/t434/build_blind_tables_v17.sh          plan (default): a dry run. Copies only the
#                                                      metadata files to a temporary folder here,
#                                                      builds there, runs the row-by-row check,
#                                                      and prints what `run` would do. No cluster
#                                                      file is written.
#   PI_APPROVED=1 bash slurm/t434/build_blind_tables_v17.sh run
#                                                      repeat until it prints `done` (PENDING =
#                                                      the Globus transfer is running)
#
# `run` writes only NEW paths on Nibi and refuses when the new tables folder exists before step 3:
#   tables   /scratch/mforooz/t399/blind/tables/eic_v1_7_acc34of34_blind_t434_cap50M
#   eval set /scratch/mforooz/t399/blind/eval_tv_cap50M_v17/evalset_blind.json
#   counts   /scratch/mforooz/onion/measurements_ext_v2/<id>/counts.h5 (91 files, 3.5 GB, from
#            the same path on Fir)
# It never writes the old tables (eic_v1_3_blind_t399_cap50M), the old eval set folder
# (eval_tv_cap50M) or any FREEZE.md. The freeze file of the new eval set is the PI's.
# Steps of `run`: 1 metadata of the training tables and the tool -> Nibi staging; 2 build;
# 3 check (367 input rows, 91 with other counts, blind rows byte-equal, vocabulary = training);
# 4 Globus CLI on Fir moves the 91 counts files; 5 files check; 6 eval set.
# Cost: no SLURM job and no CPU-h; login-node python for seconds; one 3.5 GB Globus transfer.
# ssh exit 69 or 255: run `hpc up <cluster>`.
set -euo pipefail
REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
MODE=${1:-plan}
TRAIN=/scratch/mforooz/t434_rebuild_v2/tables/eic_v1_7_acc34of34            # Fir
B=/scratch/mforooz/t399/blind                                                # Nibi
OLD=$B/tables/eic_v1_3_blind_t399_cap50M
NEW=$B/tables/eic_v1_7_acc34of34_blind_t434_cap50M
OLDEV=$B/eval_tv_cap50M/evalset_blind.json
NEWEV=$B/eval_tv_cap50M_v17/evalset_blind.json
STAGE=/scratch/mforooz/t434/final_blind                                      # Nibi staging
TOOL=tools/t434/blind_tables_v17.py
D=$REPO/cruxvault/results/t434/final/blind_tables
GLOBUS_FIR=8dec4129-9ab4-451d-a45f-5b4b8471f7a3
GLOBUS_NIBI=07baf15f-d7fd-4b6a-bf8a-5b5ef2e229d3
GCLI="source ~/globus_cli_env/bin/activate &&"
EXPECT="--expect-inputs 367 --expect-changed 91"
remote() {  # cluster command
  local rc=0
  ssh -o BatchMode=yes "$1" "$2" </dev/null 2>/dev/null || rc=$?
  if [ "$rc" = 69 ] || [ "$rc" = 255 ]; then
    echo "ssh $1 exited $rc: the tunnel is down. Run 'hpc up $1', then rerun." >&2; exit 69
  fi
  return "$rc"
}
META=(measurements.tsv covariates.json ext.tsv)

case "$MODE" in
  plan)
    T=$(mktemp -d); trap 'rm -rf "$T"' EXIT
    mkdir -p "$T/train" "$T/old"
    for f in "${META[@]}"; do rsync -a -e 'ssh -o BatchMode=yes' "fir:$TRAIN/$f" "$T/train/"; done
    rsync -a -e 'ssh -o BatchMode=yes' --include='*.tsv' --include='*.json' --exclude='*' "nibi:$OLD/" "$T/old/"
    python3 "$REPO/$TOOL" build --old "$T/old" --train "$T/train" --out "$T/new" --dry-run
    python3 "$REPO/$TOOL" build --old "$T/old" --train "$T/train" --out "$T/new" >/dev/null
    python3 "$REPO/$TOOL" check --old "$T/old" --new "$T/new" --train "$T/train" $EXPECT
    echo "plan: the check passed on a temporary copy; nothing was written on a cluster."
    echo "run would write: nibi:$NEW, nibi:$NEWEV, and $(awk -F'\t' '$5=="1"' "$T/new/needed_counts.tsv" | wc -l | tr -d ' ') counts files under nibi:/scratch/mforooz/onion/measurements_ext_v2"
    exit 0 ;;
  run) ;;
  *) echo "usage: build_blind_tables_v17.sh [plan|run]" >&2; exit 2 ;;
esac
[ "${PI_APPROVED:-}" = 1 ] || { echo "refused: building new blind tables is the PI's decision; run with PI_APPROVED=1 after it" >&2; exit 2; }
mkdir -p "$D"
# 1-3 tables
if ! remote nibi "test -s $NEW/build_info.json"; then
  remote nibi "test ! -e $NEW" || { echo "STOP: nibi:$NEW exists without build_info.json" >&2; exit 1; }
  T=$(mktemp -d); mkdir -p "$T/train"
  for f in "${META[@]}"; do rsync -a -e 'ssh -o BatchMode=yes' "fir:$TRAIN/$f" "$T/train/"; done
  remote nibi "mkdir -p $STAGE/train/$(basename $TRAIN) $STAGE/tools" >/dev/null
  rsync -a -e 'ssh -o BatchMode=yes' "$T/train/" "nibi:$STAGE/train/$(basename $TRAIN)/"
  rsync -a -e 'ssh -o BatchMode=yes' "$REPO/$TOOL" "nibi:$STAGE/tools/"
  rm -rf "$T"
  remote nibi "python3 $STAGE/tools/blind_tables_v17.py build --old $OLD --train $STAGE/train/$(basename $TRAIN) --out $NEW" | tail -3
fi
remote nibi "python3 $STAGE/tools/blind_tables_v17.py check --old $OLD --new $NEW --train $STAGE/train/$(basename $TRAIN) $EXPECT" > "$D/check.json" \
  || { cat "$D/check.json"; echo "STOP: the row-by-row check failed (nibi:$NEW is kept for inspection; it is not used)" >&2; exit 1; }
rsync -a -e 'ssh -o BatchMode=yes' "nibi:$NEW/build_info.json" "nibi:$NEW/needed_counts.tsv" "$D/"
# 4 counts files that differ: Fir -> Nibi, the same path, one Globus batch
if [ ! -s "$D/GLOBUS.tsv" ]; then
  awk -F'\t' 'NR>1 && $5=="1"{p=$3; sub(/^h5:/, "", p); print p " " p}' "$D/needed_counts.tsv" > "$D/globus_batch.txt"
  rsync -a -e 'ssh -o BatchMode=yes' "$D/globus_batch.txt" "fir:/scratch/mforooz/t434/final/blind_tables_globus_batch.txt"
  t=$(remote fir "$GCLI globus transfer $GLOBUS_FIR $GLOBUS_NIBI --batch /scratch/mforooz/t434/final/blind_tables_globus_batch.txt --sync-level checksum --verify-checksum --label 't434 blind tables v17 counts' --jq task_id --format unix" || true)
  [[ "$t" =~ ^[0-9a-f-]{36}$ ]] || { echo "WAITING: the Globus CLI on Fir gave no task ('$t'); the PI runs 'globus login' on Fir, then rerun" >&2; exit 0; }
  printf 'counts\t%s\t%s\n' "$t" "$(date -u +%Y-%m-%dT%H:%M:%SZ)" > "$D/GLOBUS.tsv"
fi
t=$(grep '^counts[[:space:]]' "$D/GLOBUS.tsv" | cut -f2 | tail -1)
remote fir "$GCLI globus task wait $t --timeout 1500 --polling-interval 60" >/dev/null || true
st=$(remote fir "$GCLI globus task show $t --jq status --format unix" || true)
case "$st" in SUCCEEDED) ;; ACTIVE) echo "PENDING globus task $t"; exit 0 ;; *) echo "STOP: globus task $t is '$st'" >&2; exit 1 ;; esac
# 5 every input file an earlier blind pass read has its new file on Nibi. A row whose counts are
#   byte-equal but whose path changed (found 2026-12-22: three DNase-seq rows built on Nibi in the
#   blind store, named under measurements_ext_v2 by the new tables) is not in the batch of step 4:
#   a second Globus batch moves every path the check reports missing, once.
rsync -a -e 'ssh -o BatchMode=yes' "$REPO/$TOOL" "nibi:$STAGE/tools/"
if ! remote nibi "python3 $STAGE/tools/blind_tables_v17.py files --old $OLD --new $NEW" > "$D/files.json"; then
  if [ "$(grep -c '^counts2' "$D/GLOBUS.tsv")" = 0 ]; then
    python3 -c 'import json,sys; [print(p, p) for p in json.load(open(sys.argv[1]))["missing_paths"]]' "$D/files.json" > "$D/globus_batch2.txt"
    [ -s "$D/globus_batch2.txt" ] || { cat "$D/files.json"; echo "STOP: the files check failed and names no path" >&2; exit 1; }
    rsync -a -e 'ssh -o BatchMode=yes' "$D/globus_batch2.txt" "fir:/scratch/mforooz/t434/final/blind_tables_globus_batch2.txt"
    t=$(remote fir "$GCLI globus transfer $GLOBUS_FIR $GLOBUS_NIBI --batch /scratch/mforooz/t434/final/blind_tables_globus_batch2.txt --sync-level checksum --verify-checksum --label 't434 blind tables v17 counts 2' --jq task_id --format unix" || true)
    [[ "$t" =~ ^[0-9a-f-]{36}$ ]] || { echo "WAITING: the Globus CLI on Fir gave no task ('$t')" >&2; exit 0; }
    printf 'counts2\t%s\t%s\n' "$t" "$(date -u +%Y-%m-%dT%H:%M:%SZ)" >> "$D/GLOBUS.tsv"
  fi
  t=$(grep '^counts2' "$D/GLOBUS.tsv" | cut -f2 | tail -1)
  remote fir "$GCLI globus task wait $t --timeout 1500 --polling-interval 60" >/dev/null || true
  st=$(remote fir "$GCLI globus task show $t --jq status --format unix" || true)
  case "$st" in SUCCEEDED) ;; ACTIVE) echo "PENDING globus task $t"; exit 0 ;; *) echo "STOP: globus task $t is '$st'" >&2; exit 1 ;; esac
  remote nibi "python3 $STAGE/tools/blind_tables_v17.py files --old $OLD --new $NEW" > "$D/files.json" \
    || { cat "$D/files.json"; echo "STOP: a new counts file is still missing on Nibi" >&2; exit 1; }
fi
# 6 eval set, in a new folder
remote nibi "test -s $NEWEV" || remote nibi "python3 $STAGE/tools/blind_tables_v17.py evalset --base $OLDEV --old $OLD --tables $NEW --out $NEWEV" | tail -1
remote nibi "sha256sum $NEWEV" | awk '{print "evalset_sha256\t" $1}' > "$D/evalset.tsv"
cat "$D/check.json" "$D/files.json" "$D/evalset.tsv"
echo "done. Next, the PI's: a FREEZE.md in nibi:$(dirname $NEWEV), and the registration (BLIND_TABLES_CHECK.md section 6). Then set TABLES_BLIND, EVALSET and FREEZE in slurm/t434/submit_blind.sh's environment to the new paths."
