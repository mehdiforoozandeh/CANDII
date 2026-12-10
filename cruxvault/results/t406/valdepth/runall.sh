#!/bin/bash
# t406 F2: does validation have the blind set's unknown-target-depth problem, and why does miniCANDI
# rank high on validation but not on blind? Read-only re-analysis of existing score files; no job.
# Rebuild:   bash runall.sh      (no arguments; skip-if-exists per input file)
#   1. pull small inputs (bootstrap score rows, boards, covariates, the published MOESM2/4/6 csvs)
#      into $CACHE (outside the vault: the MOESM csvs are over 1 MB);
#   2. python tools/t406/valdepth.py writes the tables here.
# ssh exit 69/255: the tunnel is down; run `hpc up fir` / `hpc up nibi`, then rerun.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
REPO=$(cd ../../../.. && pwd)
PY=${PY:-/Users/mforooz/miniforge3/envs/candii/bin/python}
CACHE=${CACHE:-$HOME/.cache/candii/t406_valdepth}
mkdir -p "$CACHE"

pull() {  # pull <host> <remote dir> <local name> <files...>: rsync each file once
  local h=$1 r=$2 n=$3; shift 3
  mkdir -p "$CACHE/$n"
  for f in "$@"; do
    [ -e "$CACHE/$n/$(basename "$f")" ] && continue
    local rc=0
    rsync -a -e 'ssh -o BatchMode=yes' "$h:$r/$f" "$CACHE/$n/" 2>/dev/null || rc=$?
    if [ "$rc" = 255 ] || [ "$rc" = 69 ]; then echo "ssh $h exited $rc: tunnel down; run 'hpc up $h'" >&2; exit "$rc"; fi
    [ "$rc" = 0 ] || { echo "pull failed: $h:$r/$f (rsync $rc)" >&2; exit 1; }
  done
}

pull nibi /project/def-maxwl/mforooz/ONION/eic/published pub \
  13059_2023_2915_MOESM2_ESM.csv 13059_2023_2915_MOESM4_ESM.csv 13059_2023_2915_MOESM6_ESM.csv
# validation entries (Fir)
pull fir /scratch/mforooz/t406/entry/val_t401_seed0_sparse_fair val_fair board_validation.tsv covariates.tsv SUMMARY.md scores
pull fir /scratch/mforooz/t406/entry/val_t401_seed0_sparse      val_s1   board_validation.tsv covariates.tsv SUMMARY.md scores
pull fir /scratch/mforooz/t399/entry/val_t401_seed0              val_dense board_validation.tsv covariates.tsv SUMMARY.md scores
pull fir /scratch/mforooz/eicx/val/rcp_s0_depthcap               val_t390cap board_validation.tsv SUMMARY.md scores
pull fir /scratch/mforooz/eicx/val                               val_t390cap cov.tsv
pull fir /scratch/mforooz/eicx/val/depth_cap2 val_t390cap cap.tsv
pull fir /scratch/mforooz/t399/entry/val_floor                   val_floor board_validation.tsv SUMMARY.md scores cov
# blind entries (Nibi)
pull nibi /scratch/mforooz/t406/entry/blind_t401_seed0_cap50M_fair blind_fair board_moesm2.tsv board_moesm4.tsv board_stats.tsv covariates.tsv nmse.tsv scores
pull nibi /scratch/mforooz/t399/entry/blind_t401_seed0_cap50M      blind_own  board_moesm2.tsv board_moesm4.tsv board_stats.tsv covariates.tsv nmse.tsv scores

if [ -f positions.tsv ]; then
  echo "positions.tsv exists; delete it to rebuild"; exit 0
fi
PYTHONPATH="$REPO/src:$REPO" "$PY" "$REPO/tools/t406/valdepth.py" --cache "$CACHE" \
  --blindset ../blindset --tracks ../tracks.tsv --out .
