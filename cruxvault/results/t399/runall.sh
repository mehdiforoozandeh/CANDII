#!/bin/bash
# Task t399: the Average-anchored miniCANDI on extension counts -- blind boards (Nibi),
# validation boards and the floor-scale probe (Fir), and the tables derived from them.
# Rebuilds this folder:
#
#   bash runall.sh
#
# No arguments, no environment variables. Every step skips when its output exists, so a rerun of
# the finished folder only checks MANIFEST.tsv. Frozen: f422, f423 and f466 cite it. A redo is a
# new task folder.
#
# Steps (this script writes only in this folder and in a temporary directory it removes):
#   1. blind     the 4 blind entry folders -> rsync from Nibi /scratch/mforooz/t399/entry/<name>/.
#                The frozen runs and the blind Average behind them are named in blind/FREEZE.md.
#   2. val       the 4 validation entry folders -> rsync from Fir /scratch/mforooz/t399/entry/<name>/
#   3. floor     floor_scale/ -> rsync from Fir /scratch/mforooz/t399/entry/probe/, and the probe
#                script from /scratch/mforooz/t399/entry/floor_scale_probe.py
#   4. h99       the 3 blind_vs_avg tables -> rsync from Nibi (tools/t399/blind_vs_avg.py);
#                the t390_overlap one is t390's, read and never rebuilt here
#   5. tables    blind_summary.tsv, val_summary.tsv, h99/h99_summary.tsv and
#                blind_t401_seed0_cap50M/compare.tsv missing -> rerun tools/t399/summarize_boards.py
#                and tools/t399/h99_summary.py in the entry order the tracked tables were written
#                in. compare.tsv needs the t404 capped floor entry, which is
#                ../t404/blind_cap/ here and was labelled t404_floor_cap50M when the table was
#                written, so the step stages that name in a temporary directory.
#   6. manifest  MANIFEST.tsv missing -> hash every output
#   7. check     always: re-hash every MANIFEST.tsv row, print MISMATCH, exit 1 on any
# Hand-written prose (REPORT.md, blind/FREEZE.md, floor_scale/README.md) is not an output, and
# p256_anchor_vs_3seed.txt is the held-out-region read that f422 cites, written by the t399
# session on 2026-12-04 and kept as a record.
# ssh exit 69 or 255 means the tunnel is down: run `hpc up nibi` or `hpc up fir`, then rerun.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
ROOT=$(cd ../../.. && pwd)

PY=/Users/mforooz/miniforge3/envs/candii/bin/python
NIBI_ENTRY=/scratch/mforooz/t399/entry
FIR_ENTRY=/scratch/mforooz/t399/entry
NIBI_H99=/scratch/mforooz/t399/blind/h99
T390_VS_AVG=/scratch/mforooz/eicx_blind/cause/sparse_inputs/blind_vs_avg.tsv

BLIND=(blind_floor blind_t401_seed0 blind_anchor_seed0)        # the order blind_summary.tsv holds
BLIND_ALL=(blind_anchor_seed0 blind_floor blind_t401_seed0 blind_t401_seed0_cap50M)
BLIND_FILES=(JOBS.txt SUMMARY.md board_moesm2.tsv board_moesm4.tsv board_stats.tsv nmse.tsv)
VAL=(val_anchor_seed0 val_t401_seed0 val_floor)                # the order val_summary.tsv holds
VAL_ALL=(val_anchor_seed0 val_floor val_floor_overlap val_t401_seed0)
VAL_FILES=(JOBS.txt SUMMARY.md board_validation.tsv)
CHROMS=(chr1 chr10 chr11 chr12 chr13 chr14 chr15 chr16 chr17 chr18 chr19 chr2 chr20 chr22
        chr3 chr4 chr5 chr6 chr7 chr8 chr9 chrX)

sha() {  # sha <file> -> hex digest (macOS shasum or GNU sha256sum)
  if command -v sha256sum >/dev/null; then sha256sum "$1" | cut -d' ' -f1
  else shasum -a 256 "$1" | cut -d' ' -f1; fi
}

pull() {  # pull <host> <remote abs path> <local path>
  [ -s "$3" ] && return 0
  mkdir -p "$(dirname "$3")"
  local rc=0
  rsync -a -e 'ssh -o BatchMode=yes' "$1:$2" "$3" || rc=$?
  if [ "$rc" = 69 ] || [ "$rc" = 255 ]; then
    echo "ssh $1 exited $rc: the tunnel is down. Run 'hpc up $1', then rerun." >&2; exit "$rc"
  fi
  [ "$rc" = 0 ] || { echo "rsync $1:$2 failed" >&2; exit 1; }
  echo "pulled $3"
}

# 1. blind
for d in "${BLIND_ALL[@]}"; do
  for f in "${BLIND_FILES[@]}"; do pull nibi "$NIBI_ENTRY/$d/$f" "$d/$f"; done
done
pull nibi "$NIBI_ENTRY/blind_t401_seed0_cap50M/covariates.tsv" blind_t401_seed0_cap50M/covariates.tsv
echo "1 blind: ${#BLIND_ALL[@]} entry folders present"

# 2. val
for d in "${VAL_ALL[@]}"; do
  for f in "${VAL_FILES[@]}"; do pull fir "$FIR_ENTRY/$d/$f" "$d/$f"; done
done
echo "2 val: ${#VAL_ALL[@]} entry folders present"

# 3. floor
for c in "${CHROMS[@]}"; do pull fir "$FIR_ENTRY/probe/c25_$c.tsv" "floor_scale/c25_$c.tsv"; done
pull fir "$FIR_ENTRY/probe/probe_chr21.tsv" floor_scale/probe_chr21.tsv
pull fir "$FIR_ENTRY/floor_scale_probe.py" floor_scale/floor_scale_probe.py
echo "3 floor: ${#CHROMS[@]} chromosome tables and the probe script present"

# 4. h99
pull nibi "$NIBI_H99/blind_vs_avg_anchor_seed0.tsv" h99/blind_vs_avg_anchor_seed0.tsv
pull nibi "$NIBI_H99/blind_vs_avg_t401_seed0.tsv" h99/blind_vs_avg_t401_seed0.tsv
pull nibi "$T390_VS_AVG" h99/blind_vs_avg_t390_overlap.tsv
echo "4 h99: 3 blind_vs_avg tables present"

# 5. tables
[ -s blind_summary.tsv ] || {
  "$PY" "$ROOT/tools/t399/summarize_boards.py" . "${BLIND[@]}" > blind_summary.tsv
  echo "5 tables: wrote blind_summary.tsv"; }
[ -s val_summary.tsv ] || {
  "$PY" "$ROOT/tools/t399/summarize_boards.py" . "${VAL[@]}" > val_summary.tsv
  echo "5 tables: wrote val_summary.tsv"; }
[ -s h99/h99_summary.tsv ] || {
  (cd h99 && "$PY" "$ROOT/tools/t399/h99_summary.py" \
      t390_overlap=blind_vs_avg_t390_overlap.tsv \
      t401_seed0=blind_vs_avg_t401_seed0.tsv \
      anchor_seed0=blind_vs_avg_anchor_seed0.tsv > h99_summary.tsv)
  echo "5 tables: wrote h99/h99_summary.tsv"; }
if [ ! -s blind_t401_seed0_cap50M/compare.tsv ]; then
  [ -d ../t404/blind_cap ] || { echo "../t404/blind_cap is missing; rerun the t404 folder's runall.sh" >&2; exit 1; }
  stage=$(mktemp -d)
  trap 'rm -rf "$stage"' EXIT
  ln -s "$PWD/blind_t401_seed0_cap50M" "$stage/blind_t401_seed0_cap50M"
  ln -s "$PWD/blind_t401_seed0" "$stage/blind_t401_seed0"
  ln -s "$PWD/../t404/blind_cap" "$stage/t404_floor_cap50M"
  "$PY" "$ROOT/tools/t399/summarize_boards.py" "$stage" \
    blind_t401_seed0_cap50M blind_t401_seed0 t404_floor_cap50M \
    > blind_t401_seed0_cap50M/compare.tsv
  rm -rf "$stage"; trap - EXIT
  echo "5 tables: wrote blind_t401_seed0_cap50M/compare.tsv"
fi
echo "5 tables: 4 derived tables present"

# 6. manifest
OUTS=()
for d in "${BLIND_ALL[@]}"; do for f in "${BLIND_FILES[@]}"; do OUTS+=("$d/$f"); done; done
OUTS+=(blind_t401_seed0_cap50M/covariates.tsv blind_t401_seed0_cap50M/compare.tsv)
for d in "${VAL_ALL[@]}"; do for f in "${VAL_FILES[@]}"; do OUTS+=("$d/$f"); done; done
for c in "${CHROMS[@]}"; do OUTS+=("floor_scale/c25_$c.tsv"); done
OUTS+=(floor_scale/probe_chr21.tsv floor_scale/floor_scale_probe.py)
OUTS+=(h99/blind_vs_avg_anchor_seed0.tsv h99/blind_vs_avg_t401_seed0.tsv
       h99/blind_vs_avg_t390_overlap.tsv h99/h99_summary.tsv)
OUTS+=(blind_summary.tsv val_summary.tsv)
if [ ! -s MANIFEST.tsv ]; then
  {
    printf 'path\tbytes\tsha256\twhere\n'
    for f in "${OUTS[@]}"; do
      printf '%s\t%s\t%s\tgit\n' "$f" "$(wc -c < "$f" | tr -d ' ')" "$(sha "$f")"
    done
  } > MANIFEST.tsv.tmp
  mv MANIFEST.tsv.tmp MANIFEST.tsv
  echo "6 manifest: wrote MANIFEST.tsv"
fi

# 7. check
bad=0; n=0
while IFS=$'\t' read -r path bytes want where; do
  [ "$path" = path ] && continue
  n=$((n + 1))
  if [ "$(sha "$path")" != "$want" ]; then echo "MISMATCH $path ($where)"; bad=$((bad + 1)); fi
done < MANIFEST.tsv
echo "7 check: $((n - bad)) of $n outputs match MANIFEST.tsv"
[ "$bad" = 0 ]
