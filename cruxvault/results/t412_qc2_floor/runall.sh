#!/bin/bash
# QC v2 gate bar D36 (t412, builder C13f): effect floor calibrated on real-vs-real sets only, and
# the rescore of the stored round-4/5/6 synthetic sets and v4_small / v5_small under it.
#
#   bash runall.sh
#
# No arguments. Every step skips when its output exists, so a rerun of the finished folder only
# checks MANIFEST.tsv.
#
# Steps (cluster: Solar; this script writes only in this folder):
#   1. calibration  CALIBRATION.md, qc2_calibration.json   missing -> rsync the Solar copy
#                   (Slurm job 513583: CODE=code_v6_C13f (git 594a7f36) WORK=v6_work/C13f
#                   MODE=calibrate tools/t412/realism2_job.sh; chr21, seed 0). Committed alone,
#                   before step 2 ran: the commit order is the proof the floor was fixed first.
#   2. rescore      rescore.json    missing -> python rescore.py (local, QC only, reads the
#                   committed qc2.json of each set; no generation, no Slurm)
#   FLOOR.md is written by hand from the files above; it is only hashed.
#   3. manifest     MANIFEST.tsv      missing -> hash every output
#   4. check        always: re-hash every MANIFEST.tsv row, print MISMATCH, exit 1 on any
# ssh exit 69 or 255 means the tunnel or the VPN is down: run `hpc up solar`, then rerun.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"

H=solar
SRC=/project/compbio-lab/mfa76/t412/v6_work/C13f/calibration
OUTS=(CALIBRATION.md qc2_calibration.json rescore.json FLOOR.md)

sha() {  # sha <file> -> hex digest (macOS shasum or GNU sha256sum)
  if command -v sha256sum >/dev/null; then sha256sum "$1" | cut -d' ' -f1
  else shasum -a 256 "$1" | cut -d' ' -f1; fi
}

pull() {  # pull <remote path> <local path>
  [ -s "$2" ] && return 0
  local rc=0
  rsync -a -e 'ssh -o BatchMode=yes' "$H:$1" "$2" || rc=$?
  if [ "$rc" = 255 ] || [ "$rc" = 69 ]; then
    echo "ssh $H exited $rc: the tunnel is down. Run 'hpc up $H', then rerun." >&2; exit "$rc"
  fi
  [ "$rc" = 0 ] || { echo "rsync $1 failed ($rc)" >&2; exit 1; }
  echo "  pulled $2"
}

# 1. calibration
for f in CALIBRATION.md qc2_calibration.json; do pull "$SRC/$f" "$f"; done
echo "1 calibration: have CALIBRATION.md qc2_calibration.json"

# 2. rescore
[ -s rescore.json ] || python rescore.py
echo "2 rescore: have rescore.json"
[ -s FLOOR.md ] || { echo "FLOOR.md missing (hand-written; restore it from git)" >&2; exit 1; }

# 3. manifest
if [ ! -s MANIFEST.tsv ]; then
  {
    printf 'path\tbytes\tsha256\twhere\n'
    for f in "${OUTS[@]}"; do
      printf '%s\t%s\t%s\tgit\n' "$f" "$(wc -c < "$f" | tr -d ' ')" "$(sha "$f")"
    done
  } > MANIFEST.tsv.tmp
  mv MANIFEST.tsv.tmp MANIFEST.tsv
  echo "3 manifest: wrote MANIFEST.tsv"
fi

# 4. check
bad=0; n=0
while IFS=$'\t' read -r path bytes want where; do
  [ "$path" = path ] && continue
  n=$((n + 1))
  got=$(sha "$path")
  if [ "$got" != "$want" ]; then echo "MISMATCH $path ($where)"; bad=$((bad + 1)); fi
done < MANIFEST.tsv
echo "4 check: $((n - bad)) of $n outputs match MANIFEST.tsv"
[ "$bad" = 0 ]
