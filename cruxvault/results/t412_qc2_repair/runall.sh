#!/bin/bash
# QC v2 repair (t412, builder C13r): repaired calibration of tools/t412/realism2.py and the
# repaired QC v2 scores of the old synthetic sets v4_small and v5_small.
#
#   bash runall.sh
#
# No arguments. Every step skips when its output exists, so a rerun of the finished folder only
# checks MANIFEST.tsv.
#
# Steps (cluster: Solar; this script writes only in this folder):
#   0. diagnosis    diag_cv.json stays on Solar (1.1 MB; manifest row "solar"). Slurm job 513345:
#                   `sbatch diag_job.sh` (training CV folds only, no val row), code dir
#                   code_v6_C13r. `python diag_analyze.py diag_cv.json` prints the comparison of
#                   correlation intervals quoted in CALIBRATION_R.md.
#   1. calibration  CALIBRATION.md, qc2_calibration.json   missing -> rsync the Solar copy
#                   (Slurm job 513353: CODE=code_v6_C13r WORK=v6_work/C13r MODE=calibrate
#                   tools/t412/realism2_job.sh; also committed as tools/t412/fits/qc2_calibration.json)
#   2. sets         <set>/QC2.md, qc2.json, qc2_tracks.tsv   missing -> rsync (jobs 513354 v4_small,
#                   513355 v5_small: MODE=run SET=<set> COUNT_MODEL=v6_work/C14_r3/countmodel_<set>.json
#                   EFFECTS=v6_work/C13b/effects_<set>/effects.json tools/t412/realism2_job.sh)
#   CALIBRATION_R.md is written by hand from the files above; it is only hashed.
#   3. manifest     MANIFEST.tsv      missing -> hash every output
#   4. check        always: re-hash every MANIFEST.tsv row (solar rows over ssh), print MISMATCH,
#                   exit 1 on any
# ssh exit 69 or 255 means the tunnel or the VPN is down: run `hpc up solar`, then rerun.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"

H=solar
SRC=/project/compbio-lab/mfa76/t412/v6_work/C13r
SETS=(v4_small v5_small)
OUTS=(CALIBRATION.md qc2_calibration.json CALIBRATION_R.md)
for s in "${SETS[@]}"; do OUTS+=("$s/QC2.md" "$s/qc2.json" "$s/qc2_tracks.tsv"); done

sha() {  # sha <file> -> hex digest (macOS shasum or GNU sha256sum)
  if command -v sha256sum >/dev/null; then sha256sum "$1" | cut -d' ' -f1
  else shasum -a 256 "$1" | cut -d' ' -f1; fi
}

remote() {  # remote <command>: ssh with the tunnel check
  local rc=0 out
  out=$(ssh -n -o BatchMode=yes "$H" "$1") || rc=$?
  if [ "$rc" = 255 ] || [ "$rc" = 69 ]; then
    echo "ssh $H exited $rc: the tunnel is down. Run 'hpc up $H', then rerun." >&2; exit "$rc"
  fi
  [ "$rc" = 0 ] || { echo "ssh $H '$1' failed ($rc)" >&2; exit 1; }
  printf '%s\n' "$out"
}

pull() {  # pull <remote path> <local path>
  [ -s "$2" ] && return 0
  mkdir -p "$(dirname "$2")"
  local rc=0
  rsync -a -e 'ssh -o BatchMode=yes' "$H:$1" "$2" || rc=$?
  if [ "$rc" = 255 ] || [ "$rc" = 69 ]; then
    echo "ssh $H exited $rc: the tunnel is down. Run 'hpc up $H', then rerun." >&2; exit "$rc"
  fi
  [ "$rc" = 0 ] || { echo "rsync $1 failed ($rc)" >&2; exit 1; }
  echo "  pulled $2"
}

# 1. calibration
for f in CALIBRATION.md qc2_calibration.json; do pull "$SRC/calibration/$f" "$f"; done
echo "1 calibration: have CALIBRATION.md qc2_calibration.json"

# 2. sets
for s in "${SETS[@]}"; do
  for f in QC2.md qc2.json qc2_tracks.tsv; do pull "$SRC/$s/$f" "$s/$f"; done
done
echo "2 sets: have ${SETS[*]}"
[ -s CALIBRATION_R.md ] || { echo "CALIBRATION_R.md missing (hand-written; restore it from git)" >&2; exit 1; }

# 3. manifest
if [ ! -s MANIFEST.tsv ]; then
  {
    printf 'path\tbytes\tsha256\twhere\n'
    for f in "${OUTS[@]}"; do
      printf '%s\t%s\t%s\tgit\n' "$f" "$(wc -c < "$f" | tr -d ' ')" "$(sha "$f")"
    done
    read -r b h <<< "$(remote "wc -c < $SRC/diag_cv.json; sha256sum $SRC/diag_cv.json | cut -d' ' -f1" | tr '\n' ' ')"
    printf '%s\t%s\t%s\tsolar:%s\n' diag_cv.json "$b" "$h" "$SRC/diag_cv.json"
  } > MANIFEST.tsv.tmp
  mv MANIFEST.tsv.tmp MANIFEST.tsv
  echo "3 manifest: wrote MANIFEST.tsv"
fi

# 4. check
bad=0; n=0
while IFS=$'\t' read -r path bytes want where; do
  [ "$path" = path ] && continue
  n=$((n + 1))
  if [ "$where" = git ]; then got=$(sha "$path")
  else got=$(remote "sha256sum ${where#solar:} | cut -d' ' -f1"); fi
  if [ "$got" != "$want" ]; then echo "MISMATCH $path ($where)"; bad=$((bad + 1)); fi
done < MANIFEST.tsv
echo "4 check: $((n - bad)) of $n outputs match MANIFEST.tsv"
[ "$bad" = 0 ]
