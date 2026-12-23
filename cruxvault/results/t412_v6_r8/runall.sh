#!/bin/bash
# t412 plan v6, round 8 (chunk C24r8): the round-8 diagnosis, the fits made from it, and the
# seed-1 variant priors. Rebuilds this folder:
#
#   bash runall.sh
#
# No arguments, no environment variables. Every step skips when its output exists, so a rerun of
# the finished folder only checks MANIFEST.tsv.
#
# Steps (cluster: Solar; this script writes only in this folder):
#   1. diag      diag_r8.json   missing -> rsync the Solar copy, written by diag_job.sh running
#                diag_r8.py on CPU. Solar needs the university VPN.
#   2. fits      fits_r8.json   missing -> fit_r8.py, which reads diag_r8.json and the real
#                per-pair values of the sibling folder ../t412_qc2_effects (Solar job 513290).
#                That folder belongs to another task and is read, never rebuilt here.
#   3. variants  variants/*.json missing -> make_priors.py with no argument, which writes the
#                four variant priors here and nothing outside this folder.
#   4. manifest  MANIFEST.tsv   missing -> hash every output
#   5. check     always: re-hash every MANIFEST.tsv row, print MISMATCH, exit 1 on any
# The .py and job .sh files are the source of those steps, not outputs.
# ssh exit 69 or 255 means the tunnel or the VPN is down: run `hpc up solar`, then rerun.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"

H=solar
SRC=/project/compbio-lab/mfa76/t412/v6_work/C24r8/diag/diag_r8.json
PY=/Users/mforooz/miniforge3/envs/candii/bin/python
PAIRS=../t412_qc2_effects/pair_values.tsv
VARIANTS=(peakfield sharpen13 sharpen13_ctrlflat sharpen16)
OUTS=(diag_r8.json fits_r8.json)
for v in "${VARIANTS[@]}"; do OUTS+=("variants/$v.json"); done

sha() {  # sha <file> -> hex digest (macOS shasum or GNU sha256sum)
  if command -v sha256sum >/dev/null; then sha256sum "$1" | cut -d' ' -f1
  else shasum -a 256 "$1" | cut -d' ' -f1; fi
}

# 1. diag
if [ ! -s diag_r8.json ]; then
  rc=0; rsync -a -e 'ssh -o BatchMode=yes' "$H:$SRC" diag_r8.json || rc=$?
  if [ "$rc" = 69 ] || [ "$rc" = 255 ]; then
    echo "ssh $H exited $rc: the tunnel is down. Run 'hpc up $H', then rerun." >&2; exit "$rc"
  fi
  [ "$rc" = 0 ] || { echo "rsync $H:$SRC failed; rerun diag_job.sh on Solar" >&2; exit 1; }
  echo "1 diag: pulled diag_r8.json"
else
  echo "1 diag: have diag_r8.json"
fi

# 2. fits
if [ ! -s fits_r8.json ]; then
  [ -s "$PAIRS" ] || { echo "$PAIRS is missing; rerun the t412_qc2_effects folder's runall.sh" >&2; exit 1; }
  "$PY" fit_r8.py > /dev/null
  echo "2 fits: wrote fits_r8.json"
fi

# 3. variants
miss=0
for v in "${VARIANTS[@]}"; do [ -s "variants/$v.json" ] || miss=1; done
if [ "$miss" = 1 ]; then
  "$PY" make_priors.py > /dev/null
  echo "3 variants: wrote ${#VARIANTS[@]} variant priors"
fi

# 4. manifest
if [ ! -s MANIFEST.tsv ]; then
  {
    printf 'path\tbytes\tsha256\twhere\n'
    for f in "${OUTS[@]}"; do
      printf '%s\t%s\t%s\tgit\n' "$f" "$(wc -c < "$f" | tr -d ' ')" "$(sha "$f")"
    done
  } > MANIFEST.tsv.tmp
  mv MANIFEST.tsv.tmp MANIFEST.tsv
  echo "4 manifest: wrote MANIFEST.tsv"
fi

# 5. check
bad=0; n=0
while IFS=$'\t' read -r path bytes want where; do
  [ "$path" = path ] && continue
  n=$((n + 1))
  if [ "$(sha "$path")" != "$want" ]; then echo "MISMATCH $path ($where)"; bad=$((bad + 1)); fi
done < MANIFEST.tsv
echo "5 check: $((n - bad)) of $n outputs match MANIFEST.tsv"
[ "$bad" = 0 ]
