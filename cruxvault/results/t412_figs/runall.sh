#!/bin/bash
# Visual inspection of synthetic CANDI training tracks (t412, builder C12): FIGS.md.
# Rebuilds this folder:
#
#   bash runall.sh
#
# No arguments. Every step skips when its output exists, so a rerun of the finished folder only
# checks MANIFEST.tsv.
#
# Steps (cluster: Solar; this script writes only in this folder):
#   1. figure data  figs.json         missing -> rsync the Solar copy (Slurm job 513242 wrote it
#                                      with tools/t412/realism_figs.py; command in FIGS.md)
#   2. figures      fig1_tracks.svg, fig2_realism.svg   missing -> render figs.json with
#                                      tools/t412/realism_figs_svg.py (standard library only)
#   3. manifest     MANIFEST.tsv      missing -> hash every output
#   4. check        always: re-hash every MANIFEST.tsv row, print MISMATCH, exit 1 on any
# ssh exit 69 or 255 means the tunnel or the VPN is down: run `hpc up solar`, then rerun.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
ROOT=$(cd ../../.. && pwd)

H=solar
SRC=/project/compbio-lab/mfa76/t412/figs_c12/figs.json
OUTS=(figs.json fig1_tracks.svg fig2_realism.svg)

sha() {  # sha <file> -> hex digest (macOS shasum or GNU sha256sum)
  if command -v sha256sum >/dev/null; then sha256sum "$1" | cut -d' ' -f1
  else shasum -a 256 "$1" | cut -d' ' -f1; fi
}

# 1. figure data
if [ -s figs.json ]; then echo "1 figure data: have figs.json"
else
  rc=0
  rsync -a -e 'ssh -o BatchMode=yes' "$H:$SRC" figs.json || rc=$?
  if [ "$rc" = 255 ] || [ "$rc" = 69 ]; then
    echo "ssh $H exited $rc: the tunnel is down. Run 'hpc up $H', then rerun." >&2; exit "$rc"
  fi
  [ "$rc" = 0 ] || { echo "rsync $SRC failed ($rc)" >&2; exit 1; }
  echo "1 figure data: pulled figs.json"
fi

# 2. figures
if [ -s fig1_tracks.svg ] && [ -s fig2_realism.svg ]; then echo "2 figures: have both SVGs"
else
  python3 "$ROOT/tools/t412/realism_figs_svg.py" figs.json .
  echo "2 figures: rendered"
fi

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
