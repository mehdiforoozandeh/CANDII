#!/bin/bash
# Gap table of training against blind covariate cells, and the D19 allocation (t412, builder
# C18): GAP.md. Rebuilds this folder:
#
#   bash runall.sh
#
# No arguments. Every step skips when its output exists, so a rerun of the finished folder only
# checks MANIFEST.tsv.
#
# Steps (cluster: Solar; this script writes only in this folder):
#   1. gap table   GAP.md, gap_cells.tsv, measurements_by_setup.tsv, allocation.json
#                  missing -> rsync the Solar copies. Slurm job 513292 wrote them (code
#                  /project/compbio-lab/mfa76/t412/code_v6_C18, git 12240b34):
#                    gaptable.py build --real data/tables/eic_v1_3_2_c3/measurements.tsv \
#                      --blind cruxvault/results/t406/covshift/covshift_targets.tsv \
#                      --blind-cells cruxvault/results/t406/tracks.tsv \
#                      --exclude tools/t412/pefold_exclude.txt --out v6_work/C18/gap
#                  (metadata only; the full sbatch is v6_work/C18/gap.sbatch on Solar).
#                  allocation.json is the same file as tools/t412/fits/allocation.json.
#   2. manifest    MANIFEST.tsv  missing -> hash every output
#   3. check       always: re-hash every MANIFEST.tsv row, print MISMATCH, exit 1 on any
# ssh exit 69 or 255 means the tunnel or the VPN is down: run `hpc up solar`, then rerun.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"

H=solar
SRC=/project/compbio-lab/mfa76/t412/v6_work/C18/gap
OUTS=(GAP.md gap_cells.tsv measurements_by_setup.tsv allocation.json)

sha() {  # sha <file> -> hex digest (macOS shasum or GNU sha256sum)
  if command -v sha256sum >/dev/null; then sha256sum "$1" | cut -d' ' -f1
  else shasum -a 256 "$1" | cut -d' ' -f1; fi
}

# 1. gap table
miss=0
for f in "${OUTS[@]}"; do [ -s "$f" ] || miss=1; done
if [ "$miss" = 0 ]; then echo "1 gap table: have all outputs"
else
  for f in "${OUTS[@]}"; do
    [ -s "$f" ] && continue
    rc=0
    rsync -a -e 'ssh -o BatchMode=yes' "$H:$SRC/$f" "$f" || rc=$?
    if [ "$rc" = 255 ] || [ "$rc" = 69 ]; then
      echo "ssh $H exited $rc: the tunnel is down. Run 'hpc up $H', then rerun." >&2; exit "$rc"
    fi
    [ "$rc" = 0 ] || { echo "rsync $SRC/$f failed ($rc)" >&2; exit 1; }
  done
  echo "1 gap table: pulled missing outputs"
fi

# 2. manifest
if [ ! -s MANIFEST.tsv ]; then
  {
    printf 'path\tbytes\tsha256\twhere\n'
    for f in "${OUTS[@]}"; do
      printf '%s\t%s\t%s\tgit\n' "$f" "$(wc -c < "$f" | tr -d ' ')" "$(sha "$f")"
    done
  } > MANIFEST.tsv.tmp
  mv MANIFEST.tsv.tmp MANIFEST.tsv
  echo "2 manifest: wrote MANIFEST.tsv"
fi

# 3. check
bad=0; n=0
while IFS=$'\t' read -r path bytes want where; do
  [ "$path" = path ] && continue
  n=$((n + 1))
  got=$(sha "$path")
  if [ "$got" != "$want" ]; then echo "MISMATCH $path ($where)"; bad=$((bad + 1)); fi
done < MANIFEST.tsv
echo "3 check: $((n - bad)) of $n outputs match MANIFEST.tsv"
[ "$bad" = 0 ]
