#!/bin/bash
# Noise model (NB dispersion trend at 25 bp) and count-model reference of QC v2 (t412, plan v6,
# chunk C14): NOISE.md. Rebuilds this folder:
#
#   bash runall.sh
#
# No arguments. Every step skips when its output exists, so a rerun of the finished folder only
# checks MANIFEST.tsv.
#
# Steps (cluster: Solar; this script writes only in this folder):
#   1. fit outputs  noise_params.json, countmodel_ref.json, countmodel_v4_small.json,
#                   countmodel_v5_small.json   missing -> rsync the Solar copy (Slurm job
#                   written in NOISE.md, tools/t412/noisefit_job.sh). tools/t412/fits/
#                   noise_params.json and countmodel_ref.json are byte copies of these.
#   2. figure       fig_phi.svg    missing -> noisefit.py svg (standard library SVG)
#   3. report       NOISE.md       missing -> noisefit.py report
#   4. manifest     MANIFEST.tsv   missing -> hash every output
#   5. check        always: re-hash every MANIFEST.tsv row, print MISMATCH, exit 1 on any
# ssh exit 69 or 255 means the tunnel or the VPN is down: run `hpc up solar`, then rerun.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
ROOT=$(cd ../../.. && pwd)
PY=${PYTHON:-python3}

H=solar
SRC=/project/compbio-lab/mfa76/t412/v6_work/C14_r3
PULL=(noise_params.json countmodel_ref.json countmodel_v4_small.json countmodel_v5_small.json)
OUTS=("${PULL[@]}" fig_phi.svg NOISE.md)

sha() {  # sha <file> -> hex digest (macOS shasum or GNU sha256sum)
  if command -v sha256sum >/dev/null; then sha256sum "$1" | cut -d' ' -f1
  else shasum -a 256 "$1" | cut -d' ' -f1; fi
}

# 1. fit outputs
for f in "${PULL[@]}"; do
  if [ -s "$f" ]; then echo "1 fit outputs: have $f"; continue; fi
  rc=0
  rsync -a -e 'ssh -o BatchMode=yes' "$H:$SRC/$f" "$f" || rc=$?
  if [ "$rc" = 255 ] || [ "$rc" = 69 ]; then
    echo "ssh $H exited $rc: the tunnel is down. Run 'hpc up $H', then rerun." >&2; exit "$rc"
  fi
  [ "$rc" = 0 ] || { echo "rsync $SRC/$f failed ($rc)" >&2; exit 1; }
  echo "1 fit outputs: pulled $f"
done

# 2. figure
if [ -s fig_phi.svg ]; then echo "2 figure: have fig_phi.svg"
else
  PYTHONPATH="$ROOT/tools" "$PY" "$ROOT/tools/t412/noisefit.py" svg --params noise_params.json \
    --out fig_phi.svg
  echo "2 figure: rendered"
fi

# 3. report
if [ -s NOISE.md ]; then echo "3 report: have NOISE.md"
else
  PYTHONPATH="$ROOT/tools" "$PY" "$ROOT/tools/t412/noisefit.py" report --dir .
  echo "3 report: wrote NOISE.md"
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
  got=$(sha "$path")
  if [ "$got" != "$want" ]; then echo "MISMATCH $path ($where)"; bad=$((bad + 1)); fi
done < MANIFEST.tsv
echo "5 check: $((n - bad)) of $n outputs match MANIFEST.tsv"
[ "$bad" = 0 ]
