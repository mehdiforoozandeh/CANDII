#!/bin/bash
# Covariate-response test of the label-only control arm (t412, builder C19; D23, D25): RESULT.md.
# Rebuilds this folder:
#
#   bash runall.sh
#
# No arguments. Every step skips when its output exists, so a rerun of the finished folder only
# checks MANIFEST.tsv.
#
# Steps (cluster: Solar; this script writes only in this folder):
#   1. predictions  predict/*.json (12: label-only arm and original_aug, seeds 0-5)
#                   missing -> rsync the Solar copies (Slurm array JOBID below ran
#                   tools/t412/relabel_response_job.sh from code_v6_C19 at git sha CODE_SHA)
#   2. report       result.json, pairs.tsv, RESULT.md   missing -> relabel_response.py report
#   3. manifest     MANIFEST.tsv      missing -> hash every output
#   4. check        always: re-hash every MANIFEST.tsv row, print MISMATCH, exit 1 on any
# ssh exit 69 or 255 means the tunnel or the VPN is down: run `hpc up solar`, then rerun.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
ROOT=$(cd ../../.. && pwd)

H=solar
SRC=/project/compbio-lab/mfa76/t412/v6_work/C19/relabel_response
JOBID=513298
CODE_SHA=c23ab865fd34d222e67359c77cfaa2c78bab6921
PY=$HOME/miniforge3/envs/candii/bin/python
[ -x "$PY" ] || PY=python3
REPORT_OUTS=(result.json pairs.tsv RESULT.md)

sha() {  # sha <file> -> hex digest (macOS shasum or GNU sha256sum)
  if command -v sha256sum >/dev/null; then sha256sum "$1" | cut -d' ' -f1
  else shasum -a 256 "$1" | cut -d' ' -f1; fi
}

# 1. predictions
n=$( (ls predict/*.json 2>/dev/null || true) | wc -l | tr -d ' ')
if [ "$n" = 12 ]; then echo "1 predictions: have 12"
else
  mkdir -p predict
  rc=0
  rsync -a -e 'ssh -o BatchMode=yes' "$H:$SRC/*.json" predict/ || rc=$?
  if [ "$rc" = 255 ] || [ "$rc" = 69 ]; then
    echo "ssh $H exited $rc: the tunnel is down. Run 'hpc up $H', then rerun." >&2; exit "$rc"
  fi
  [ "$rc" = 0 ] || { echo "rsync $SRC failed ($rc); rerun job $JOBID (sha $CODE_SHA)" >&2; exit 1; }
  echo "1 predictions: pulled $(ls predict/*.json | wc -l | tr -d ' ')"
fi

# 2. report
if [ -s result.json ] && [ -s pairs.tsv ] && [ -s RESULT.md ]; then echo "2 report: have it"
else
  PYTHONPATH="$ROOT/tools" "$PY" "$ROOT/tools/t412/relabel_response.py" report \
    --inputs predict --out-dir .
  echo "2 report: written"
fi

# 3. manifest
if [ ! -s MANIFEST.tsv ]; then
  {
    printf 'path\tbytes\tsha256\twhere\n'
    for f in predict/*.json "${REPORT_OUTS[@]}"; do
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
