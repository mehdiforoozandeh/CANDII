#!/bin/bash
# Task t412: the covariate-effect study (Fir) and the Solar fast-loop synthetic GPU smoke.
# Rebuilds this folder:
#
#   bash runall.sh
#
# No arguments, no environment variables. Every step skips when its output exists, so a rerun of
# the finished folder only checks MANIFEST.tsv.
#
# Steps (this script writes only in this folder):
#   1. covstudy  covstudy/*.tsv, covstudy/*.json  missing -> rsync from Fir
#                /scratch/mforooz/t412/covstudy/agg/ (the agg/ outputs of tools/t412/covstudy.py,
#                job script tools/t412/covstudy_job.sh). The big intermediates (features.h5,
#                tracks/, pairs/, arrays/) stay on Fir; COVSTUDY.md names them.
#   2. fastloop  fastloop/smoke_synth_gpu_runs.tsv      <- Solar out/runs.tsv of the smoke
#                fastloop/smoke_synth_gpu_job512248.log <- Solar slurm-logs/t412flsm-512248.out
#                fastloop/prior_ref.tsv                 <- Fir, written by
#                  python tools/t412/fastloop/prior_ref.py
#                    --index /scratch/mforooz/t406/CF/tracks_sparse.tsv
#                    --evalset /scratch/mforooz/t406/sparse_v131/evalset_sparse.json
#                    --out /scratch/mforooz/t412/fastloop_ref/prior_ref.tsv
#                Solar needs the university VPN.
#   3. manifest  MANIFEST.tsv missing -> hash every output
#   4. check     always: re-hash every MANIFEST.tsv row, print MISMATCH, exit 1 on any
# Hand-written prose (covstudy/COVSTUDY.md) is not an output and this script never writes it.
# ssh exit 69 or 255 means the tunnel is down: run `hpc up fir` or `hpc up solar`, then rerun.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"

FIR_AGG=/scratch/mforooz/t412/covstudy/agg
COVSTUDY=(crop_pairs.tsv knob_pairs.tsv priors.json results.json track_stats.tsv verify_chr12.tsv)
OUTS=()
for f in "${COVSTUDY[@]}"; do OUTS+=("covstudy/$f"); done
OUTS+=(fastloop/prior_ref.tsv fastloop/smoke_synth_gpu_runs.tsv fastloop/smoke_synth_gpu_job512248.log)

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
  [ "$rc" = 0 ] || { echo "rsync $1:$2 failed; see the step comment at the top" >&2; exit 1; }
  echo "pulled $3"
}

# 1. covstudy
for f in "${COVSTUDY[@]}"; do pull fir "$FIR_AGG/$f" "covstudy/$f"; done
echo "1 covstudy: ${#COVSTUDY[@]} outputs present"

# 2. fastloop
pull solar /project/compbio-lab/mfa76/t412/fastloop_smoke/out/runs.tsv fastloop/smoke_synth_gpu_runs.tsv
pull solar /project/compbio-lab/mfa76/slurm-logs/t412flsm-512248.out fastloop/smoke_synth_gpu_job512248.log
pull fir /scratch/mforooz/t412/fastloop_ref/prior_ref.tsv fastloop/prior_ref.tsv
echo "2 fastloop: 3 outputs present"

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
  if [ "$(sha "$path")" != "$want" ]; then echo "MISMATCH $path ($where)"; bad=$((bad + 1)); fi
done < MANIFEST.tsv
echo "4 check: $((n - bad)) of $n outputs match MANIFEST.tsv"
[ "$bad" = 0 ]
