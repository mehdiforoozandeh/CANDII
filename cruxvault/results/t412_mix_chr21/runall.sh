#!/bin/bash
# t412 chunk C25 (D38): exploratory chr21 training test of synthetic data (generator v6, round-5
# priors) at window shares 0, 0.10, 0.30 against the relabelling bar (D6). Rebuilds this folder:
#
#   bash runall.sh
#
# No arguments. Every step skips when its output exists, so a rerun of the finished folder only
# checks MANIFEST.tsv. The runs live on Solar under /project/compbio-lab/mfa76/t412/fastloop_chr21
# (jobs and commands: RESULT.md). Rerunning the training: tools/t412/mix_job.sh and
# tools/t412/fastloop_job.sh with run.py --chroms chr21.
#
# Steps (cluster: Solar; this script writes only in this folder):
#   1. pull      any score.json or runs.tsv missing -> rsync them
#   2. compare   table.md (tools/t412/fastloop/mix_summary.py) and paired_*.txt
#                (tools/t412/fastloop/paired.py, r_mu_obs per target, seeds averaged)
#   3. manifest  MANIFEST.tsv missing -> hash every output
#   4. check     always: re-hash every MANIFEST.tsv row, exit 1 on any mismatch
# ssh exit 69 or 255 means the tunnel or the VPN is down: run `hpc up solar`, then rerun.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
ROOT=$(cd ../../.. && pwd)
PY=python3
REMOTE=solar:/project/compbio-lab/mfa76/t412/fastloop_chr21/
BASE=original_aug
BAR=v3_anchored_labelonly__real_aug_syn_f0.1
SYN=(v6r5c25__real_aug_syn_f0.1 v6r5c25__real_aug_syn_f0.3)
OUTS=(runs.tsv table.md)
for s in holdout val; do OUTS+=("paired_${s}_vs_$BASE.txt" "paired_${s}_vs_bar.txt"); done
for a in "$BASE" "${SYN[@]}" "$BAR"; do for k in 0 1 2; do OUTS+=("runs/$a/seed$k/score.json"); done; done

sha() { if command -v sha256sum >/dev/null; then sha256sum "$1" | cut -d' ' -f1
        else shasum -a 256 "$1" | cut -d' ' -f1; fi; }

# 1. pull
missing=0; for f in "${OUTS[@]}"; do case $f in runs*) [ -e "$f" ] || missing=1;; esac; done
if [ "$missing" = 1 ]; then
  INC=(--include=runs.tsv --include='runs/')
  for f in "${OUTS[@]}"; do case $f in runs/*)
    d=${f%/score.json}; INC+=("--include=${d%/seed*}/" "--include=$d/" "--include=$f"); esac; done
  rc=0; rsync -a -e 'ssh -o BatchMode=yes' "${INC[@]}" --exclude='*' "$REMOTE" ./ || rc=$?
  [ "$rc" = 0 ] || { echo "rsync failed ($rc): run 'hpc up solar', then rerun" >&2; exit 69; }
  echo "1 pull: score.json and runs.tsv"
else echo "1 pull: have every score.json"; fi

# 2. compare
if [ ! -s table.md ]; then
  "$PY" "$ROOT/tools/t412/fastloop/mix_summary.py" runs --baseline "$BASE" --bar "$BAR" \
      --arms "${SYN[@]}" > table.md
  for s in holdout val; do
    "$PY" "$ROOT/tools/t412/fastloop/paired.py" runs "$BASE" --set $s > "paired_${s}_vs_$BASE.txt"
    "$PY" "$ROOT/tools/t412/fastloop/paired.py" runs "$BAR" --set $s > "paired_${s}_vs_bar.txt"
  done
  echo "2 compare: wrote table.md and paired_*.txt"
else echo "2 compare: have table.md"; fi

# 3. manifest
if [ ! -s MANIFEST.tsv ]; then
  { printf 'path\tbytes\tsha256\twhere\n'
    for f in "${OUTS[@]}"; do printf '%s\t%s\t%s\tgit\n' "$f" "$(wc -c < "$f" | tr -d ' ')" "$(sha "$f")"; done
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
