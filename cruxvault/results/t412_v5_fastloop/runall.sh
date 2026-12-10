#!/bin/bash
# t412 version-4 and version-5 Average-biology synthetic sets at share 0.1, 3 seeds each (fast
# loop, Solar), against original_aug and the v3 anchored label-only control (6 seeds each).
# Rebuilds this folder:
#
#   bash runall.sh
#
# No arguments, no environment variables. The fast-loop runs (chr1/chr8/chr21, 160k windows,
# --skip-headline) live on Solar under /project/compbio-lab/mfa76/t412/fastloop (not Fir /project:
# a deviation from AGENTS.md 4.11 rule 4; Solar was the PI-approved fast-loop cluster). Jobs and
# sets: RESULT.md. Rerunning the training: tools/t412/fastloop_job.sh with CODE set.
#
# Steps:
#   1. pull      any score file missing -> rsync every seed's score.json of the four arms
#   2. compare   paired.py on them -> paired_*.txt
#   3. manifest  MANIFEST.tsv missing -> hash every output
#   4. check     always: re-hash every MANIFEST.tsv row, exit 1 on any mismatch
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
PY=python3
REPO=$(git rev-parse --show-toplevel)
REMOTE=solar:/project/compbio-lab/mfa76/t412/fastloop/
LABELONLY=v3_anchored_labelonly__real_aug_syn_f0.1
NEW=(v4avg__real_aug_syn_f0.1 v5avg__real_aug_syn_f0.1)
OUTS=(paired_holdout_vs_original_aug.txt paired_val_vs_original_aug.txt
      paired_holdout_vs_labelonly.txt paired_val_vs_labelonly.txt)
for a in original_aug "$LABELONLY"; do for s in 0 1 2 3 4 5; do OUTS+=("runs/$a/seed$s/score.json"); done; done
for a in "${NEW[@]}"; do for s in 0 1 2; do OUTS+=("runs/$a/seed$s/score.json"); done; done

sha() { if command -v sha256sum >/dev/null; then sha256sum "$1" | cut -d' ' -f1
        else shasum -a 256 "$1" | cut -d' ' -f1; fi; }

missing=0; for f in "${OUTS[@]}"; do [ -e "$f" ] || missing=1; done
if [ "$missing" = 1 ]; then
  INC=(--include='runs/'); for f in "${OUTS[@]}"; do case $f in runs/*)
    d=${f%/score.json}; INC+=("--include=${d%/seed*}/" "--include=$d/" "--include=$f"); esac; done
  rsync -a -e 'ssh -o BatchMode=yes' "${INC[@]}" --exclude='*' "$REMOTE" ./ \
    || { echo "rsync failed: run \`hpc up solar\`"; exit 69; }
  echo "1 pull: score.json"
  for s in holdout val; do
    "$PY" "$REPO/tools/t412/fastloop/paired.py" runs original_aug --set $s > paired_${s}_vs_original_aug.txt
    "$PY" "$REPO/tools/t412/fastloop/paired.py" runs "$LABELONLY" --set $s > paired_${s}_vs_labelonly.txt
  done
  echo "2 compare: wrote paired_*.txt"
fi

if [ ! -s MANIFEST.tsv ]; then
  printf 'path\tbytes\tsha256\twhere\n' > MANIFEST.tsv
  for f in "${OUTS[@]}"; do printf '%s\t%s\t%s\tgit\n' "$f" "$(wc -c < "$f" | tr -d ' ')" "$(sha "$f")" >> MANIFEST.tsv; done
  echo "3 manifest: wrote MANIFEST.tsv"
fi

bad=0; n=0
while IFS=$'\t' read -r path bytes want where; do
  [ "$path" = path ] && continue
  n=$((n + 1))
  if [ "$(sha "$path")" != "$want" ]; then echo "MISMATCH $path ($where)"; bad=$((bad + 1)); fi
done < MANIFEST.tsv
echo "4 check: $((n - bad)) of $n outputs match MANIFEST.tsv"
[ "$bad" = 0 ]
