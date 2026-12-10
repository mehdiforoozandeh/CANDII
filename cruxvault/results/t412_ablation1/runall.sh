#!/bin/bash
# t412 first synthetic-data ablation (fast loop, Solar). Rebuilds this folder:
#
#   bash runall.sh
#
# No arguments, no environment variables. The 21 fast-loop runs (7 arms x 3 seeds, chr1/chr8/chr21,
# 160k windows) live on Solar under /project/compbio-lab/mfa76/t412/fastloop (not Fir /project:
# a deviation from AGENTS.md 4.11 rule 4; Solar was the PI-approved fast-loop cluster). Jobs and
# arms: DECISIONS.md rows of 2026-12-09. Rerunning the training: tools/t412/fastloop_job.sh.
#
# Steps:
#   1. pull      runs.tsv or any score file missing -> rsync runs.tsv and every seed's score.json
#   2. compare   summary.py and paired.py on them -> arm_summary.txt, paired_*.txt
#   3. manifest  MANIFEST.tsv missing -> hash every output
#   4. check     always: re-hash every MANIFEST.tsv row, exit 1 on any mismatch
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
PY=python3
REPO=$(git rev-parse --show-toplevel)
REMOTE=solar:/project/compbio-lab/mfa76/t412/fastloop/
ARMS=(original_aug original v3_anchored__synthetic v3_anchored__real_aug_syn v3_unanchored__real_aug_syn
      v3_unanchored_labelonly__real_aug_syn v3_anchored_labelonly__real_aug_syn)
OUTS=(runs.tsv arm_summary.txt paired_holdout_vs_original_aug.txt paired_val_vs_original_aug.txt
      paired_holdout_vs_anchored_labelonly.txt paired_val_vs_anchored_labelonly.txt)
for a in "${ARMS[@]}"; do for s in 0 1 2; do OUTS+=("runs/$a/seed$s/score.json"); done; done

sha() { if command -v sha256sum >/dev/null; then sha256sum "$1" | cut -d' ' -f1
        else shasum -a 256 "$1" | cut -d' ' -f1; fi; }

missing=0; for f in "${OUTS[@]}"; do [ -e "$f" ] || missing=1; done
if [ "$missing" = 1 ]; then
  rsync -a -e 'ssh -o BatchMode=yes' --include='runs.tsv' --include='runs/' \
    $(for a in "${ARMS[@]}"; do printf -- "--include=runs/%s/ --include=runs/%s/seed*/ --include=runs/%s/seed*/score.json " "$a" "$a" "$a"; done) \
    --exclude='*' "$REMOTE" ./ || { echo "rsync failed: run \`hpc up solar\`"; exit 69; }
  echo "1 pull: runs.tsv + score.json"
  "$PY" "$REPO/tools/t412/fastloop/summary.py" runs.tsv > arm_summary.txt
  for s in holdout val; do
    "$PY" "$REPO/tools/t412/fastloop/paired.py" runs original_aug --set $s > paired_${s}_vs_original_aug.txt
    "$PY" "$REPO/tools/t412/fastloop/paired.py" runs v3_anchored_labelonly__real_aug_syn --set $s > paired_${s}_vs_anchored_labelonly.txt
  done
  echo "2 compare: wrote arm_summary.txt paired_*.txt"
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
