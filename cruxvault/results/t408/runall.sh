#!/bin/bash
# t408 head-to-head: Max Libbrecht's measurement-model head (v2) against miniCANDI, three seeds
# each, on the 256-region same-view confirmation set (p256_sv) of eic_v1_3. Rebuilds this folder:
#
#   bash runall.sh
#
# No arguments, no environment variables. Every step skips when its output exists; a rerun of the
# finished folder only checks MANIFEST.tsv.
#
# Inputs (frozen there; this script never rebuilds them):
#   miniCANDI  $A/seed{0,1,2}: t401 (rcp_combo_w2x_unet_ext), trained and scored by kit RCP9
#   MM head    $B/seed{0,1,2}: t408 (rcp_combo_w2x_unet_ext_mm), kit T408 = RCP9 + mm_head.py;
#              trained, predicted and scored by slurm/t408/submit.sh (job ids: $B/jobs.tsv)
# If a scores.json is missing there, rerun that task's scoring; this script does not submit.
#
# Steps (cluster: Fir; writes only under $T there and only in this folder here):
#   1. pull      scores/<arm>_seed<k>.json and runs/<arm>_seed<k>.json (run.json), jobs.tsv
#   2. headline  headline.tsv: arm_report headline over both arms (symlinked runs dir $T/runs)
#   3. summary   summary.json: python summarize.py (per-seed values the deck reads)
#   4. manifest  MANIFEST.tsv
#   5. check     re-hash every MANIFEST.tsv row; exit 1 on a mismatch
# ssh exit 69 or 255 means the tunnel is down: run `hpc up fir`, then rerun.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"

H=fir
ONION=/project/def-maxwl/mforooz/ONION
A=$ONION/runs_t401/rcp_combo_w2x_unet_ext
B=$ONION/runs_t408/rcp_combo_w2x_unet_ext_mm
KIT=/project/def-maxwl/mforooz/onion_kit/T408
BASE=$ONION/eval/eic_v1_3/baselines
T=$ONION/runs_t408/compare_p256_sv
SUB=p256_sv
PY=python3

remote() {
  local rc=0
  ssh -o BatchMode=yes "$H" "$1" 2>/dev/null || rc=$?
  if [ "$rc" = 69 ] || [ "$rc" = 255 ]; then
    echo "ssh $H exited $rc: the tunnel is down. Run 'hpc up $H', then rerun." >&2
    exit "$rc"
  fi
  return "$rc"
}
sha() { if command -v sha256sum >/dev/null; then sha256sum "$1" | cut -d' ' -f1
        else shasum -a 256 "$1" | cut -d' ' -f1; fi; }
pull() {  # pull <remote path> <local path>
  [ -s "$2" ] && return 0
  mkdir -p "$(dirname "$2")"
  rsync -a -e 'ssh -o BatchMode=yes' "$H:$1" "$2" || { echo "rsync $1 failed" >&2; exit 1; }
  echo "1 pull: $2"
}

# 1. pull
for s in 0 1 2; do
  pull "$A/seed$s/$SUB/scores.json" "scores/minicandi_seed$s.json"
  pull "$B/seed$s/$SUB/scores.json" "scores/mm_head_seed$s.json"
  pull "$A/seed$s/run.json" "runs/minicandi_seed$s.json"
  pull "$B/seed$s/run.json" "runs/mm_head_seed$s.json"
done
pull "$B/jobs.tsv" "jobs.tsv"

# 2. headline
if [ ! -s headline.tsv ]; then
  remote "set -e; mkdir -p $T/runs/minicandi $T/runs/mm_head; for s in 0 1 2; do ln -sfn $A/seed\$s $T/runs/minicandi/seed\$s; ln -sfn $B/seed\$s $T/runs/mm_head/seed\$s; done; module load python/3.11 >/dev/null 2>&1; cd $KIT; python3 tools/onion_eval/arm_report.py headline --runs $T/runs --baselines $BASE --sub $SUB --out $T/headline.tsv"
  pull "$T/headline.tsv" headline.tsv
fi

# 3. summary
[ -s summary.json ] || $PY summarize.py

# 4. manifest
if [ ! -s MANIFEST.tsv ]; then
  {
    printf 'path\tbytes\tsha256\twhere\n'
    for f in scores/*.json runs/*.json jobs.tsv headline.tsv summary.json; do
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
  if [ "$got" != "$want" ]; then echo "MISMATCH $path"; bad=$((bad + 1)); fi
done < MANIFEST.tsv
echo "5 check: $((n - bad)) of $n outputs match MANIFEST.tsv"
[ "$bad" = 0 ]
