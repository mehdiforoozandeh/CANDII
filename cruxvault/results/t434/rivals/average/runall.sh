#!/bin/bash
# t434 C10: the Average (the scorer's position average at the target's depth) on the ICC board,
# through the rival store adapter (tools/t434/rival_store.py, plan I9). Rebuilds this folder:
#
#   bash runall.sh            (no arguments; Fir; skips what exists; never resubmits a name in
#                              JOBS.tsv; submitter slurm/t434/rival_score.sh)
#   bash runall.sh --status   one line per JOBS.tsv job (name, id, state); exits 0
#
# Steps:
#   0. kit       kit T434C10 absent on Fir: push it (tools/onion_kit/push_kit.sh)
#   1. store     job t434_average_store: the Average's predictions, the per-assay NB dispersion on
#                the eval set's fit_regions, the prediction store
#   2. metrics   after the store job COMPLETED: projection = measured store CPU-h + 35.7 (the t408
#                metric phase, 28.5 CPU-h on 16 CPUs, at the 20-CPU form) must be <= CAP (the plan's
#                30, from tools/t434/budget_caps.tsv; T434_C10_CAP overrides it), else STOP and
#                nothing more is submitted; then job t434_average_metrics
#   3. pull      scores.json (-> scores/average.json; eval-set hash checked), fit.json, STORE.json
#   4. cost.tsv  (sacct ElapsedRaw x AllocCPUS over every JOBS.tsv id), MANIFEST.tsv
# Cluster outputs: fir:/scratch/mforooz/t434/rivals/average/{pred,fit.json,store,score,logs}.
# ssh exit 69/255: `hpc up fir`.
set -euo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REPO=$(cd "$HERE/../../../../.." && pwd)
cd "$HERE"
H=fir
KIT=/project/def-maxwl/mforooz/onion_kit/T434C10
R=/scratch/mforooz/t434/rivals/average
EVSHA=4ece1ab354f2aa2ef488a3be16094943158b7ddcc95aafffafe45be4005ab7cb
CAP=${T434_C10_CAP:-$(awk -F'\t' '$1=="C10"{print $3}' "$REPO/tools/t434/budget_caps.tsv")}
METRICS_EST=35.7
SUB="$REPO/slurm/t434/rival_score.sh"

remote() {
  local rc=0
  ssh -o BatchMode=yes "$H" "$1" 2>/dev/null || rc=$?
  if [ "$rc" = 69 ] || [ "$rc" = 255 ]; then
    echo "ssh $H exited $rc: the tunnel is down. Run 'hpc up $H', then rerun." >&2; exit "$rc"
  fi
  return "$rc"
}
jobid() { [ -f JOBS.tsv ] && awk -F'\t' -v k="$1" 'NR>1 && $1==k{print $3}' JOBS.tsv | tail -1 || true; }
state() { remote "sacct -S 2026-12-13 -j $1 -X -n -o State%20" </dev/null | tr -s ' \n' ' ' || true; }
live() { case "$1" in *PENDING*|*RUNNING*|*REQUEUED*|*CONFIGURING*|*COMPLETING*) return 0 ;; esac; return 1; }
cpu_h() { remote "sacct -S 2026-12-13 -j $1 -X -n -P -o ElapsedRaw,AllocCPUS" </dev/null | awk -F'|' '{s+=$1*$2} END{printf "%.2f", s/3600}'; }

if [ "${1:-}" = --status ]; then
  if [ ! -s JOBS.tsv ]; then echo "rivals/average: no job recorded"; exit 0; fi
  awk -F'\t' 'NR>1{print $1, $2, $3, $7, $8}' JOBS.tsv | while read -r name cl id cap sub; do
    s=$(ssh -o BatchMode=yes "$cl" "sacct -S 2026-12-13 -j $id -X -n -o State%20,Elapsed" </dev/null 2>/dev/null | tr -s ' ' | paste -sd' ' -) \
      || s="UNKNOWN (ssh to $cl failed: run 'hpc up $cl')"
    echo "rivals/average $name $cl $id cap=$cap submitted=$sub:${s:- not in sacct}"
  done
  exit 0
fi

# 0. kit
if ! remote "test -f $KIT/tools/t434/rival_store.py"; then
  (cd "$REPO" && bash tools/onion_kit/push_kit.sh --cluster fir T434C10) >&2
fi
# 1. store
if [ -z "$(jobid t434_average_store)" ]; then
  J=$(bash "$SUB" store average --average)
  echo "PENDING $J"; exit 0
fi
S=$(jobid t434_average_store)
# 2. metrics
if [ -z "$(jobid t434_average_metrics)" ]; then
  s=$(state "$S")
  if live "$s"; then echo "PENDING $S"; exit 0; fi
  case "$s" in *COMPLETED*) ;; *) echo "store job $S failed: $s (fir:$R/logs)" >&2; exit 1 ;; esac
  SC=$(cpu_h "$S")
  PROJ=$(awk -v a="$SC" -v b=$METRICS_EST 'BEGIN{printf "%.1f", a + b}')
  echo "store job $S: $SC CPU-h measured; projection with the metric phase $PROJ CPU-h (cap $CAP)" >&2
  awk -v p="$PROJ" -v c="$CAP" 'BEGIN{exit !(p <= c)}' \
    || { echo "STOP: projection $PROJ CPU-h > cap $CAP; nothing more submitted (T434_C10_CAP raises it)" >&2; exit 1; }
  J=$(bash "$SUB" metrics average)
  echo "PENDING $J"; exit 0
fi
M=$(jobid t434_average_metrics)
# 3. pull
if [ ! -s scores/average.json ]; then
  s=$(state "$M")
  if live "$s"; then echo "PENDING $M"; exit 0; fi
  remote "test -f $R/score/SCORED" || { echo "metrics job $M: $s and no SCORED (fir:$R/logs)" >&2; exit 1; }
  mkdir -p scores
  TMP=$(mktemp -d); trap 'rm -rf "$TMP"' EXIT
  rsync -a -e 'ssh -o BatchMode=yes' "$H:$R/score/scores.json" "$H:$R/fit.json" "$H:$R/store/STORE.json" "$TMP/"
  python3 -c "import json,sys; d=json.load(open(sys.argv[1])); assert d['evalset_sha256']==sys.argv[2], d['evalset_sha256']" \
    "$TMP/scores.json" "$EVSHA"
  cp "$TMP/fit.json" fit.json
  cp "$TMP/STORE.json" STORE.json
  cp "$TMP/scores.json" scores/average.json
fi
# 4. cost and manifest
if [ ! -s cost.tsv ]; then
  ALL=$(awk -F'\t' 'NR>1{printf "%s%s", s, $3; s=","}' JOBS.tsv)
  printf 'cost_cpu_h\t%s\n' "$(cpu_h "$ALL")" > cost.tsv
fi
OUTS=(scores/average.json fit.json STORE.json cost.tsv JOBS.tsv)
if ! grep -q $'\tgit$' MANIFEST.tsv 2>/dev/null; then
  { printf 'path\tbytes\tsha256\twhere\n'
    for f in "${OUTS[@]}"; do printf '%s\t%s\t%s\tgit\n' "$f" "$(wc -c < "$f" | tr -d ' ')" "$(shasum -a 256 "$f" | cut -d' ' -f1)"; done
    printf 'store\t\t\tfir:%s/store\n' "$R"
    printf 'pred\t\t\tfir:%s/pred\n' "$R"; } > MANIFEST.tsv
fi
bad=0; nrow=0
while IFS=$'\t' read -r p b h w; do
  [ "$w" = git ] || continue
  nrow=$((nrow + 1))
  [ "$(shasum -a 256 "$p" | cut -d' ' -f1)" = "$h" ] || { echo "MISMATCH $p" >&2; bad=$((bad + 1)); }
done < <(tail -n +2 MANIFEST.tsv)
echo "check: $((nrow - bad)) of $nrow outputs match MANIFEST.tsv"
[ "$bad" = 0 ]
