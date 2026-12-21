#!/bin/bash
# t434 C13: ChromImpute on the ICC board, trained on the position panel (the 256 scored regions plus
# the eval set's fit_regions, each with 400 bins of real flank; training libraries only), through
# the rival store adapter (tools/t434/rival_store.py, plan I9). Rebuilds this folder:
#
#   bash runall.sh            (no arguments; Fir; skips what exists; never resubmits a name in
#                              JOBS.tsv; submitters slurm/t434/rival_chromimpute.sh, rival_score.sh)
#   bash runall.sh --status   one line per JOBS.tsv job (name, id, state, last log line); exits 0
#
# Steps:
#   0. kit       kit T434C13 absent on Fir: push it (tools/onion_kit/push_kit.sh)
#   1. probe     job t434_chromimpute_probe: compendium, Convert and ComputeGlobalDist of every
#                mark, GenerateTrainData + Train + Apply of one target (the costliest assay);
#                writes work/probe.json
#   2. full      after the probe COMPLETED: rest = allocated CPU-h of a 16-CPU job, computed here
#                from probe.json's item seconds (`icc.py project`: 16 x sum over GenerateTrainData,
#                Train, Apply of ceil(items / 16) x item seconds x 1.3). STOP (nothing more
#                submitted) when rest + the probe's measured CPU-h + REST_EST (store 16 + metrics
#                36, the ledger caps of rival_score.sh) is above CAP (80, the brief). Else job
#                t434_chromimpute_full (16 CPUs, walltime rest / 16 x 1.5 + 2 h, ledger cap =
#                ceil(rest)), which resumes the probe's work dir.
#   2b. full2    only when full ended TIMEOUT: the same check with the measured CPU-h of probe and
#                full, then job t434_chromimpute_full2 (16 CPUs, twice full's walltime up to 24 h,
#                ledger cap ceil(rest)), which resumes the work dir. Any other failure stops.
#   3. store     after full COMPLETED: rival_score.sh store chromimpute (kit T434C13), its pair
#                files copied from the Average's finished store (--pairs-from) when there is one
#   4. metrics   after the store COMPLETED: rival_score.sh metrics chromimpute
#   5. pull      scores.json (-> scores/chromimpute.json; eval-set hash checked), fit.json,
#                STORE.json, panel.json, probe.json, PREDICT.json
#   6. cost.tsv  (sacct ElapsedRaw x AllocCPUS over every JOBS.tsv id), MANIFEST.tsv
# Env: T434_C13_CAP (default 80).
# Cluster outputs: fir:/scratch/mforooz/t434/rivals/chromimpute/{work,pred,fit.json,store,score,logs}.
# ssh exit 69/255: `hpc up fir`.
set -euo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REPO=$(cd "$HERE/../../../../.." && pwd)
cd "$HERE"
# T434_RIVAL_* (set by cruxvault/results/t434/final/rivals/runall.sh) run this driver for another
# table version: outputs and JOBS.tsv go to $REPO/$T434_RIVAL_LEDGERS/<rival>, the kit is
# $T434_RIVAL_KITDIR (never pushed), job names start with $T434_RIVAL_PREFIX.
PFX=${T434_RIVAL_PREFIX:-t434_}
[ -z "${T434_RIVAL_LEDGERS:-}" ] || { mkdir -p "$REPO/$T434_RIVAL_LEDGERS/chromimpute"; cd "$REPO/$T434_RIVAL_LEDGERS/chromimpute"; }
H=fir
KIT=${T434_RIVAL_KITDIR:-/project/def-maxwl/mforooz/onion_kit/T434C13}
R=${T434_RIVAL_ROOT:-/scratch/mforooz/t434/rivals}/chromimpute
AVG=${T434_RIVAL_ROOT:-/scratch/mforooz/t434/rivals}/average/store
EVSHA=${T434_RIVAL_EVSHA:-4ece1ab354f2aa2ef488a3be16094943158b7ddcc95aafffafe45be4005ab7cb}
CAP=${T434_C13_CAP:-80}
REST_EST=52
FULL_CPUS=16
CI="$REPO/slurm/t434/rival_chromimpute.sh"
SUB="$REPO/slurm/t434/rival_score.sh"
export T434_RIVAL_KIT=T434C13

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
need_done() {  # job id, what: exit 0 PENDING while live, exit 1 unless COMPLETED
  local s; s=$(state "$1")
  if live "$s"; then echo "PENDING $1"; exit 0; fi
  case "$s" in *COMPLETED*) ;; *) echo "$2 job $1 failed: $s (fir:$R/logs)" >&2; exit 1 ;; esac
}

if [ "${1:-}" = --status ]; then
  if [ ! -s JOBS.tsv ]; then echo "rivals/chromimpute: no job recorded"; exit 0; fi
  awk -F'\t' 'NR>1{print $1, $2, $3, $7, $8}' JOBS.tsv | while read -r name cl id cap sub; do
    s=$(ssh -o BatchMode=yes "$cl" "sacct -S 2026-12-13 -j $id -X -n -o State%20,Elapsed | tr -s ' ' | paste -sd' ' -; \
tail -n 1 $R/logs/${name}_$id.out 2>/dev/null | cut -c1-120" </dev/null 2>/dev/null | paste -sd'|' -) \
      || s="UNKNOWN (ssh to $cl failed: run 'hpc up $cl')"
    echo "rivals/chromimpute $name $cl $id cap=$cap submitted=$sub:${s:- not in sacct}"
  done
  exit 0
fi

# 0. kit
if ! remote "test -f $KIT/competitors/chromimpute/icc/icc.py"; then
  [ -z "${T434_RIVAL_KITDIR:-}" ] || { echo "STOP: $KIT has no competitors/chromimpute/icc/icc.py" >&2; exit 1; }
  (cd "$REPO" && bash tools/onion_kit/push_kit.sh --cluster fir T434C13) >&2
fi
# 1. probe
if [ -z "$(jobid ${PFX}chromimpute_probe)" ]; then
  J=$(bash "$CI" probe); echo "PENDING $J"; exit 0
fi
P=$(jobid ${PFX}chromimpute_probe)
# 2. full
if [ -z "$(jobid ${PFX}chromimpute_full)" ]; then
  need_done "$P" probe
  remote "cat $R/work/probe.json" > probe.json || { echo "probe $P: no $R/work/probe.json" >&2; exit 1; }
  REST=$(python3 "$REPO/competitors/chromimpute/icc/icc.py" project --probe-json probe.json --cpus $FULL_CPUS)
  PC=$(cpu_h "$P")
  TOT=$(awk -v a="$REST" -v b="$PC" -v c=$REST_EST 'BEGIN{printf "%.1f", a + b + c}')
  printf 'probe_job\tprobe_cpu_h\trest_cpu_h_projected\tstore_metrics_est\ttotal_cpu_h_projected\tcap\n%s\t%s\t%s\t%s\t%s\t%s\n' \
    "$P" "$PC" "$REST" "$REST_EST" "$TOT" "$CAP" > projection.tsv
  echo "probe $P: $PC CPU-h; rest $REST CPU-h projected; total $TOT (cap $CAP)" >&2
  awk -v a="$TOT" -v c="$CAP" 'BEGIN{exit !(a <= c)}' \
    || { echo "STOP: projection above the cap; nothing more submitted (projection.tsv)" >&2; exit 1; }
  HRS=$(awk -v t="$REST" -v c=$FULL_CPUS 'BEGIN{h = int(t / c * 1.5) + 2; print (h > 24 ? 24 : h)}')
  CAPF=$(awk -v t="$REST" 'BEGIN{c = int(t); if (c < t) c++; print c}')
  J=$(bash "$CI" full $FULL_CPUS "$HRS" "$CAPF"); echo "PENDING $J"; exit 0
fi
F=$(jobid ${PFX}chromimpute_full)
# 2b. full2: the resume after a TIMEOUT of full
if [ -z "$(jobid ${PFX}chromimpute_full2)" ]; then
  s=$(state "$F")
  if live "$s"; then echo "PENDING $F"; exit 0; fi
  case "$s" in
    *COMPLETED*) ;;
    *TIMEOUT*)
      REST=$(python3 "$REPO/competitors/chromimpute/icc/icc.py" project --probe-json probe.json --cpus $FULL_CPUS)
      PC=$(cpu_h "$P,$F")
      TOT=$(awk -v a="$REST" -v b="$PC" -v c=$REST_EST 'BEGIN{printf "%.1f", a + b + c}')
      printf 'full2\t%s\t%s\t%s\t%s\t%s\n' "$P,$F" "$PC" "$REST" "$TOT" "$CAP" >> projection.tsv
      echo "full $F TIMEOUT: probe+full $PC CPU-h; rest at most $REST; total $TOT (cap $CAP)" >&2
      awk -v a="$TOT" -v c="$CAP" 'BEGIN{exit !(a <= c)}' \
        || { echo "STOP: full2 projection above the cap; nothing more submitted (projection.tsv)" >&2; exit 1; }
      H1=$(awk -F'\t' -v k="${PFX}chromimpute_full" 'NR>1 && $1==k{split($6, t, ":"); print t[1]}' JOBS.tsv)
      HRS=$(awk -v h="$H1" 'BEGIN{h = 2 * h; print (h > 24 ? 24 : h)}')
      CAPF=$(awk -v t="$REST" 'BEGIN{c = int(t); if (c < t) c++; print c}')
      J=$(bash "$CI" full $FULL_CPUS "$HRS" "$CAPF" full2); echo "PENDING $J"; exit 0 ;;
    *) echo "full job $F failed: $s (fir:$R/logs)" >&2; exit 1 ;;
  esac
else
  F=$(jobid ${PFX}chromimpute_full2)
fi
# 3. store
if [ -z "$(jobid ${PFX}chromimpute_store)" ]; then
  need_done "$F" full
  PF=""; remote "test -f $AVG/PREDICTED_0of1.json" && PF="--pairs-from $AVG"
  J=$(bash "$SUB" store chromimpute $PF); echo "PENDING $J"; exit 0
fi
S=$(jobid ${PFX}chromimpute_store)
# 4. metrics
if [ -z "$(jobid ${PFX}chromimpute_metrics)" ]; then
  need_done "$S" store
  J=$(bash "$SUB" metrics chromimpute); echo "PENDING $J"; exit 0
fi
M=$(jobid ${PFX}chromimpute_metrics)
# 5. pull
if [ ! -s scores/chromimpute.json ]; then
  s=$(state "$M")
  if live "$s"; then echo "PENDING $M"; exit 0; fi
  remote "test -f $R/score/SCORED" || { echo "metrics job $M: $s and no SCORED (fir:$R/logs)" >&2; exit 1; }
  mkdir -p scores
  TMP=$(mktemp -d); trap 'rm -rf "$TMP"' EXIT
  rsync -a -e 'ssh -o BatchMode=yes' "$H:$R/score/scores.json" "$H:$R/fit.json" "$H:$R/store/STORE.json" \
    "$H:$R/work/panel.json" "$H:$R/work/probe.json" "$H:$R/pred/PREDICT.json" "$TMP/"
  python3 -c "import json,sys; d=json.load(open(sys.argv[1])); assert d['evalset_sha256']==sys.argv[2], d['evalset_sha256']" \
    "$TMP/scores.json" "$EVSHA"
  for f in fit.json STORE.json panel.json probe.json PREDICT.json; do cp "$TMP/$f" "$f"; done
  cp "$TMP/scores.json" scores/chromimpute.json
fi
# 6. cost and manifest
if [ ! -s cost.tsv ]; then
  ALL=$(awk -F'\t' 'NR>1{printf "%s%s", s, $3; s=","}' JOBS.tsv)
  printf 'cost_cpu_h\t%s\n' "$(cpu_h "$ALL")" > cost.tsv
fi
OUTS=(scores/chromimpute.json fit.json STORE.json panel.json probe.json PREDICT.json projection.tsv cost.tsv JOBS.tsv)
if ! grep -q $'\tgit$' MANIFEST.tsv 2>/dev/null; then
  { printf 'path\tbytes\tsha256\twhere\n'
    for f in "${OUTS[@]}"; do printf '%s\t%s\t%s\tgit\n' "$f" "$(wc -c < "$f" | tr -d ' ')" "$(shasum -a 256 "$f" | cut -d' ' -f1)"; done
    for d in work pred store; do printf '%s\t\t\tfir:%s/%s\n' "$d" "$R" "$d"; done; } > MANIFEST.tsv
fi
bad=0; nrow=0
while IFS=$'\t' read -r p b h w; do
  [ "$w" = git ] || continue
  nrow=$((nrow + 1))
  [ "$(shasum -a 256 "$p" | cut -d' ' -f1)" = "$h" ] || { echo "MISMATCH $p" >&2; bad=$((bad + 1)); }
done < <(tail -n +2 MANIFEST.tsv)
echo "check: $((nrow - bad)) of $nrow outputs match MANIFEST.tsv"
[ "$bad" = 0 ]
