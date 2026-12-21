#!/bin/bash
# t434 C11: Avocado on the ICC board, trained on the position panel (the 256 scored regions plus
# the eval set's fit_regions; training libraries only), through the rival store adapter
# (tools/t434/rival_store.py, plan I9). Rebuilds this folder:
#
#   bash runall.sh            (no arguments; Fir; skips what exists; never resubmits a name in
#                              JOBS.tsv; submitters slurm/t434/rival_avocado.sh, rival_score.sh)
#   bash runall.sh --status   one line per JOBS.tsv job (name, id, state, last log line); exits 0
#
# Steps:
#   0. kit       kit T434C11 absent on Fir: push it (tools/onion_kit/push_kit.sh)
#   1. probe     job t434_avocado_probe: the panel, then train.py --smoke-steps (a rate, no ckpt)
#   2. train     after the probe COMPLETED: training CPU-h = EPOCHS x steps/epoch / (steps/s) x 16
#                CPUs / 3600, from the probe log. STOP (nothing more submitted) when it is above
#                TRAIN_MAX (130, the plan) or when it plus the probe's measured CPU-h plus
#                REST_EST (predict 24 + store 16 + metrics 36) is above CAP (156,
#                tools/t434/budget_caps.tsv). Else job t434_avocado_train (32 CPUs, walltime from
#                the projection x 1.5) and job t434_avocado_predict after it.
#   3. store     after predict COMPLETED: rival_score.sh store avocado (kit T434C11), its pair files
#                copied from the Average's finished store (--pairs-from) when there is one
#   4. metrics   after the store COMPLETED: rival_score.sh metrics avocado
#   5. pull      scores.json (-> scores/avocado.json; eval-set hash checked), fit.json, STORE.json,
#                panel.json, PREDICT.json
#   6. cost.tsv  (sacct ElapsedRaw x AllocCPUS over every JOBS.tsv id), MANIFEST.tsv
# Env: T434_C11_EPOCHS (default 60, README.md section 3's joint-fit recipe), T434_C11_CAP.
# Cluster outputs: fir:/scratch/mforooz/t434/rivals/avocado/{panel,ckpt,pred,fit.json,store,score,logs}.
# ssh exit 69/255: `hpc up fir`.
set -euo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REPO=$(cd "$HERE/../../../../.." && pwd)
cd "$HERE"
# T434_RIVAL_* (set by cruxvault/results/t434/final/rivals/runall.sh) run this driver for another
# table version: outputs and JOBS.tsv go to $REPO/$T434_RIVAL_LEDGERS/<rival>, the kit is
# $T434_RIVAL_KITDIR (never pushed), job names start with $T434_RIVAL_PREFIX.
PFX=${T434_RIVAL_PREFIX:-t434_}
[ -z "${T434_RIVAL_LEDGERS:-}" ] || { mkdir -p "$REPO/$T434_RIVAL_LEDGERS/avocado"; cd "$REPO/$T434_RIVAL_LEDGERS/avocado"; }
H=fir
KIT=${T434_RIVAL_KITDIR:-/project/def-maxwl/mforooz/onion_kit/T434C11}
R=${T434_RIVAL_ROOT:-/scratch/mforooz/t434/rivals}/avocado
AVG=${T434_RIVAL_ROOT:-/scratch/mforooz/t434/rivals}/average/store
EVSHA=${T434_RIVAL_EVSHA:-4ece1ab354f2aa2ef488a3be16094943158b7ddcc95aafffafe45be4005ab7cb}
CAP=${T434_C11_CAP:-$(awk -F'\t' '$1=="C11"{print $3}' "$REPO/tools/t434/budget_caps.tsv")}
EPOCHS=${T434_C11_EPOCHS:-60}
TRAIN_MAX=130
REST_EST=76
PROBE_CPUS=16
TRAIN_CPUS=32
AV="$REPO/slurm/t434/rival_avocado.sh"
SUB="$REPO/slurm/t434/rival_score.sh"
export T434_RIVAL_KIT=T434C11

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
  if [ ! -s JOBS.tsv ]; then echo "rivals/avocado: no job recorded"; exit 0; fi
  awk -F'\t' 'NR>1{print $1, $2, $3, $7, $8}' JOBS.tsv | while read -r name cl id cap sub; do
    s=$(ssh -o BatchMode=yes "$cl" "sacct -S 2026-12-13 -j $id -X -n -o State%20,Elapsed | tr -s ' ' | paste -sd' ' -; \
tail -n 1 $R/logs/${name}_$id.out 2>/dev/null | cut -c1-120" </dev/null 2>/dev/null | paste -sd'|' -) \
      || s="UNKNOWN (ssh to $cl failed: run 'hpc up $cl')"
    echo "rivals/avocado $name $cl $id cap=$cap submitted=$sub:${s:- not in sacct}"
  done
  exit 0
fi

# 0. kit
if ! remote "test -f $KIT/competitors/avocado/icc/icc.py"; then
  [ -z "${T434_RIVAL_KITDIR:-}" ] || { echo "STOP: $KIT has no competitors/avocado/icc/icc.py" >&2; exit 1; }
  (cd "$REPO" && bash tools/onion_kit/push_kit.sh --cluster fir T434C11) >&2
fi
# 1. probe
if [ -z "$(jobid ${PFX}avocado_probe)" ]; then
  J=$(bash "$AV" probe); echo "PENDING $J"; exit 0
fi
P=$(jobid ${PFX}avocado_probe)
# 2. train + predict
if [ -z "$(jobid ${PFX}avocado_train)" ]; then
  need_done "$P" probe
  # the GPU path (../gpu) trains on this panel; with PANEL_ONLY the CPU path ends here
  [ -z "${T434_RIVAL_PANEL_ONLY:-}" ] || { echo "avocado: panel built by probe $P; training is on the GPU path"; exit 0; }
  LOG=$(remote "cat $R/logs/${PFX}avocado_probe_$P.out")
  SPE=$(printf '%s\n' "$LOG" | sed -n 's/.*\[train\] \([0-9]*\) steps\/epoch.*/\1/p' | tail -1)
  RATE=$(printf '%s\n' "$LOG" | sed -n 's/.*\[smoke\] [0-9]* steps in [0-9]*s = \([0-9.]*\) steps\/s.*/\1/p' | tail -1)
  [ -n "$SPE" ] && [ -n "$RATE" ] || { echo "probe $P: no steps/epoch or steps/s in its log" >&2; exit 1; }
  PC=$(cpu_h "$P")
  TR=$(awk -v e="$EPOCHS" -v s="$SPE" -v r="$RATE" -v c=$PROBE_CPUS 'BEGIN{printf "%.1f", e * s / r * c / 3600}')
  TOT=$(awk -v a="$TR" -v b="$PC" -v c=$REST_EST 'BEGIN{printf "%.1f", a + b + c}')
  printf 'probe_job\tsteps_per_epoch\tsteps_per_s_16cpu\tprobe_cpu_h\tepochs\ttrain_cpu_h_projected\ttotal_cpu_h_projected\ttrain_max\tcap\n%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
    "$P" "$SPE" "$RATE" "$PC" "$EPOCHS" "$TR" "$TOT" "$TRAIN_MAX" "$CAP" > probe.tsv
  echo "probe $P: $RATE steps/s on $PROBE_CPUS CPUs, $SPE steps/epoch; $EPOCHS epochs = $TR CPU-h; total $TOT (train max $TRAIN_MAX, cap $CAP)" >&2
  awk -v t="$TR" -v m=$TRAIN_MAX -v a="$TOT" -v c="$CAP" 'BEGIN{exit !(t <= m && a <= c)}' \
    || { echo "STOP: projection above the cap; nothing more submitted (probe.tsv)" >&2; exit 1; }
  HRS=$(awk -v t="$TR" -v c=$TRAIN_CPUS 'BEGIN{h = int(t / c * 1.5) + 2; print (h > 168 ? 168 : h)}')
  CAPT=$(awk -v t="$TR" 'BEGIN{printf "%.0f", t + 0.5}')
  T=$(bash "$AV" train $TRAIN_CPUS "$HRS" "$EPOCHS" "$CAPT")
  J=$(bash "$AV" predict "$T"); echo "PENDING $T $J"; exit 0
fi
D=$(jobid ${PFX}avocado_predict)
# 3. store
if [ -z "$(jobid ${PFX}avocado_store)" ]; then
  need_done "$D" predict
  PF=""; remote "test -f $AVG/PREDICTED_0of1.json" && PF="--pairs-from $AVG"
  J=$(bash "$SUB" store avocado $PF); echo "PENDING $J"; exit 0
fi
S=$(jobid ${PFX}avocado_store)
# 4. metrics
if [ -z "$(jobid ${PFX}avocado_metrics)" ]; then
  need_done "$S" store
  J=$(bash "$SUB" metrics avocado); echo "PENDING $J"; exit 0
fi
M=$(jobid ${PFX}avocado_metrics)
# 5. pull
if [ ! -s scores/avocado.json ]; then
  s=$(state "$M")
  if live "$s"; then echo "PENDING $M"; exit 0; fi
  remote "test -f $R/score/SCORED" || { echo "metrics job $M: $s and no SCORED (fir:$R/logs)" >&2; exit 1; }
  mkdir -p scores
  TMP=$(mktemp -d); trap 'rm -rf "$TMP"' EXIT
  rsync -a -e 'ssh -o BatchMode=yes' "$H:$R/score/scores.json" "$H:$R/fit.json" "$H:$R/store/STORE.json" \
    "$H:$R/panel/panel.json" "$H:$R/pred/PREDICT.json" "$TMP/"
  python3 -c "import json,sys; d=json.load(open(sys.argv[1])); assert d['evalset_sha256']==sys.argv[2], d['evalset_sha256']" \
    "$TMP/scores.json" "$EVSHA"
  for f in fit.json STORE.json panel.json PREDICT.json; do cp "$TMP/$f" "$f"; done
  cp "$TMP/scores.json" scores/avocado.json
fi
# 6. cost and manifest
if [ ! -s cost.tsv ]; then
  ALL=$(awk -F'\t' 'NR>1{printf "%s%s", s, $3; s=","}' JOBS.tsv)
  printf 'cost_cpu_h\t%s\n' "$(cpu_h "$ALL")" > cost.tsv
fi
OUTS=(scores/avocado.json fit.json STORE.json panel.json PREDICT.json probe.tsv cost.tsv JOBS.tsv)
if ! grep -q $'\tgit$' MANIFEST.tsv 2>/dev/null; then
  { printf 'path\tbytes\tsha256\twhere\n'
    for f in "${OUTS[@]}"; do printf '%s\t%s\t%s\tgit\n' "$f" "$(wc -c < "$f" | tr -d ' ')" "$(shasum -a 256 "$f" | cut -d' ' -f1)"; done
    for d in panel ckpt pred store; do printf '%s\t\t\tfir:%s/%s\n' "$d" "$R" "$d"; done; } > MANIFEST.tsv
fi
bad=0; nrow=0
while IFS=$'\t' read -r p b h w; do
  [ "$w" = git ] || continue
  nrow=$((nrow + 1))
  [ "$(shasum -a 256 "$p" | cut -d' ' -f1)" = "$h" ] || { echo "MISMATCH $p" >&2; bad=$((bad + 1)); }
done < <(tail -n +2 MANIFEST.tsv)
echo "check: $((nrow - bad)) of $nrow outputs match MANIFEST.tsv"
[ "$bad" = 0 ]
