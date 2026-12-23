#!/bin/bash
# t434 C12: eDICE on the ICC board (plan I9), CPU only, Fir. Rebuilds this folder:
#
#   bash runall.sh            (no arguments; skips what exists; never resubmits a name in JOBS.tsv;
#                              submitters slurm/t434/rival_edice.sh and slurm/t434/rival_score.sh)
#   bash runall.sh --status   one line per JOBS.tsv job (name, id, state, last log line); exits 0
#
# Steps (each run does the next one and stops):
#   0. kit       kit T434C12 absent on Fir: push it (tools/onion_kit/push_kit.sh)
#   1. probe     job t434_edice_probe: the position panel, 1,000 training steps, one timed
#                prediction position (competitors/edice/icc/run_icc.py probe -> work/probe.json)
#   2. batch     after the probe COMPLETED, from its measured rates: predict hours
#                PH = ceil(1.3 x projected predict s / 3600) + 1; training hours
#                TH = floor((CAP - probe CPU-h - 8 PH - 16 store - 35.7 metrics) / 8);
#                new steps = floor(TH x 3600 / (1.15 x s/step)); STOP (nothing submitted) when
#                new steps < 4,000. Then t434_edice_train (to 1,000 + new steps) and
#                t434_edice_predict (afterok on the live train job).
#   3. store     after predict COMPLETED: t434_edice_store (rival_store prepare; pair files copied
#                from the Average's finished store when it exists)
#   4. metrics   after the store COMPLETED: projection = measured CPU-h + 35.7 must be <= CAP; then
#                t434_edice_metrics
#   5. pull      scores.json (-> scores/edice.json; eval-set hash checked), fit.json, STORE.json,
#                probe.json, PRED.json, panel.json (without positions)
#   6. cost.tsv  (sacct ElapsedRaw x AllocCPUS over every JOBS.tsv id), MANIFEST.tsv
# CAP: tools/t434/budget_caps.tsv row C12 (T434_C12_CAP overrides it).
# Cluster outputs: fir:/scratch/mforooz/t434/rivals/edice/{work,pred,fit.json,store,score,logs}.
# ssh exit 69/255: `hpc up fir`.
set -euo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REPO=$(cd "$HERE/../../../../.." && pwd)
cd "$HERE"
# T434_RIVAL_* (set by cruxvault/results/t434/final/rivals/runall.sh) run this driver for another
# table version: outputs and JOBS.tsv go to $REPO/$T434_RIVAL_LEDGERS/<rival>, the kit is
# $T434_RIVAL_KITDIR (never pushed), job names start with $T434_RIVAL_PREFIX.
PFX=${T434_RIVAL_PREFIX:-t434_}
[ -z "${T434_RIVAL_LEDGERS:-}" ] || { mkdir -p "$REPO/$T434_RIVAL_LEDGERS/edice"; cd "$REPO/$T434_RIVAL_LEDGERS/edice"; }
H=fir
KIT=${T434_RIVAL_KITDIR:-/project/def-maxwl/mforooz/onion_kit/T434C12}
R=${T434_RIVAL_ROOT:-/scratch/mforooz/t434/rivals}/edice
AVG_STORE=${T434_RIVAL_ROOT:-/scratch/mforooz/t434/rivals}/average/store
EVSHA=${T434_RIVAL_EVSHA:-4ece1ab354f2aa2ef488a3be16094943158b7ddcc95aafffafe45be4005ab7cb}
CAP=${T434_C12_CAP:-$(awk -F'\t' '$1=="C12"{print $3}' "$REPO/tools/t434/budget_caps.tsv")}
METRICS_EST=35.7
STORE_CAP=16
MIN_NEW_STEPS=4000
ED="$REPO/slurm/t434/rival_edice.sh"
SC="$REPO/slurm/t434/rival_score.sh"
export T434_RIVAL_KIT=T434C12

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
all_ids() { awk -F'\t' 'NR>1{printf "%s%s", s, $3; s=","}' JOBS.tsv; }
# wait_ok <name>: exit 0 (PENDING) while the job is live, exit 1 when it did not complete
wait_ok() {
  local id s; id=$(jobid "$1"); s=$(state "$id")
  if live "$s"; then echo "PENDING $1 $id"; exit 0; fi
  case "$s" in *COMPLETED*) ;; *) echo "$1 $id: ${s:-not in sacct} (fir:$R/logs)" >&2; exit 1 ;; esac
}

if [ "${1:-}" = --status ]; then
  if [ ! -s JOBS.tsv ]; then echo "rivals/edice: no job recorded"; exit 0; fi
  awk -F'\t' 'NR>1{print $1, $2, $3, $7, $8}' JOBS.tsv | while read -r name cl id cap sub; do
    s=$(ssh -o BatchMode=yes "$cl" "sacct -S 2026-12-13 -j $id -X -n -o State%20,Elapsed | tr -s ' ' | paste -sd' ' -; \
tail -n 1 $R/logs/${name}_$id.out 2>/dev/null | cut -c1-160" </dev/null 2>/dev/null | paste -sd'|' -) \
      || s="UNKNOWN (ssh to $cl failed: run 'hpc up $cl')"
    echo "rivals/edice $name $cl $id cap=$cap submitted=$sub:${s:- not in sacct}"
  done
  exit 0
fi

# 0. kit
if ! remote "test -f $KIT/competitors/edice/icc/run_icc.py"; then
  [ -z "${T434_RIVAL_KITDIR:-}" ] || { echo "STOP: $KIT has no competitors/edice/icc/run_icc.py" >&2; exit 1; }
  (cd "$REPO" && bash tools/onion_kit/push_kit.sh --cluster fir T434C12) >&2
fi
# 1. probe
if [ -z "$(jobid ${PFX}edice_probe)" ]; then
  J=$(bash "$ED" probe); echo "PENDING ${PFX}edice_probe $J"; exit 0
fi
# 2. batch
if [ -z "$(jobid ${PFX}edice_train)" ]; then
  wait_ok ${PFX}edice_probe
  [ -z "${T434_RIVAL_PANEL_ONLY:-}" ] || { echo "edice: panel built by the probe; training is on the GPU path"; exit 0; }
  P=$(remote "cat $R/work/probe.json")
  PC=$(cpu_h "$(jobid ${PFX}edice_probe)")
  read -r SPS PS PSTEP < <(python3 -c 'import json,sys; d=json.loads(sys.stdin.read()); print(d["s_per_step"], d["predict_seconds_projected"], d["step"])' <<<"$P")
  read -r PH TH NEW < <(awk -v cap="$CAP" -v pc="$PC" -v sps="$SPS" -v ps="$PS" -v st=$STORE_CAP -v me=$METRICS_EST 'BEGIN{
    ph = int(1.3 * ps / 3600 + 0.999999) + 1
    th = int((cap - pc - 8 * ph - st - me) / 8); if (th < 0) th = 0
    print ph, th, int(th * 3600 / (1.15 * sps)) }')
  echo "probe: $PC CPU-h, $SPS s/step, predict ${PS} s projected -> predict ${PH} h, train ${TH} h, $NEW new steps (cap $CAP)" >&2
  if [ "$NEW" -lt $MIN_NEW_STEPS ]; then
    echo "STOP: $NEW new training steps fit the cap $CAP (< $MIN_NEW_STEPS); nothing more submitted" >&2; exit 1
  fi
  T=$(bash "$ED" train $((PSTEP + NEW)) "$TH")
  Q=$(bash "$ED" predict "$PH" "$T")
  echo "PENDING ${PFX}edice_train $T, ${PFX}edice_predict $Q"; exit 0
fi
# 3. store
if [ -z "$(jobid ${PFX}edice_store)" ]; then
  wait_ok ${PFX}edice_predict
  PF=""
  remote "test -f $AVG_STORE/PREDICTED_0of1.json" && PF="--pairs-from $AVG_STORE"
  J=$(bash "$SC" store edice $PF); echo "PENDING ${PFX}edice_store $J"; exit 0
fi
# 4. metrics
if [ -z "$(jobid ${PFX}edice_metrics)" ]; then
  wait_ok ${PFX}edice_store
  U=$(cpu_h "$(all_ids)")
  PROJ=$(awk -v a="$U" -v b=$METRICS_EST 'BEGIN{printf "%.1f", a + b}')
  echo "measured $U CPU-h; projection with the metric phase $PROJ CPU-h (cap $CAP)" >&2
  awk -v p="$PROJ" -v c="$CAP" 'BEGIN{exit !(p <= c)}' \
    || { echo "STOP: projection $PROJ CPU-h > cap $CAP; nothing more submitted (T434_C12_CAP raises it)" >&2; exit 1; }
  J=$(bash "$SC" metrics edice); echo "PENDING ${PFX}edice_metrics $J"; exit 0
fi
# 5. pull
if [ ! -s scores/edice.json ]; then
  M=$(jobid ${PFX}edice_metrics); s=$(state "$M")
  if live "$s"; then echo "PENDING ${PFX}edice_metrics $M"; exit 0; fi
  remote "test -f $R/score/SCORED" || { echo "metrics job $M: $s and no SCORED (fir:$R/logs)" >&2; exit 1; }
  mkdir -p scores
  TMP=$(mktemp -d); trap 'rm -rf "$TMP"' EXIT
  rsync -a -e 'ssh -o BatchMode=yes' "$H:$R/score/scores.json" "$H:$R/fit.json" "$H:$R/store/STORE.json" \
    "$H:$R/work/probe.json" "$H:$R/work/panel.json" "$H:$R/pred/PRED.json" "$TMP/"
  python3 -c "import json,sys; d=json.load(open(sys.argv[1])); assert d['evalset_sha256']==sys.argv[2], d['evalset_sha256']" \
    "$TMP/scores.json" "$EVSHA"
  python3 -c "import json,sys; d=json.load(open(sys.argv[1])); d.pop('positions'); json.dump(d, open(sys.argv[2],'w'), indent=1)" \
    "$TMP/panel.json" panel.json
  cp "$TMP/fit.json" "$TMP/STORE.json" "$TMP/probe.json" "$TMP/PRED.json" .
  cp "$TMP/scores.json" scores/edice.json
fi
# 6. cost and manifest
if [ ! -s cost.tsv ]; then
  printf 'cost_cpu_h\t%s\n' "$(cpu_h "$(all_ids)")" > cost.tsv
fi
OUTS=(scores/edice.json fit.json STORE.json probe.json PRED.json panel.json cost.tsv JOBS.tsv)
if ! grep -q $'\tgit$' MANIFEST.tsv 2>/dev/null; then
  { printf 'path\tbytes\tsha256\twhere\n'
    for f in "${OUTS[@]}"; do printf '%s\t%s\t%s\tgit\n' "$f" "$(wc -c < "$f" | tr -d ' ')" "$(shasum -a 256 "$f" | cut -d' ' -f1)"; done
    printf 'store\t\t\tfir:%s/store\n' "$R"
    printf 'pred\t\t\tfir:%s/pred\n' "$R"
    printf 'work\t\t\tfir:%s/work\n' "$R"; } > MANIFEST.tsv
fi
bad=0; nrow=0
while IFS=$'\t' read -r p b h w; do
  [ "$w" = git ] || continue
  nrow=$((nrow + 1))
  [ "$(shasum -a 256 "$p" | cut -d' ' -f1)" = "$h" ] || { echo "MISMATCH $p" >&2; bad=$((bad + 1)); }
done < <(tail -n +2 MANIFEST.tsv)
echo "check: $((nrow - bad)) of $nrow outputs match MANIFEST.tsv"
[ "$bad" = 0 ]
