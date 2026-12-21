#!/bin/bash
# t434 C11g (decision D25): Avocado (60 epochs, README section 3) and eDICE (50 epochs, the paper)
# trained on one Fir MIG slice (gpu:nvidia_h100_80gb_hbm3_1g.10gb:1, AGENTS.md invariant 13) on the
# C11 / C12 position panels, then predicted, stored and scored on the ICC board as the CPU paths do.
#
#   bash runall.sh            (no arguments; Fir; skips what exists; never resubmits a name in
#                              JOBS.tsv; submitter slurm/t434/rival_gpu.sh)
#   bash runall.sh --status   one line per JOBS.tsv job (name, id, state, last log line); exits 0
#
# Per rival (avocado, edice), each step waits for the one before it:
#   0. kit       kit T434C11G absent on Fir: push it (tools/onion_kit/push_kit.sh)
#   1. probe     t434_gpu_<rival>_probe: $SMOKE steps on the slice (rate only)
#   2. train     from the probe rate: epochs = the recipe's (60 / 50) when they fit GPU_H_MAX (24)
#                GPU-h at x1.15 margin plus LOAD_H (0.5), else as many whole epochs (Avocado) or
#                steps (eDICE) as fit; walltime = that projection rounded up, at most 24 h.
#                probe.tsv records the arithmetic. Then predict (CPU, afterok on the live train).
#   3. store     after predict COMPLETED (pair files from the Average's finished store)
#   4. metrics   after the store COMPLETED
#   5. pull      scores.json -> scores/<rival>_e<epochs trained>.json (eval-set hash checked);
#                TRAINED.tsv: epochs trained, read from the train log (never from the request)
#   6. cost.tsv  CPU-h (sacct ElapsedRaw x AllocCPUS, all jobs) and GPU-h (ElapsedRaw of the GPU
#                jobs, one slice each); MANIFEST.tsv
# Cluster outputs: fir:/scratch/mforooz/t434/rivals/gpu/<rival>/. ssh exit 69/255: `hpc up fir`.
set -euo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REPO=$(cd "$HERE/../../../../.." && pwd)
cd "$HERE"
# T434_RIVAL_* (set by cruxvault/results/t434/final/rivals/runall.sh) run this driver for another
# table version: outputs and JOBS.tsv go to $REPO/$T434_RIVAL_LEDGERS/gpu, the kit is
# $T434_RIVAL_KITDIR (never pushed), job names start with $T434_RIVAL_PREFIX.
PFX=${T434_RIVAL_PREFIX:-t434_}
[ -z "${T434_RIVAL_LEDGERS:-}" ] || { mkdir -p "$REPO/$T434_RIVAL_LEDGERS/gpu"; cd "$REPO/$T434_RIVAL_LEDGERS/gpu"; }
H=fir
KIT=${T434_RIVAL_KITDIR:-/project/def-maxwl/mforooz/onion_kit/T434C11G}
G=${T434_RIVAL_ROOT:-/scratch/mforooz/t434/rivals}/gpu
AVG=${T434_RIVAL_ROOT:-/scratch/mforooz/t434/rivals}/average/store
EVSHA=${T434_RIVAL_EVSHA:-4ece1ab354f2aa2ef488a3be16094943158b7ddcc95aafffafe45be4005ab7cb}
GPU_H_MAX=24
LOAD_H=0.5
MARGIN=1.15
SUB="$REPO/slurm/t434/rival_gpu.sh"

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
secs() { remote "sacct -S 2026-12-13 -j $1 -X -n -P -o ElapsedRaw,AllocCPUS" </dev/null | awk -F'|' -v c="$2" '{s+=(c ? $1*$2 : $1)} END{printf "%.2f", s/3600}'; }
# wait_done id what: prints PENDING and returns 1 while live; dies unless COMPLETED
wait_done() {
  local s; s=$(state "$1")
  if live "$s"; then echo "PENDING $2 $1"; return 1; fi
  case "$s" in *COMPLETED*) return 0 ;; *) echo "$2 job $1 failed: $s (fir:$G/logs)" >&2; exit 1 ;; esac
}

if [ "${1:-}" = --status ]; then
  if [ ! -s JOBS.tsv ]; then echo "rivals/gpu: no job recorded"; exit 0; fi
  awk -F'\t' 'NR>1{print $1, $2, $3, $7, $8}' JOBS.tsv | while read -r name cl id cap sub; do
    s=$(ssh -o BatchMode=yes "$cl" "sacct -S 2026-12-13 -j $id -X -n -o State%20,Elapsed | tr -s ' ' | paste -sd' ' -; \
grep -v '^\s*$' $G/logs/${name}_$id.out 2>/dev/null | tail -n 1 | cut -c1-140" </dev/null 2>/dev/null | paste -sd'|' -) \
      || s="UNKNOWN (ssh to $cl failed: run 'hpc up $cl')"
    echo "rivals/gpu $name $cl $id cap=$cap submitted=$sub:${s:- not in sacct}"
  done
  exit 0
fi

# 2. the projection: rival -> "epochs_or_steps hours" (also appends probe.tsv)
project() {
  local rv=$1 p=$2 log spe rate sps unit full n hrs
  log=$(remote "cat $G/logs/${PFX}gpu_${rv}_probe_$p.out")
  if [ "$rv" = avocado ]; then
    spe=$(printf '%s\n' "$log" | sed -n 's/.*\[train\] \([0-9]*\) steps\/epoch.*/\1/p' | tail -1)
    rate=$(printf '%s\n' "$log" | sed -n 's/.*\[smoke\] [0-9]* steps in [0-9]*s = \([0-9.]*\) steps\/s.*/\1/p' | tail -1)
    [ -n "$spe" ] && [ -n "$rate" ] || { echo "probe $p: no steps/epoch or steps/s in its log" >&2; exit 1; }
    sps=$(awk -v r="$rate" 'BEGIN{printf "%.6f", 1 / r}'); full=60; unit=epochs
  else
    local js; js=$(remote "cat $G/edice/probe/gpu_probe.json")
    spe=$(printf '%s' "$js" | python3 -c 'import json,sys; print(json.load(sys.stdin)["steps_per_epoch"])')
    sps=$(printf '%s' "$js" | python3 -c 'import json,sys; print(json.load(sys.stdin)["s_per_step"])')
    full=50; unit=steps
  fi
  # whole epochs (Avocado: train.py saves only at the end of an epoch) or steps that fit
  read -r n hrs ep < <(awk -v s="$sps" -v e="$spe" -v f="$full" -v g=$GPU_H_MAX -v l=$LOAD_H -v m=$MARGIN -v u="$unit" 'BEGIN{
    eh = s * e / 3600; cap = (g - l) / m
    if (u == "epochs") { n = int(cap / eh); if (n > f) n = f; t = n * eh; ep = n }
    else { n = int(cap * 3600 / s); if (n > f * e) n = f * e; t = n * s / 3600; ep = n / e }
    h = int(t * m + l) + 1; if (h > g) h = g
    printf "%d %d %.3f\n", n, h, ep }')
  [ -f probe.tsv ] || printf 'rival\tprobe_job\tsteps_per_epoch\ts_per_step\trecipe_epochs\tepochs_planned\tunit\tamount\ttime_h\tgpu_h_max\n' > probe.tsv
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$rv" "$p" "$spe" "$sps" "$full" "$ep" "$unit" "$n" "$hrs" "$GPU_H_MAX" >> probe.tsv
  echo "probe $rv $p: $sps s/step, $spe steps/epoch -> $ep of $full epochs ($unit $n), $hrs h" >&2
  awk -v e="$ep" 'BEGIN{exit !(e > 0)}' || { echo "STOP: not one epoch of $rv fits $GPU_H_MAX GPU-h" >&2; exit 1; }
  echo "$n $hrs"
}

# 5. epochs actually trained, from the train job's log
trained() {
  local rv=$1 t=$2 log
  log=$(remote "cat $G/logs/${PFX}gpu_${rv}_train_$t.out")
  if [ "$rv" = avocado ]; then
    local spe step
    spe=$(printf '%s\n' "$log" | sed -n 's/.*\[train\] \([0-9]*\) steps\/epoch.*/\1/p' | tail -1)
    step=$(printf '%s\n' "$log" | sed -n 's/.*\[train\] final holdout MSE [0-9.]* after \([0-9]*\) steps.*/\1/p' | tail -1)
    [ -n "$spe" ] && [ -n "$step" ] || { echo "train $t: no final line (cut by the deadline?)" >&2; exit 1; }
    awk -v s="$step" -v e="$spe" 'BEGIN{printf "%s\t%s\t%.3f\n", s, e, s / e}'
  else
    printf '%s\n' "$log" | sed -n 's/.*train: \({"steps_run".*}\)$/\1/p' | tail -1 \
      | python3 -c 'import json,sys; d=json.load(sys.stdin); print("%s\t%s\t%.3f" % (d["step"], d["steps_per_epoch"], d["epochs"]))'
  fi
}

rival() {  # one rival's state machine; returns 0 when done, 1 while waiting
  local rv=$1 p t d s m
  p=$(jobid ${PFX}gpu_${rv}_probe)
  # errexit is off inside a function called from `||`: every step checks its own exit
  if [ -z "$p" ]; then p=$(bash "$SUB" probe "$rv") || exit 1; echo "PENDING probe $p"; return 1; fi
  t=$(jobid ${PFX}gpu_${rv}_train)
  if [ -z "$t" ]; then
    wait_done "$p" "$rv probe" || return 1
    local nh; nh=$(project "$rv" "$p") || exit 1
    t=$(bash "$SUB" train "$rv" $nh) || exit 1
    d=$(bash "$SUB" predict "$rv" "$t") || exit 1
    echo "PENDING train $t predict $d"; return 1
  fi
  d=$(jobid ${PFX}gpu_${rv}_predict)
  s=$(jobid ${PFX}gpu_${rv}_store)
  if [ -z "$s" ]; then
    wait_done "$d" "$rv predict" || return 1
    local pf=""; remote "test -f $AVG/PREDICTED_0of1.json" && pf="--pairs-from $AVG"
    s=$(bash "$SUB" store "$rv" $pf) || exit 1; echo "PENDING store $s"; return 1
  fi
  m=$(jobid ${PFX}gpu_${rv}_metrics)
  if [ -z "$m" ]; then
    wait_done "$s" "$rv store" || return 1
    m=$(bash "$SUB" metrics "$rv") || exit 1; echo "PENDING metrics $m"; return 1
  fi
  if ! ls scores/${rv}_e*.json >/dev/null 2>&1; then
    wait_done "$m" "$rv metrics" || return 1
    remote "test -f $G/$rv/score/SCORED" || { echo "metrics job $m: no SCORED (fir:$G/logs)" >&2; exit 1; }
    local tr ep tmp
    tr=$(trained "$rv" "$t") || exit 1; ep=$(printf '%s' "$tr" | cut -f3)
    [ -f TRAINED.tsv ] || printf 'rival\ttrain_job\tsteps\tsteps_per_epoch\tepochs_trained\trecipe_epochs\n' > TRAINED.tsv
    printf '%s\t%s\t%s\t%s\n' "$rv" "$t" "$tr" "$([ "$rv" = avocado ] && echo 60 || echo 50)" >> TRAINED.tsv
    tmp=$(mktemp -d)
    rsync -a -e 'ssh -o BatchMode=yes' "$H:$G/$rv/score/scores.json" "$H:$G/$rv/fit.json" \
      "$H:$G/$rv/store/STORE.json" "$tmp/" || exit 1
    python3 -c "import json,sys; d=json.load(open(sys.argv[1])); assert d['evalset_sha256']==sys.argv[2], d['evalset_sha256']" \
      "$tmp/scores.json" "$EVSHA" || exit 1
    mkdir -p scores "$rv"
    cp "$tmp/fit.json" "$rv/fit.json"; cp "$tmp/STORE.json" "$rv/STORE.json"
    cp "$tmp/scores.json" "scores/${rv}_e$(printf '%.0f' "$ep").json"
    rm -rf "$tmp"
  fi
  return 0
}

# 0. kit
if ! remote "test -f $KIT/competitors/edice/icc/gpu.py"; then
  [ -z "${T434_RIVAL_KITDIR:-}" ] || { echo "STOP: $KIT has no competitors/edice/icc/gpu.py" >&2; exit 1; }
  (cd "$REPO" && bash tools/onion_kit/push_kit.sh --cluster fir T434C11G) >&2
fi
done_all=1
for rv in avocado edice; do rival "$rv" || done_all=0; done
[ "$done_all" = 1 ] || exit 0

# 6. cost and manifest
if [ ! -s cost.tsv ]; then
  ALL=$(awk -F'\t' 'NR>1{printf "%s%s", s, $3; s=","}' JOBS.tsv)
  GJ=$(awk -F'\t' 'NR>1{printf "%s%s", s, $2; s=","}' GPU.tsv)
  printf 'cost_cpu_h\t%s\ncost_gpu_h_1g.10gb\t%s\n' "$(secs "$ALL" 1)" "$(secs "$GJ" 0)" > cost.tsv
fi
OUTS=(scores/*.json avocado/fit.json avocado/STORE.json edice/fit.json edice/STORE.json \
      TRAINED.tsv probe.tsv cost.tsv JOBS.tsv GPU.tsv)
if ! grep -q $'\tgit$' MANIFEST.tsv 2>/dev/null; then
  { printf 'path\tbytes\tsha256\twhere\n'
    for f in "${OUTS[@]}"; do printf '%s\t%s\t%s\tgit\n' "$f" "$(wc -c < "$f" | tr -d ' ')" "$(shasum -a 256 "$f" | cut -d' ' -f1)"; done
    for rv in avocado edice; do printf '%s\t\t\tfir:%s/%s\n' "$rv" "$G" "$rv"; done; } > MANIFEST.tsv
fi
bad=0; nrow=0
while IFS=$'\t' read -r p b h w; do
  [ "$w" = git ] || continue
  nrow=$((nrow + 1))
  [ "$(shasum -a 256 "$p" | cut -d' ' -f1)" = "$h" ] || { echo "MISMATCH $p" >&2; bad=$((bad + 1)); }
done < <(tail -n +2 MANIFEST.tsv)
echo "check: $((nrow - bad)) of $nrow outputs match MANIFEST.tsv"
[ "$bad" = 0 ]
