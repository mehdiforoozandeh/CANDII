#!/bin/bash
# t434 C14, fork 13: ICC distribution arms on the ICC board (256-region confirmation set).
# Default `calibrated_nb` (Max's calibrated mixture, moment-matched to one NB per bin) against
# `shrink_mu_keep_n` (mu' = m + rho (mu - m), n kept). Tool: tools/t434/icc_dist.py. Job body:
# slurm/t434/icc_dist_job.sh; metric phase: slurm/onion_eval/score.sh, unchanged. Rule: ../RULES.md.
#
#   bash runall.sh            (no arguments; Fir only; skips what exists; never resubmits a name
#                              recorded in JOBS.tsv; prints WAIT or PENDING and exits 0 while blocked)
#   bash runall.sh --status   one line per JOBS.tsv job; exits 0
#
# Steps:
#   0. kit     T434C14 absent on Fir: push it (tools/onion_kit/push_kit.sh); never refreshed
#   1. probe   fit on the Max-head seed 0 (runs_t408 rcp_combo_w2x_unet_ext_mm), default arm's fit
#              only: its store was removed by its metric phase, so the probe measures the fit step
#              (probe.tsv; projection of this folder's caps must stay <= CAP)
#   2. base    base_mm_nd_trainonly seed 0: fit; then, once C9's prediction store of that seed is
#              complete (STORE.json and every PREDICTED_<i>of<N>.json), one write job and one
#              metric job per arm. WAIT while the store is missing.
#   3. pull    scores/<run>_seed0_<arm>.json, diag_<run>_seed0.json, fits_<run>_seed0.json (small)
#   4. report  ICC_DIST.md and ARM.tsv (icc_dist report; base seed SD from ../../icc/scores/)
#   Seeds 1 and 2 are never submitted here: ICC_DIST.md says whether I7 warrants them.
# ssh exit 69/255: the tunnel is down; run `hpc up fir`.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
REPO=$(cd ../../../../.. && pwd)
PY=${PY:-/Users/mforooz/miniforge3/envs/candii/bin/python}
H=fir
KIT=/project/def-maxwl/mforooz/onion_kit/T434C14
O=/project/def-maxwl/mforooz/ONION
R=/scratch/mforooz/t434/fork13
CAP=150
BASE_RUN=base_mm_nd_trainonly
PROBE_RUN=$O/runs_t408/rcp_combo_w2x_unet_ext_mm/seed0
RUN0=$O/runs_t434/$BASE_RUN/seed0
STORE_ROOT=/scratch/mforooz/onion/pred_store/runs_t434/$BASE_RUN/same_view/seed0
REFS=$O/eval/eic_v1_3/baselines
EXCL=fc10713,fc10715,fc30601,fc30568,fc30605,fc30564,fc30654,fc30435,fc30562,fc30355,fc30570,fc30455,fc30659,fc30565,fc30613,fc30649,fc30238
SB="--account=def-maxwl --gres=none --export=ALL --exclude=$EXCL --parsable"
ARMS=(calibrated_nb shrink_mu_keep_n)
# per-job caps (CPU-h = cpus x time limit); sum 8 + 10 + 8 + 2 + 2 x 60 = 148 <= CAP
FIT_RES="8 32000M 1:15:00 10"; PROBE_RES="8 32000M 1:00:00 8"
WRITE_RES_calibrated_nb="4 16000M 2:00:00 8"; WRITE_RES_shrink_mu_keep_n="2 8000M 1:00:00 2"
MET_RES="24 96000M 2:30:00 60"      # t408 metrics: 6420 s on 16 CPUs, MaxRSS 74 GB (job 9165867)

remote() {
  local rc=0
  ssh -o BatchMode=yes "$H" "$1" 2>/dev/null || rc=$?
  if [ "$rc" = 69 ] || [ "$rc" = 255 ]; then
    echo "ssh $H exited $rc: the tunnel is down. Run 'hpc up $H', then rerun." >&2; exit "$rc"
  fi
  return "$rc"
}
jobid() { [ -f JOBS.tsv ] && awk -F'\t' -v k="$1" 'NR>1 && $1==k{print $3}' JOBS.tsv | tail -1 || true; }
state() { remote "sacct -S 2026-12-13 -j $1 -X -n -o State%20 | head -1" </dev/null | tr -d ' ' || true; }
live() { case "$1" in PENDING|RUNNING|REQUEUED|CONFIGURING|COMPLETING|"") return 0 ;; esac; return 1; }
gate() { (cd "$REPO" && PYTHONPATH="$REPO/src:$REPO" "$PY" -m tools.t434.budget gate --add "$1") >&2; }
record() {  # name job_id cpus time cap
  [ -f JOBS.tsv ] || printf 'name\tcluster\tjob_id\tarray\tcpus\ttime_limit\tcpu_h_cap\tsubmitted_utc\n' > JOBS.tsv
  printf '%s\tfir\t%s\t-\t%s\t%s\t%s\t%s\n' "$1" "$2" "$3" "$4" "$5" "$(date -u +%Y-%m-%dT%H:%M:%SZ)" >> JOBS.tsv
}
submit() {  # name "cpus mem time cap" dep envs script args...
  local name=$1 res=$2 dep=$3 envs=$4; shift 4
  local cpus mem tl cap; read -r cpus mem tl cap <<< "$res"
  if [ -n "$(jobid "$name")" ]; then echo "refused: $name is already in JOBS.tsv" >&2; exit 1; fi
  gate "$cap" || { echo "budget gate refused $name (+$cap CPU-h)" >&2; exit 1; }
  local d=""; [ -n "$dep" ] && d="--dependency=afterok:$dep --kill-on-invalid-dep=yes"
  local j
  j=$(remote "mkdir -p $R/logs && ${envs:+export $envs &&} sbatch $SB --job-name=$name \
      --cpus-per-task=$cpus --mem=$mem --time=$tl $d --output=$R/logs/%x_%j.out $*")
  j=${j%%;*}
  [[ "$j" =~ ^[0-9]+$ ]] || { echo "sbatch gave no job id for $name: $j" >&2; exit 1; }
  record "$name" "$j" "$cpus" "$tl" "$cap"
  echo "$j"
}

if [ "${1:-}" = --status ]; then
  if [ ! -s JOBS.tsv ]; then echo "fork13: no job recorded"; exit 0; fi
  tail -n +2 JOBS.tsv | while IFS=$'\t' read -r name cl id _a _c _t _cap sub; do
    s=$(ssh -o BatchMode=yes "$cl" "sacct -S 2026-12-13 -j $id -X -n -o State%20 | tr -s ' ' | paste -sd' ' -" </dev/null 2>/dev/null) \
      || s="UNKNOWN (ssh to $cl failed: run 'hpc up $cl')"
    echo "fork13 $name $cl $id submitted=$sub: ${s:-not in sacct}"
  done
  exit 0
fi

# 0. kit
if ! remote "test -f $KIT/tools/t434/icc_dist.py"; then
  (cd "$REPO" && bash tools/onion_kit/push_kit.sh --cluster fir T434C14) >&2
fi
JOB="$KIT/slurm/t434/icc_dist_job.sh"
# 1. probe
if [ -z "$(jobid t434_icc_fit_probe)" ]; then
  P=$(submit t434_icc_fit_probe "$PROBE_RES" "" "" "$JOB" fit "$KIT" "$PROBE_RUN" "$R/maxhead_s0")
  echo "PENDING $P"; exit 0
fi
P=$(jobid t434_icc_fit_probe)
if [ ! -s probe.tsv ]; then
  s=$(state "$P")
  if live "$s"; then echo "PENDING $P (probe)"; exit 0; fi
  [ "$s" = COMPLETED ] || { echo "probe $P $s; see fir:$R/logs" >&2; exit 1; }
  remote "sacct -j $P -n -P -o JobID,ElapsedRaw,AllocCPUS,MaxRSS" | awk -F'|' -v id="$P" '
    $1 == id {e = $2; c = $3} $1 == id".batch" {m = $4}
    END {printf "job\telapsed_s\tcpus\tcpu_h\tmax_rss\n%s\t%d\t%d\t%.3f\t%s\n", id, e, c, e * c / 3600, m}' > probe.tsv
  remote "python3 -c \"import json;d=json.load(open('$R/maxhead_s0/fits.json'));print(json.dumps({k:d[k] for k in ('rho','in_sample_pit_deviation','seconds','n_bins_per_track','region_seed','evalset_sha256')},indent=1))\"" > fits_maxhead_seed0.json
fi
PCH=$(awk -F'\t' 'NR==2{print $4}' probe.tsv)
awk -v p="$PCH" 'BEGIN{exit !(p <= 10)}' \
  || { echo "STOP: probe fit $PCH CPU-h > fit cap 10; nothing more submitted" >&2; exit 1; }
# 2. base seed 0: fit
F=$(jobid t434_icc_fit_base_s0)
if [ -z "$F" ]; then
  remote "test -f $RUN0/DONE" || { echo "WAIT $RUN0/DONE (C7)"; exit 0; }
  F=$(submit t434_icc_fit_base_s0 "$FIT_RES" "" "" "$JOB" fit "$KIT" "$RUN0" "$R/base_s0")
fi
# the member store: C9's store of seed 0, complete
MEMBER=""
for d in "$STORE_ROOT/p256_sv" "$STORE_ROOT"; do
  if remote "test -f $d/STORE.json && python3 -c \"import json,os,sys;n=json.load(open('$d/STORE.json'))['n_shards'];sys.exit(0 if all(os.path.isfile('$d/PREDICTED_%dof%d.json'%(i,n)) for i in range(n)) else 1)\""; then
    MEMBER=$d; break
  fi
done
if [ -z "$MEMBER" ] && [ -z "$(jobid t434_icc_write_base_s0_calibrated_nb)" ]; then
  echo "WAIT C9's complete store $STORE_ROOT[/p256_sv] (fit job $F)"; exit 0
fi
FS=$(state "$F")
FDEP=""; live "$FS" && FDEP=$F
[ -n "$FDEP" ] || [ "$FS" = COMPLETED ] || { echo "fit $F $FS; see fir:$R/logs" >&2; exit 1; }
IDS=()
for arm in "${ARMS[@]}"; do
  W=$(jobid "t434_icc_write_base_s0_$arm")
  if [ -z "$W" ]; then
    res_var="WRITE_RES_$arm"; extra=""
    [ "$arm" = calibrated_nb ] && extra="$R/base_s0/diag.json"
    W=$(submit "t434_icc_write_base_s0_$arm" "${!res_var}" "$FDEP" "" "$JOB" write "$KIT" "$RUN0" \
        "$MEMBER" "$R/base_s0/fits.json" "$arm" "$R/base_s0/stores/$arm" $extra)
  fi
  Mj=$(jobid "t434_icc_metrics_base_s0_$arm")
  if [ -z "$Mj" ]; then
    WS=$(state "$W"); WDEP=""; live "$WS" && WDEP=$W
    [ -n "$WDEP" ] || [ "$WS" = COMPLETED ] || { echo "write $W $WS; see fir:$R/logs" >&2; exit 1; }
    Mj=$(submit "t434_icc_metrics_base_s0_$arm" "$MET_RES" "$WDEP" \
        "ONION_SCORE_PHASE=metrics ONION_PRED_STORE=$R/base_s0/stores/$arm ONION_REFS_FROM=$REFS ONION_SCORE_WORKERS=16" \
        "$KIT/slurm/onion_eval/score.sh" "$KIT" "$O/eval/eic_v1_3/evalset.json" \
        "$R/base_s0/scores/$arm" run "$RUN0")
  fi
  IDS+=("$Mj")
done
# 3. pull
mkdir -p scores
n=0
for arm in "${ARMS[@]}"; do
  f=scores/${BASE_RUN}_seed0_$arm.json
  [ -s "$f" ] || rsync -a -e 'ssh -o BatchMode=yes' "$H:$R/base_s0/scores/$arm/scores.json" "$f" 2>/dev/null || true
  if [ -s "$f" ]; then n=$((n + 1)); fi
done
[ -s diag_${BASE_RUN}_seed0.json ] || rsync -a -e 'ssh -o BatchMode=yes' "$H:$R/base_s0/diag.json" diag_${BASE_RUN}_seed0.json 2>/dev/null || true
[ -s fits_${BASE_RUN}_seed0.json ] || remote "test -f $R/base_s0/fits.json && python3 -c \"import json;d=json.load(open('$R/base_s0/fits.json'));print(json.dumps({k:d[k] for k in ('rho','in_sample_pit_deviation','seconds','n_bins_per_track','region_seed','evalset_sha256')},indent=1))\"" > fits_${BASE_RUN}_seed0.json 2>/dev/null || rm -f fits_${BASE_RUN}_seed0.json
if [ "$n" -lt 2 ]; then echo "PENDING ${IDS[*]} ($n of 2 arm scores)"; exit 0; fi
# 4. report
HERE=$PWD
BASES=()
for f in "$HERE"/../../icc/scores/${BASE_RUN}_seed*.json; do if [ -f "$f" ]; then BASES+=("$f"); fi; done
(cd "$REPO" && PYTHONPATH="$REPO/src:$REPO" "$PY" -m tools.t434.icc_dist report \
  --scores "$HERE"/scores/${BASE_RUN}_seed0_*.json --base ${BASES[@]+"${BASES[@]}"} --out "$HERE")
echo "fork13: ICC_DIST.md, ARM.tsv written"
