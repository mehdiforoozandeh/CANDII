#!/bin/bash
# t434 C21: score the fork 5 enrichment-strength arm against the default, on validation (pilot
# chromosomes chr1, chr8, chr21) and on the ICC board (256-region confirmation set, same-view pass).
# The arm is the trained model of ../fork5_strength/ (tools/minicandi/strength_input.py over
# tools/minicandi/mm_head.py). This folder trains nothing. Rule: ../RULES.md (plan interface I7).
# Decisions and their reasons: DECISIONS.md. Nothing here touches the blind split (D7).
#
#   bash runall.sh            (no arguments; Fir only; skips what exists; never resubmits a name
#                              already in JOBS.tsv; advances every step it can, prints PENDING or
#                              WAIT for the rest and exits 0)
#   bash runall.sh --status   the step reached, then one line per JOBS.tsv job; exits 0
#
# Steps:
#   0. kit      T434C21 absent on Fir: push it (tools/onion_kit/push_kit.sh); never refreshed, so
#               after an edit to strength_arms_job.sh run `bash tools/onion_kit/push_kit.sh
#               --cluster fir T434C21` by hand. Every run copies the kit's .kit_stamp (its commit
#               sha) to kit_stamp.txt, which MANIFEST.tsv hashes, so the body that ran is named.
#   1. probes   core task 0 of strength_trainonly seed 0 (slurm/t434/submit_core.sh, TASKS=0), ICC
#               shard 0 of 8 of the same seed, and a 25-minute check of that shard's log.
#   2. cores    once the core probe is COMPLETED: probe.tsv and plan.tsv from sacct; the array time
#               limit is 1.2 x the measured elapsed plus 300 s, clamped so that the worst case fits
#               the core slice; then the own-strength array of seeds 0, 1, 2, its two core-mean jobs
#               and its progress check; then the assay-median run directory on Fir (DECISIONS.md D1)
#               and its seed-0 array.
#   3. icc      once the ICC probe is COMPLETED: the 14 remaining shards of a 16-way split and the
#               metrics job. predict.sh assigns request j to shard `j mod N`, so shard 0 of 8 is
#               exactly shards 0 and 8 of 16 (DECISIONS.md D8); the probe therefore covers 2 of the
#               16 and no work is repeated. A recorded shard that is neither live nor COMPLETED
#               stops the run, so the metrics job never scores a store built from the survivors.
#   4. grid     once a run's cores are finished: a scoring probe (task 0), then the batch of the
#               rest (strength_arms_job.sh, tools.t434.arms score), own run with seeds 0,1,2 and
#               the median run with seed 0; the median run first gets its one-member core mean (D4).
#   5. pull     grid_own/, grid_median/ (< 100 kB a file) and scores/strength_trainonly_seed0.json
#   6. report   report.py: pt_*.tsv, ARM.tsv, FORK5S.md, ICC_STRENGTH.md; then cost.tsv and
#               MANIFEST.tsv once no job lives, and the MANIFEST check.
#
# Budget. Cap 700 CPU-h, the C21 row of tools/t434/budget_caps.tsv. Every gate request is the honest
# worst case, tasks x CPUs x the job's own time limit, never the expected cost (longrun decision D37,
# 2026-12-15). Time limits are tightened until that worst case fits, and a step stops rather than
# shrink a limit below 1.15 x its measurement. The slices, and the arithmetic behind each:
#   sunk      52   core probe 1 x 2 x 1:30 = 3; ICC probe 8 x 6:00 = 48; log check 1 x 0:40 = 0.67
#   cores    246   4 arrays x 43 x 2 x TL + 2 means x 2 x 1:00 + 2 checks x 1 x 0:40; TL <= 2511 s
#   icc      359   14 shards x 8 x TL + metrics 20 x 1:49:29 = 36.5; shard TL <= 10350 s
#   grid      38   2 probes x 2 x 0:45 + 2 batches x 42 x 2 x TL + 2 checks + 1 mean; TL <= 643 s
# 52 + 246 + 359 + 38 = 695 of 700.
# ssh exit 69 or 255: the tunnel is down; run `hpc up fir`, then rerun.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
HERE=$PWD
REPO=$(cd ../../../../.. && pwd)
PY=${PY:-/Users/mforooz/miniforge3/envs/candii/bin/python}
H=fir
KITID=T434C21
KIT=/project/def-maxwl/mforooz/onion_kit/$KITID
O=/project/def-maxwl/mforooz/ONION
W=/scratch/mforooz/t434/fork5_strength_scores
STORE=/scratch/mforooz/t434/cores
EV13=$O/eval/eic_v1_3/evalset.json
EV_SHA=4ece1ab354f2aa2ef488a3be16094943158b7ddcc95aafffafe45be4005ab7cb
REFS=$O/eval/eic_v1_3/baselines
CAP=700
CORES_SLICE=246
ICC_SLICE=359
GRID_SLICE=38
MET_TIME=1:49:29; MET_CPUS=20; CAP_METRICS=37   # 20 x 1.8247 h = 36.5, rounded up
N_SHARD=16; ICC_SHARDS=(1 2 3 4 5 6 7 9 10 11 12 13 14 15)   # 0 and 8 are the probe's two halves
OWN_RUN=strength_trainonly
MED_RUN=strength_trainonly_median
CHROMS=chr1,chr8,chr21
EXCL=fc10713,fc10715,fc30601,fc30568,fc30605,fc30564,fc30654,fc30435,fc30562,fc30355,fc30570,fc30455,fc30659,fc30565,fc30613,fc30649,fc30238
SB="--account=def-maxwl --gres=none --export=ALL --exclude=$EXCL --parsable"
NT=$(($(wc -l < targets.tsv) - 1))
ISTORE=/scratch/mforooz/onion/pred_store/runs_t434/$OWN_RUN/same_view/seed0
ISUB=$O/runs_t434/$OWN_RUN/seed0/p256_sv
IPROBE=t434_c21_icc_s0_p0
JB=$KIT/cruxvault/results/t434/arms/fork5_strength_scores/strength_arms_job.sh

remote() {
  local rc=0
  ssh -o BatchMode=yes "$H" "$1" </dev/null 2>/dev/null || rc=$?
  if [ "$rc" = 69 ] || [ "$rc" = 255 ]; then
    echo "ssh $H exited $rc: the tunnel is down. Run 'hpc up $H', then rerun." >&2; exit "$rc"
  fi
  return "$rc"
}
jobid() { [ -f JOBS.tsv ] && awk -F'\t' -v k="$1" 'NR>1 && $1==k{print $3}' JOBS.tsv | tail -1 || true; }
states() { [ -n "$1" ] || { echo ""; return; }
  { remote "squeue -h -j $1 -o %T" || true; remote "sacct -S 2026-12-14 -j $1 -X -n -o State%20" || true; } | tr -s ' \n' ' '; }
live() { case "$1" in *PENDING*|*RUNNING*|*REQUEUED*|*CONFIGURING*|*COMPLETING*|*SUSPENDED*) return 0 ;; esac; return 1; }
hms() { awk -v s="$1" 'BEGIN{printf "%d:%02d:%02d", s/3600, (s%3600)/60, s%60}'; }
spent() { [ -f JOBS.tsv ] && awk -F'\t' 'NR>1{s += $7} END{printf "%.1f", s + 0}' JOBS.tsv || echo 0; }
# the folder's own hard stop, beside the global `budget gate`
guard() {  # guard <worst case cpu-h> <what>
  awk -v s="$(spent)" -v a="$1" -v c=$CAP 'BEGIN{exit !(s + a <= c)}' \
    || { echo "STOP: $2 (+$1 CPU-h worst case) would take this folder to $(awk -v s="$(spent)" -v a="$1" 'BEGIN{printf "%.1f", s + a}') CPU-h, above the C21 cap of $CAP; nothing submitted. Raise the C21 row of tools/t434/budget_caps.tsv or drop a step." >&2; exit 1; }
}
record() {  # name job_id array cpus time cap
  [ -f JOBS.tsv ] || printf 'name\tcluster\tjob_id\tarray\tcpus\ttime_limit\tcpu_h_cap\tsubmitted_utc\n' > JOBS.tsv
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$1" "$H" "$2" "$3" "$4" "$5" "$6" "$(date -u +%Y-%m-%dT%H:%M:%SZ)" >> JOBS.tsv
}
# submit a job of this folder (the grid and ICC jobs). submit_core.sh submits the core jobs itself;
# its own reservations are already worst cases (a mean is 2 x 1:00 = 2, a check 1 x 0:40 = 0.67).
submit() {  # name array cpus mem time cap envs "extra sbatch args" -- command...
  local name=$1 arr=$2 cpus=$3 mem=$4 tl=$5 cap=$6 envs=$7 extra=$8; shift 8
  [ -z "$(jobid "$name")" ] || { echo "refused: $name is already in JOBS.tsv" >&2; exit 1; }
  guard "$cap" "$name"
  (cd "$REPO" && PYTHONPATH="$REPO/src:$REPO" "$PY" -m tools.t434.budget gate --add "$cap") >&2 \
    || { echo "budget gate refused $name (+$cap CPU-h); nothing more submitted" >&2; exit 1; }
  local a="" out="$W/logs/%x_%j.out"
  if [ "$arr" != - ]; then a="--array=$arr"; out="$W/logs/%x_%A_%a.out"; fi
  local j
  j=$(remote "mkdir -p $W/logs && ${envs:+export $envs && }sbatch $SB --job-name=$name $a \
      --cpus-per-task=$cpus --mem=$mem --time=$tl $extra --output=$out $*")
  j=${j%%;*}
  [[ "$j" =~ ^[0-9]+$ ]] || { echo "sbatch gave no job id for $name: $j" >&2; exit 1; }
  record "$name" "$j" "$arr" "$cpus" "$tl" "$cap"
  echo "$name $j" >&2
}
core() {  # core <run> <seeds> <suffix> <worst case per seed> <time> [extra env assignments]
  local run=$1 seeds=$2 sfx=$3 cap=$4 tl=$5; shift 5
  local n; n=$(echo "$seeds" | tr ',' '\n' | wc -l | tr -d ' ')
  local extra=6; [ "$n" = 1 ] && extra=1       # 2 means + 1 check, or 1 check alone
  guard "$((cap * n + extra))" "core $run $seeds"
  (cd "$REPO" && env KIT=$KITID STORE=$STORE CPUS=2 MEM=8000M TIME="$tl" THROTTLE=12 \
     CAP_PER_SEED="$cap" NAME_SUFFIX="$sfx" "$@" \
     bash slurm/t434/submit_core.sh "$run" "$seeds" val "$CHROMS" fir \
       arms/fork5_strength_scores) >&2
}
# the step reached: 0 nothing, 1 kit and probes, 2 core probe measured, 3 cores submitted,
# 4 ICC submitted, 5 grids submitted, 6 report written, 7 cost and manifest written
step_now() {
  local s=0
  if [ -f JOBS.tsv ]; then s=1; fi
  if [ -s probe.tsv ]; then s=2; fi
  if [ -n "$(jobid t434_core_${MED_RUN}_s0_val_med)" ]; then s=3; fi
  if [ -n "$(jobid t434_c21_icc_s0_metrics)" ]; then s=4; fi
  if [ -n "$(jobid t434_c21_grid_median_batch)" ]; then s=5; fi
  if [ -s ARM.tsv ]; then s=6; fi
  if [ -s MANIFEST.tsv ]; then s=7; fi
  echo "$s"
}

if [ "${1:-}" = --status ]; then
  echo "fork5_strength_scores: step $(step_now) of 7 reached ($(spent) of $CAP CPU-h reserved)"
  if [ ! -s JOBS.tsv ]; then echo "fork5_strength_scores: no job recorded"; exit 0; fi
  tail -n +2 JOBS.tsv | while IFS=$'\t' read -r name cl id arr _c _t cap sub; do
    st=$(ssh -o BatchMode=yes "$cl" "sacct -S 2026-12-14 -j $id -X -n -o State%20 | sort | uniq -c | tr -s ' ' | paste -sd' ' -" </dev/null 2>/dev/null) \
      || st="UNKNOWN (ssh to $cl failed: run 'hpc up $cl')"
    echo "fork5_strength_scores $name $cl $id array=$arr cap=$cap submitted=$sub: ${st:-not in sacct yet}"
  done
  exit 0
elif [ -n "${1:-}" ]; then
  echo "usage: runall.sh [--status]" >&2; exit 2
fi

BLOCKED=()

# 0. kit, and the stamp that names the body that ran
if ! remote "test -f $KIT/tools/minicandi/strength_input.py && test -d $KIT/tools/onion_eval"; then
  (cd "$REPO" && bash tools/onion_kit/push_kit.sh --cluster fir $KITID) >&2
fi
remote "cat $KIT/.kit_stamp" > kit_stamp.txt
[ -s kit_stamp.txt ] || { echo "fir:$KIT/.kit_stamp is empty; re-push the kit" >&2; exit 1; }
remote "mkdir -p $W/logs" >/dev/null
got=$(remote "sha256sum $EV13" | awk '{print $1}')
[ "$got" = "$EV_SHA" ] || { echo "eval set $EV13 has sha256 $got, want $EV_SHA" >&2; exit 1; }
remote "test -f $O/runs_t434/$OWN_RUN/seed0/DONE" \
  || { echo "$O/runs_t434/$OWN_RUN/seed0/DONE is missing (C19 training)" >&2; exit 1; }

# 1. probes: one core task and one ICC shard, both at real scale
PNAME=t434_core_${OWN_RUN}_s0_val_probe
if [ -z "$(jobid $PNAME)" ]; then
  core "$OWN_RUN" 0 probe 3 1:30:00 TASKS=0 NO_MEAN=1 NO_PROGRESS=1
fi
if [ -z "$(jobid $IPROBE)" ]; then
  remote "mkdir -p $ISUB" >/dev/null
  submit $IPROBE - 8 32000M 6:00:00 48 "ONION_SHARD=0/8" "" \
    "$KIT/slurm/onion_eval/predict.sh" "$KIT" "$O/runs_t434/$OWN_RUN/seed0" "$EV13" "$ISTORE"
fi
# the cheap first-30-minute check of the ICC probe shard (its log has no countable line)
if [ -z "$(jobid t434_c21_iccprogress_probe)" ]; then
  IP=$(jobid $IPROBE)
  submit t434_c21_iccprogress_probe - 1 1000M 0:40:00 1 "" "--dependency=after:$IP" \
    "$JB" tail "$ISUB/predict_0of8_$IP.out"
fi

# 2. cores
PID=$(jobid $PNAME)
if [ ! -s probe.tsv ]; then
  PS=$(states "$PID")
  if live "$PS"; then BLOCKED+=("PENDING $PID (core probe)"); else
    { printf 'job\tstate\telapsed_s\tcpus\tcpu_h\tmax_rss\n'
      remote "sacct -j $PID -n -P -o JobID,State,ElapsedRaw,AllocCPUS,MaxRSS" | awk -F'|' -v id="$PID" '
        $1 == id"_0" {st = $2; e = $3; a = $4} $1 == id"_0.batch" {m = $5}
        END {printf "%s_0\t%s\t%d\t%d\t%.3f\t%s\n", id, st, e, a, e * a / 3600, m}'; } > probe.tsv
    case "$(awk -F'\t' 'NR==2{print $2}' probe.tsv)" in
      COMPLETED*) ;;
      *) rm -f probe.tsv; echo "core probe $PID did not complete (fir:$W/logs); nothing more submitted" >&2; exit 1 ;;
    esac
  fi
fi
if [ -s probe.tsv ] && [ -z "$(jobid t434_core_${OWN_RUN}_s0_val_own)" ]; then
  read -r PE PCH <<< "$(awk -F'\t' 'NR==2{print $3, $5}' probe.tsv)"
  # The array's time limit is 1.2 x the measurement plus 300 s, clamped so that 4 arrays of NT tasks
  # on 2 CPUs, plus 2 means and 2 checks, stay inside the core slice. The gate request below is that
  # worst case, NT x 2 x the limit, not NT x the probe's measured CPU-h.
  TLMAX=$(awk -v sl=$CORES_SLICE -v n="$NT" 'BEGIN{printf "%d", (sl - 6) / 4 * 3600 / (n * 2)}')
  TLS=$(awk -v e="$PE" -v m="$TLMAX" 'BEGIN{t = 1.2 * e + 300; if (t > m) t = m; printf "%d", t}')
  PERSEED=$(awk -v n="$NT" -v t="$TLS" 'BEGIN{printf "%d", n * 2 * t / 3600 + 0.999}')
  { printf 'probe_cpu_h\t%s\nprobe_elapsed_s\t%s\ntargets\t%s\n' "$PCH" "$PE" "$NT"
    printf 'array_time_limit_s\t%s\nworst_case_per_seed_cpu_h\t%s\ncore_arrays\t4\n' "$TLS" "$PERSEED"
    printf 'core_slice_cpu_h\t%s\nworst_case_cores_cpu_h\t%s\n' "$CORES_SLICE" \
      "$(awk -v p="$PERSEED" 'BEGIN{printf "%.1f", 4 * p + 6}')"; } > plan.tsv
  awk -v t="$TLS" -v e="$PE" 'BEGIN{exit !(t >= 1.15 * e)}' \
    || { echo "STOP: the core slice of $CORES_SLICE CPU-h allows a time limit of only $TLS s against a measured $PE s, below the 1.15 safety factor; nothing more submitted. Raise the C21 row of tools/t434/budget_caps.tsv or drop a core array." >&2; exit 1; }
  core "$OWN_RUN" 0,1,2 own "$PERSEED" "$(hms "$TLS")"
fi
# the assay-median run directory, then its seed-0 array (DECISIONS.md D1)
if [ -s plan.tsv ] && [ -z "$(jobid t434_core_${MED_RUN}_s0_val_med)" ]; then
  if ! remote "test -f $O/runs_t434/$MED_RUN/seed0/run.json"; then
    SRC=$O/runs_t434/$OWN_RUN/seed0; DST=$O/runs_t434/$MED_RUN/seed0
    TMP=$(mktemp -d)
    rsync -q -e 'ssh -o BatchMode=yes' "$H:$SRC/run.json" "$TMP/run.json"
    "$PY" - "$TMP/run.json" <<'EOF'
import json, sys
p = sys.argv[1]
d = json.load(open(p))
assert d["config"]["strength_mode"] == "own", d["config"]["strength_mode"]
d["config"]["strength_mode"] = "assay_median"
d["c21_note"] = ("copy of strength_trainonly/seed0 with strength_mode = assay_median; same ckpt.pt; "
                 "written by cruxvault/results/t434/arms/fork5_strength_scores/runall.sh")
json.dump(d, open(p, "w"), indent=1)
EOF
    remote "mkdir -p $DST && cp -n $SRC/ckpt.pt $SRC/DONE $DST/" >/dev/null
    rsync -q -e 'ssh -o BatchMode=yes' "$TMP/run.json" "$H:$DST/run.json"
    rm -rf "$TMP"
    echo "wrote fir:$DST (assay_median mode, same checkpoint)" >&2
  fi
  PERSEED=$(awk -F'\t' '$1=="worst_case_per_seed_cpu_h"{print $2}' plan.tsv)
  T=$(awk -F'\t' -v k="t434_core_${OWN_RUN}_s0_val_own" 'NR>1 && $1==k{print $6}' JOBS.tsv)
  core "$MED_RUN" 0 med "$PERSEED" "$T" NO_MEAN=1
fi

# 3. ICC: the 14 remaining shards of the 16-way split, then the metrics job
if [ -n "$(jobid $IPROBE)" ] && [ -z "$(jobid t434_c21_icc_s0_metrics)" ]; then
  IJ=$(jobid $IPROBE)
  IS=$(states "$IJ")
  if live "$IS"; then BLOCKED+=("PENDING $IJ (ICC probe shard)"); else
    case "$IS" in *COMPLETED*) ;;
      *) echo "ICC probe shard $IJ ended $IS; see fir:$ISUB. It covers shards 0 and 8 of 16, so a retry is two more names (t434_c21_icc_s0_q0 and _q8) at the shard reservation, about 46 CPU-h above the ICC slice; nothing more submitted." >&2; exit 1 ;; esac
    # one 16-way shard from the probe, which holds two of them
    IE=$(remote "sacct -j $IJ -n -P -o JobID,ElapsedRaw" | awk -F'|' -v id="$IJ" '$1 == id{print $2}')
    STLMAX=$(awk -v sl=$ICC_SLICE -v m=$CAP_METRICS -v n=${#ICC_SHARDS[@]} 'BEGIN{printf "%d", (sl - m) / n * 3600 / 8}')
    STL=$(awk -v e="$IE" -v m="$STLMAX" 'BEGIN{t = 1.2 * e / 2 + 600; if (t > m) t = m; printf "%d", t}')
    awk -v t="$STL" -v e="$IE" 'BEGIN{exit !(t >= 1.15 * e / 2)}' \
      || { echo "STOP: the ICC slice of $ICC_SLICE CPU-h allows a shard limit of only $STL s against a measured half-shard of $((IE / 2)) s, below the 1.15 safety factor; nothing more submitted." >&2; exit 1; }
    SCAP=$(awk -v t="$STL" 'BEGIN{printf "%d", 8 * t / 3600 + 0.999}')
    printf 'probe_elapsed_s\t%s\nhalf_shard_s\t%s\nshard_time_limit_s\t%s\nworst_case_per_shard_cpu_h\t%s\nshards\t%s\n' \
      "$IE" "$((IE / 2))" "$STL" "$SCAP" "${#ICC_SHARDS[@]}" > icc_plan.tsv
    DEP=""
    for i in "${ICC_SHARDS[@]}"; do
      [ -n "$(jobid t434_c21_icc_s0_q$i)" ] || submit t434_c21_icc_s0_q$i - 8 32000M "$(hms "$STL")" \
        "$SCAP" "ONION_SHARD=$i/$N_SHARD" "" "$KIT/slurm/onion_eval/predict.sh" "$KIT" \
        "$O/runs_t434/$OWN_RUN/seed0" "$EV13" "$ISTORE"
      j=$(jobid t434_c21_icc_s0_q$i); js=$(states "$j")
      if live "$js"; then DEP="$DEP:$j"
      else case "$js" in *COMPLETED*) ;;
        *) echo "ICC shard $i ($j) is $js. The metrics job would be launched on the surviving shards, so it is not submitted. Fix the shard and record its retry under a new name." >&2; exit 1 ;; esac
      fi
    done
    submit t434_c21_icc_s0_metrics - $MET_CPUS 80000M $MET_TIME $CAP_METRICS \
      "ONION_SCORE_PHASE=metrics ONION_PRED_STORE=$ISTORE ONION_REFS_FROM=$REFS ONION_SCORE_WORKERS=16 ONION_KEEP_PRED_STORE=1" \
      "${DEP:+--dependency=afterok${DEP} --kill-on-invalid-dep=yes}" \
      "$KIT/slurm/onion_eval/score.sh" "$KIT" "$EV13" "$ISUB" run "$O/runs_t434/$OWN_RUN/seed0"
  fi
fi

# 4. grid scoring, per run, once that run's cores are finished
rsync -q -e 'ssh -o BatchMode=yes' targets.tsv "$H:$W/targets.tsv"
grid_for() {  # grid_for <run> <grid dir> <seeds> <tag> <n finished cores needed> [mean seeds]
  local run=$1 gd=$2 seeds=$3 tag=$4 want=$5 meanseeds=${6:-}
  local done_n
  done_n=$(remote "ls $STORE/$run/ens_arithmetic/val/*.h5.done 2>/dev/null | wc -l" | tr -d ' ')
  if [ "${done_n:-0}" -lt "$want" ] && [ -n "$meanseeds" ] && [ -z "$(jobid t434_c21_mean_$tag)" ]; then
    local s0
    s0=$(remote "ls $STORE/$run/seed0/val/*.h5.done 2>/dev/null | wc -l" | tr -d ' ')
    if [ "${s0:-0}" -ge "$want" ]; then
      submit t434_c21_mean_$tag - 2 8000M 1:00:00 2 "" "" "$JB" mean "$KIT" "$run" "$meanseeds"
    fi
  fi
  if [ "${done_n:-0}" -lt "$want" ]; then
    BLOCKED+=("WAIT $run: ${done_n:-0} of $want ensemble cores on fir:$STORE/$run/ens_arithmetic/val")
    return 0
  fi
  if [ -z "$(jobid t434_c21_grid_${tag}_probe)" ]; then
    submit t434_c21_grid_${tag}_probe 0 2 8000M 0:45:00 2 "" "" "$JB" task "$KIT" "$run" "$gd" "$seeds"
    local gp; gp=$(jobid t434_c21_grid_${tag}_probe)
    submit t434_c21_gridprogress_${tag} - 1 1000M 0:40:00 1 "" \
      "--dependency=after:${gp}_0" "$JB" progress "$W/logs/t434_c21_grid_${tag}_probe_${gp}_0.out" 3
    BLOCKED+=("PENDING $gp (grid probe $tag)")
    return 0
  fi
  if [ -z "$(jobid t434_c21_grid_${tag}_batch)" ]; then
    local gp gs ge bcap btl tlmax
    gp=$(jobid t434_c21_grid_${tag}_probe); gs=$(states "$gp")
    if live "$gs"; then BLOCKED+=("PENDING $gp (grid probe $tag)"); return 0; fi
    case "$gs" in *COMPLETED*) ;; *) echo "grid probe $gp ($tag) ended $gs; see fir:$W/logs" >&2; exit 1 ;; esac
    ge=$(remote "sacct -j $gp -n -P -o JobID,ElapsedRaw" | awk -F'|' -v id="$gp" '$1 == id"_0"{print $2}')
    # the grid slice holds 2 probes (4), 2 checks (2) and 1 mean (2); the rest is the two batches
    tlmax=$(awk -v sl=$GRID_SLICE -v n=$((NT - 1)) 'BEGIN{printf "%d", (sl - 8) / 2 * 3600 / (n * 2)}')
    btl=$(awk -v e="$ge" -v m="$tlmax" 'BEGIN{t = 1.2 * e + 300; if (t > m) t = m; printf "%d", t}')
    awk -v t="$btl" -v e="$ge" 'BEGIN{exit !(t >= 1.15 * e)}' \
      || { echo "STOP: the grid slice of $GRID_SLICE CPU-h allows a batch limit of only $btl s against a measured $ge s, below the 1.15 safety factor; nothing more submitted." >&2; exit 1; }
    bcap=$(awk -v t="$btl" -v n=$((NT - 1)) 'BEGIN{printf "%d", n * 2 * t / 3600 + 0.999}')
    submit t434_c21_grid_${tag}_batch "1-$((NT - 1))%12" 2 8000M "$(hms "$btl")" "$bcap" "" "" \
      "$JB" task "$KIT" "$run" "$gd" "$seeds"
  fi
}
grid_for "$OWN_RUN" grid_own 0,1,2 own "$NT"
grid_for "$MED_RUN" grid_median 0 median "$NT" 0

# 5. pull
mkdir -p grid_own grid_median scores
for g in own median; do
  n=$(remote "ls $W/grid_$g/*.tsv 2>/dev/null | wc -l" | tr -d ' ')
  if [ "${n:-0}" -gt 0 ]; then
    rsync -rq -e 'ssh -o BatchMode=yes' --include='*.tsv' --exclude='*' "$H:$W/grid_$g/" "grid_$g/"
  fi
  have=$(find "grid_$g" -maxdepth 1 -name '*.tsv' | wc -l | tr -d ' ')
  if [ "$have" -ne "$NT" ]; then BLOCKED+=("PENDING grid_$g: $have of $NT target files"); fi
done
if [ ! -s scores/${OWN_RUN}_seed0.json ]; then
  if remote "test -s $ISUB/SCORED"; then
    rsync -q -e 'ssh -o BatchMode=yes' "$H:$ISUB/scores.json" scores/${OWN_RUN}_seed0.json.tmp
    got=$("$PY" -c 'import json,sys; print(json.load(open(sys.argv[1]))["evalset_sha256"])' scores/${OWN_RUN}_seed0.json.tmp)
    if [ "$got" != "$EV_SHA" ]; then
      rm -f scores/${OWN_RUN}_seed0.json.tmp
      echo "ICC scores have evalset_sha256 $got, want $EV_SHA" >&2; exit 1
    fi
    mv scores/${OWN_RUN}_seed0.json.tmp scores/${OWN_RUN}_seed0.json
  else
    BLOCKED+=("PENDING ICC scores fir:$ISUB/scores.json")
  fi
fi

# 6. report
OWN_N=$(find grid_own -maxdepth 1 -name '*.tsv' | wc -l | tr -d ' ')
MED_N=$(find grid_median -maxdepth 1 -name '*.tsv' | wc -l | tr -d ' ')
if [ "$OWN_N" -eq "$NT" ] && [ "$MED_N" -eq "$NT" ]; then
  (cd "$REPO" && PYTHONPATH="$REPO/src:$REPO" "$PY" "$HERE/report.py") >&2
fi
ALL=$(awk -F'\t' 'NR>1{printf "%s%s", s, $3; s=","}' JOBS.tsv)
if [ -s ARM.tsv ] && ! live "$(states "$ALL")"; then
  C=$(remote "sacct -S 2026-12-14 -j $ALL -X -n -P -o ElapsedRaw,AllocCPUS" | awk -F'|' '{s += $1 * $2} END{printf "%.2f", s / 3600}')
  { printf 'cost_cpu_h\t%s\nworst_case_reserved_cpu_h\t%s\ncap_cpu_h\t%s\n' "$C" "$(spent)" "$CAP"; } > cost.tsv
  OUTS=(targets.tsv probe.tsv plan.tsv icc_plan.tsv JOBS.tsv cost.tsv kit_stamp.txt ARM.tsv
        FORK5S.md pt_strength_own.tsv pt_strength_own_seed0.tsv pt_strength_median_seed0.tsv)
  if [ -s ICC_STRENGTH.md ]; then OUTS+=(ICC_STRENGTH.md scores/${OWN_RUN}_seed0.json); fi
  while IFS= read -r f; do OUTS+=("$f"); done < <(find grid_own grid_median -maxdepth 1 -name '*.tsv' | sort)
  { printf 'path\tbytes\tsha256\twhere\n'
    for f in "${OUTS[@]}"; do printf '%s\t%s\t%s\tgit\n' "$f" "$(wc -c < "$f" | tr -d ' ')" "$(shasum -a 256 "$f" | cut -d' ' -f1)"; done
    printf 'kit\t\t%s\tfir:%s (git sha of the kit that ran every job)\n' \
      "$(awk '{for (i = 1; i <= NF; i++) if ($i ~ /^git=/) {sub(/^git=/, "", $i); print $i}}' kit_stamp.txt)" "$KIT"
    printf 'pred_store\t\t\tfir:%s\n' "$ISTORE"
    printf 'cores\t\t\tfir:%s/{%s,%s}\n' "$STORE" "$OWN_RUN" "$MED_RUN"; } > MANIFEST.tsv
fi
if [ -s MANIFEST.tsv ]; then
  bad=0; nrow=0
  while IFS=$'\t' read -r p b h w; do
    [ "$w" = git ] || continue
    nrow=$((nrow + 1))
    [ "$(shasum -a 256 "$p" | cut -d' ' -f1)" = "$h" ] || { echo "MISMATCH $p" >&2; bad=$((bad + 1)); }
  done < <(tail -n +2 MANIFEST.tsv)
  echo "check: $((nrow - bad)) of $nrow outputs match MANIFEST.tsv"
  [ "$bad" = 0 ]
fi
echo "fork5_strength_scores: step $(step_now) of 7, $(spent) of $CAP CPU-h reserved"
for b in ${BLOCKED[@]+"${BLOCKED[@]}"}; do echo "$b"; done
exit 0
