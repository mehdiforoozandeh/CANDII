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
#               and its progress check; then the assay-median run directory on Fir and its seed-0
#               array. The assay-median mode lives in the CHECKPOINT, not in run.json: `load_run`
#               of tools/minicandi/registry.py builds the model from `ck["config"]` and never reads
#               run.json, so the directory gets a ckpt.pt whose `config.strength_mode` is
#               `assay_median` and whose `state_dict` is identical, tensor for tensor (D1).
#   3. icc      once the 16-CPU ICC probe has reported: shard 0's short finish, the 7 full shards
#               of the 8-way split at a limit the probe's rate sets, then the metrics job. The split
#               stays 8 because the store refuses any other shard count (D15); the memory comes from
#               the CPU count instead, 16 CPUs for 64000M at Fir's 4000 MB a core. A recorded shard
#               that is neither live nor COMPLETED stops the run, so the metrics job never scores a
#               store built from the survivors.
#   4. grid     once a run's cores are finished: a scoring probe (task 0), then the batch of the
#               rest (strength_arms_job.sh, tools.t434.arms score), own run with seeds 0,1,2 and
#               the assay-median run with seed 0; that run first gets its one-member core mean (D4).
#   5. pull     grid_own/, grid_median/ (< 100 kB a file) and scores/strength_trainonly_seed0.json
#   6. report   report.py: pt_*.tsv, ARM.tsv, FORK5S.md, ICC_STRENGTH.md; then cost.tsv and
#               MANIFEST.tsv once no job lives, and the MANIFEST check. report.py refuses to write
#               a verdict for two per-target tables that are equal on every numeric column, and
#               refuses the mode pair unless the two modes differ on the targets that have their
#               own recorded strength (mode_targets.tsv).
#
# Budget. Cap 700 CPU-h, the C21 row of tools/t434/budget_caps.tsv. Every gate request is the honest
# worst case, tasks x CPUs x the job's own time limit, never the expected cost (longrun decision D37,
# 2026-12-15). Time limits are tightened until that worst case fits, and a step stops rather than
# shrink a limit below 1.15 x its measurement. What the cap counts: a job that has finished counts
# its measured cost (sacct ElapsedRaw x AllocCPUS), and every other job counts its worst case, so a
# generous limit reserves the cap only while the job can still use it (ledger_cost.tsv per run).
#   measured  253.3   the 20 jobs finished by 2026-12-15 16:30Z, the timed-out ICC probe included
#   redo       62.0   the assay-median array 45, its core mean 2, its grid 2 + 1 + 13
#   icc       385.0   the 16-CPU probe 32, shard 0's finish 8, 7 shards x 16 x the limit the probe
#                     allows, metrics 37. The 7 shards therefore have 308 CPU-h, which at 1.2 x the
#                     measured shard is 42 s a request; a slower rate stops the step.
# 252.8 + 62 + 385 = 700 of 700, so the ICC slice is the whole remainder and step 3 stops rather
# than overrun it.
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
CORES_SLICE=250
ICC_SLICE=385
GRID_SLICE=38
MET_TIME=1:49:29; MET_CPUS=20; CAP_METRICS=37   # 20 x 1.8247 h = 36.5, rounded up
# The store was written under n_shards 8 and refuses any job with another shard count, so the split
# stays 8 (D15). Shard 0 is the timed-out probe's and has about 3 requests left, so it gets a short
# limit of its own; shard 1 is the 16-CPU probe's window and is resumed at the full limit with the
# other six.
N_SHARD=8; ICC_SHARDS=(1 2 3 4 5 6 7)
SHORT_TIME=0:30:00; SHORT_CAP=8   # shard 0, 194 of its 197 requests already stored
REQ_TOTAL=1574; REQ_SHARD=197  # the counts the 8-CPU probe log reported for the whole set and 0 of 8
I2_CPUS=16; I2_MEM=64000M; I2_TIME=2:00:00; I2_CAP=32; I2_SHARD=1
OWN_RUN=strength_trainonly
MED_RUN=strength_trainonly_assaymedian
MED_SFX=med2
MED_TAG=median2
BAD_MED_RUN=strength_trainonly_median   # the first try; its ckpt carried strength_mode = own (D1)
CHROMS=chr1,chr8,chr21
EXCL=fc10713,fc10715,fc30601,fc30568,fc30605,fc30564,fc30654,fc30435,fc30562,fc30355,fc30570,fc30455,fc30659,fc30565,fc30613,fc30649,fc30238
SB="--account=def-maxwl --gres=none --export=ALL --exclude=$EXCL --parsable"
NT=$(($(wc -l < targets.tsv) - 1))
ISTORE=/scratch/mforooz/onion/pred_store/runs_t434/$OWN_RUN/same_view/seed0
ISUB=$O/runs_t434/$OWN_RUN/seed0/p256_sv
IPROBE=t434_c21_icc_s0_p0
IPROBE2=t434_c21_icc_s0_m16probe2   # m16probe (10850787) died on the store's shard-count guard
JB=$KIT/cruxvault/results/t434/arms/fork5_strength_scores/strength_arms_job.sh
TERMINAL='COMPLETED|FAILED|CANCELLED|TIMEOUT|OUT_OF_MEMORY|NODE_FAIL|BOOT_FAIL|DEADLINE|PREEMPTED|REVOKED'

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

# ledger_cost.tsv: one row a recorded job with its state, its measured CPU-h and what it charges the
# cap -- the measurement once it has finished, its worst-case reservation while it can still run.
ledger_cost() {
  [ -s JOBS.tsv ] || { printf 'name\tjob_id\tstate\tmeasured_cpu_h\tcharged_cpu_h\n' > ledger_cost.tsv; return; }
  local ids
  ids=$(tail -n +2 JOBS.tsv | cut -f3 | paste -sd, -)
  remote "sacct -S 2026-12-14 -j $ids -X -n -P -o JobID,State,ElapsedRaw,AllocCPUS" > .sacct.tmp
  "$PY" - .sacct.tmp JOBS.tsv "$TERMINAL" > ledger_cost.tsv <<'EOF'
import csv, re, sys
sacct, jobs, term = sys.argv[1], sys.argv[2], sys.argv[3]
cost, livejob = {}, {}
for line in open(sacct):
    f = line.rstrip("\n").split("|")
    if len(f) < 4 or not f[0]:
        continue
    jid = f[0].split("_")[0].split(".")[0]
    try:
        cost[jid] = cost.get(jid, 0.0) + float(f[2]) * float(f[3]) / 3600
    except ValueError:
        pass
    if not re.match(f"^({term})", f[1]):
        livejob[jid] = f[1]
w = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
w.writerow(["name", "job_id", "state", "measured_cpu_h", "charged_cpu_h"])
for r in csv.DictReader(open(jobs), delimiter="\t"):
    jid, cap = r["job_id"], float(r["cpu_h_cap"])
    m = cost.get(jid, 0.0)
    st = livejob.get(jid, "finished")
    w.writerow([r["name"], jid, st, f"{m:.2f}", f"{m:.2f}" if st == "finished" else f"{cap:.2f}"])
EOF
  rm -f .sacct.tmp
}
reserved() { [ -s ledger_cost.tsv ] && awk -F'\t' 'NR>1{s += $5} END{printf "%.1f", s + 0}' ledger_cost.tsv || echo 0; }
RESERVED=0
# the folder's own hard stop, beside the global `budget gate`
guard() {  # guard <worst case cpu-h> <what>
  awk -v s="$RESERVED" -v a="$1" -v c=$CAP 'BEGIN{exit !(s + a <= c)}' \
    || { echo "STOP: $2 (+$1 CPU-h worst case) would take this folder to $(awk -v s="$RESERVED" -v a="$1" 'BEGIN{printf "%.1f", s + a}') CPU-h, above the C21 cap of $CAP; nothing submitted. Raise the C21 row of tools/t434/budget_caps.tsv or drop a step." >&2; exit 1; }
}
record() {  # name job_id array cpus time cap
  [ -f JOBS.tsv ] || printf 'name\tcluster\tjob_id\tarray\tcpus\ttime_limit\tcpu_h_cap\tsubmitted_utc\n' > JOBS.tsv
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$1" "$H" "$2" "$3" "$4" "$5" "$6" "$(date -u +%Y-%m-%dT%H:%M:%SZ)" >> JOBS.tsv
  RESERVED=$(awk -v s="$RESERVED" -v a="$6" 'BEGIN{printf "%.1f", s + a}')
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
  RESERVED=$(awk -v s="$RESERVED" -v a="$((cap * n + extra))" 'BEGIN{printf "%.1f", s + a}')
}
# the step reached: 0 nothing, 1 kit and probes, 2 core probe measured, 3 cores submitted,
# 4 ICC submitted, 5 grids submitted, 6 report written, 7 cost and manifest written
step_now() {
  local s=0
  if [ -f JOBS.tsv ]; then s=1; fi
  if [ -s probe.tsv ]; then s=2; fi
  if [ -n "$(jobid t434_core_${MED_RUN}_s0_val_${MED_SFX})" ]; then s=3; fi
  if [ -n "$(jobid t434_c21_icc_s0_metrics)" ]; then s=4; fi
  if [ -n "$(jobid t434_c21_grid_${MED_TAG}_batch)" ]; then s=5; fi
  if [ -s ARM.tsv ]; then s=6; fi
  if [ -s MANIFEST.tsv ]; then s=7; fi
  echo "$s"
}

if [ "${1:-}" = --status ]; then
  if [ -s JOBS.tsv ]; then ledger_cost; fi
  RESERVED=$(reserved)
  echo "fork5_strength_scores: step $(step_now) of 7 reached ($RESERVED of $CAP CPU-h charged)"
  if [ ! -s JOBS.tsv ]; then echo "fork5_strength_scores: no job recorded"; exit 0; fi
  tail -n +2 ledger_cost.tsv | while IFS=$'\t' read -r name id st meas chg; do
    echo "fork5_strength_scores $name fir $id $st: measured $meas CPU-h, charged $chg"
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
if [ -s JOBS.tsv ]; then ledger_cost; fi
RESERVED=$(reserved)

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
# the cheap first-30-minute check of the ICC probe shard. It tailed $ISUB/predict_0of8_*.out, which
# predict.sh never writes, so it failed on an empty log and checked nothing; the 16-CPU probe below
# tails the real sbatch log, $W/logs/<name>_<id>.out (D14).
if [ -z "$(jobid t434_c21_iccprogress_probe)" ]; then
  IP=$(jobid $IPROBE)
  submit t434_c21_iccprogress_probe - 1 1000M 0:40:00 1 "" "--dependency=after:$IP" \
    "$JB" tail "$ISUB/predict_0of8_$IP.out"
fi
# the 16-CPU probe shard. The 8-CPU probe above timed out at 194 of its 197 requests with MaxRSS at
# 99.97 % of its 32000M, so this one reads whether the ceiling, not the work, set the rate (D14). It
# is a window, not a whole shard: 2:00:00 buys the first progress lines of a clean, untouched shard,
# and predict.sh resumes request by request, so nothing it computes is thrown away. The CPU count,
# not the shard count, is what lifts the ceiling: Fir gives 4000 MB a core, so 16 CPUs is 64000M
# against the same shard of work, and the store stays valid (D15).
if [ -z "$(jobid $IPROBE2)" ]; then
  remote "mkdir -p $ISUB" >/dev/null
  submit $IPROBE2 - $I2_CPUS $I2_MEM $I2_TIME $I2_CAP "ONION_SHARD=$I2_SHARD/$N_SHARD" "" \
    "$KIT/slurm/onion_eval/predict.sh" "$KIT" "$O/runs_t434/$OWN_RUN/seed0" "$EV13" "$ISTORE"
fi
if [ -z "$(jobid t434_c21_iccprogress_m16b)" ]; then
  IP2=$(jobid $IPROBE2)
  submit t434_c21_iccprogress_m16b - 1 1000M 0:40:00 1 "" "--dependency=after:$IP2" \
    "$JB" tail "$W/logs/${IPROBE2}_$IP2.out"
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
# plan.tsv is written from the probe whether or not the arrays still need submitting, because
# the assay-median step reads its time limit and its worst case from it.
if [ -s probe.tsv ] && [ ! -s plan.tsv ]; then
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
fi
if [ -s plan.tsv ] && [ -z "$(jobid t434_core_${OWN_RUN}_s0_val_own)" ]; then
  core "$OWN_RUN" 0,1,2 own "$(awk -F'\t' '$1=="worst_case_per_seed_cpu_h"{print $2}' plan.tsv)" \
    "$(hms "$(awk -F'\t' '$1=="array_time_limit_s"{print $2}' plan.tsv)")"
fi
# the assay-median run directory, then its seed-0 array. The mode has to be in the checkpoint: D1.
if [ -s plan.tsv ] && [ -z "$(jobid t434_core_${MED_RUN}_s0_val_${MED_SFX})" ]; then
  if ! remote "test -f $O/runs_t434/$MED_RUN/seed0/ckpt.pt"; then
    SRC=$O/runs_t434/$OWN_RUN/seed0; DST=$O/runs_t434/$MED_RUN/seed0
    TMP=$(mktemp -d)
    rsync -q -e 'ssh -o BatchMode=yes' "$H:$SRC/ckpt.pt" "$H:$SRC/run.json" "$TMP/"
    "$PY" - "$TMP/ckpt.pt" "$TMP/run.json" <<'EOF'
import json, sys
import torch
ckp, runp = sys.argv[1], sys.argv[2]
ck = torch.load(ckp, map_location="cpu", weights_only=False)
assert ck["config"]["strength_mode"] == "own", ck["config"]["strength_mode"]
before = {k: v for k, v in ck["state_dict"].items()}
ck["config"] = dict(ck["config"])
ck["config"]["strength_mode"] = "assay_median"
torch.save(ck, ckp)
back = torch.load(ckp, map_location="cpu", weights_only=False)
assert back["config"]["strength_mode"] == "assay_median"
assert back["state_dict"].keys() == before.keys()
assert all(torch.equal(back["state_dict"][k], before[k]) for k in before), "state_dict changed"
assert back["param_count"] == ck["param_count"]
d = json.load(open(runp))
d["config"]["strength_mode"] = "assay_median"
d["c21_note"] = ("copy of strength_trainonly/seed0; the mode lives in ckpt.pt config, which "
                 "registry.load_run reads; state_dict identical tensor for tensor")
json.dump(d, open(runp, "w"), indent=1)
print(f"rewrote the checkpoint config, {len(before)} tensors unchanged", file=sys.stderr)
EOF
    remote "mkdir -p $DST && cp -n $SRC/DONE $DST/" >/dev/null
    rsync -q -e 'ssh -o BatchMode=yes' "$TMP/ckpt.pt" "$TMP/run.json" "$H:$DST/"
    rm -rf "$TMP"
    echo "wrote fir:$DST (assay_median in the checkpoint's own config)" >&2
  fi
  PERSEED=$(awk -F'\t' '$1=="worst_case_per_seed_cpu_h"{print $2}' plan.tsv)
  T=$(awk -F'\t' -v k="t434_core_${OWN_RUN}_s0_val_own" 'NR>1 && $1==k{print $6}' JOBS.tsv)
  core "$MED_RUN" 0 "$MED_SFX" "$PERSEED" "$T" NO_MEAN=1
fi

# 3. ICC: shard 0's short finish, the 7 full shards of the 8-way split sized from the 16-CPU probe,
# then the metrics job
if [ -n "$(jobid $IPROBE2)" ] && [ -z "$(jobid t434_c21_icc_s0_metrics)" ]; then
  IJ=$(jobid $IPROBE2)
  IS=$(states "$IJ")
  if live "$IS"; then BLOCKED+=("PENDING $IJ (16-CPU ICC probe shard)"); else
    # the probe is a time window, so TIMEOUT is its expected end: what it owes is a progress line.
    case "$IS" in *COMPLETED*|*TIMEOUT*) ;;
      *) echo "16-CPU ICC probe $IJ ended $IS, which is neither COMPLETED nor the expected TIMEOUT; see fir:$W/logs/${IPROBE2}_$IJ.out. Nothing more submitted." >&2; exit 1 ;; esac
    I2RSS=$(remote "sacct -S 2026-12-14 -j $IJ -n -P -o MaxRSS" | tr -dc '0-9\n' | sort -n | tail -1)
    I2LOG=$(remote "grep -F 'requests (' $W/logs/${IPROBE2}_$IJ.out | tail -1" || true)
    I2N=$(printf '%s' "$I2LOG" | sed -n 's#.*: \([0-9][0-9]*\)/[0-9][0-9]* requests.*#\1#p')
    I2S=$(printf '%s' "$I2LOG" | sed -n 's#.*(\([0-9][0-9]*\) s).*#\1#p')
    [ -n "$I2N" ] && [ -n "$I2S" ] && [ "$I2N" -gt 0 ] \
      || { echo "STOP: the 16-CPU probe $IJ printed no progress line in $I2_TIME, so there is no rate to size the batch from; see fir:$W/logs/${IPROBE2}_$IJ.out. Nothing more submitted." >&2; exit 1; }
    # reading 1, memory: the request is 64000M = 65,536,000 K. A peak that again pins the ceiling
    # means the job grows into whatever it is given, which a bigger node does not fix (D14).
    awk -v r="$I2RSS" 'BEGIN{exit !(r / 65536000 > 0.999)}' \
      && { echo "STOP: the 16-CPU probe peaked at ${I2RSS}K, $(awk -v r="$I2RSS" 'BEGIN{printf "%.2f", 100 * r / 65536000}') % of its 64000M, as the 8-CPU shard did of its 32000M. The job grows to fill whatever memory it is given, so a larger request buys nothing; nothing more submitted." >&2; exit 1; } || true
    # reading 2, rate: seconds a request at 16 CPUs, against 103-131 s at 8 (job 10802263)
    SHS=$(awk -v n="$I2N" -v t="$I2S" -v r=$REQ_SHARD 'BEGIN{printf "%d", r * t / n}')
    STLMAX=$(awk -v sl=$ICC_SLICE -v m=$CAP_METRICS -v q=$I2_CAP -v h=$SHORT_CAP \
      -v n=${#ICC_SHARDS[@]} -v c=$I2_CPUS 'BEGIN{printf "%d", (sl - m - q - h) / n * 3600 / c}')
    STL=$(awk -v e="$SHS" -v m="$STLMAX" 'BEGIN{t = 1.2 * e + 900; if (t > m) t = m; printf "%d", t}')
    SCAP=$(awk -v t="$STL" -v c=$I2_CPUS 'BEGIN{printf "%d", c * t / 3600 + 0.999}')
    printf 'probe_job\t%s\nprobe_requests\t%s\nprobe_seconds\t%s\nprobe_maxrss_k\t%s\nseconds_per_request\t%s\nshard_requests\t%s\nshard_seconds\t%s\nshard_time_limit_s\t%s\nworst_case_per_shard_cpu_h\t%s\nshards\t%s\nbatch_worst_case_cpu_h\t%s\n' \
      "$IJ" "$I2N" "$I2S" "$I2RSS" "$(awk -v n="$I2N" -v t="$I2S" 'BEGIN{printf "%.1f", t / n}')" \
      "$REQ_SHARD" "$SHS" "$STL" "$SCAP" "${#ICC_SHARDS[@]}" \
      "$(awk -v c="$SCAP" -v n=${#ICC_SHARDS[@]} 'BEGIN{printf "%d", c * n}')" > icc_plan.tsv
    awk -v t="$STL" -v e="$SHS" 'BEGIN{exit !(t >= 1.15 * e)}' \
      || { echo "STOP: a shard of $REQ_SHARD requests measures $SHS s at $I2_CPUS CPUs, $(awk -v n="$I2N" -v t="$I2S" 'BEGIN{printf "%.1f", t / n}') s a request, so the ${#ICC_SHARDS[@]} full shards, shard 0's finish, the probe and the metrics job need $(awk -v e="$SHS" -v n=${#ICC_SHARDS[@]} -v c=$I2_CPUS -v m=$CAP_METRICS -v q=$I2_CAP -v h=$SHORT_CAP 'BEGIN{printf "%.0f", n * c * 1.2 * e / 3600 + m + q + h}') CPU-h worst case against an ICC slice of $ICC_SLICE. The slice allows a limit of only $STL s, below 1.15 x $SHS. Nothing more submitted; icc_plan.tsv holds the reading." >&2; exit 1; }
    # shard 0 of 8 holds 194 of its 197 requests already; it finishes on a short limit of its own.
    [ -n "$(jobid t434_c21_icc_s0_q0)" ] || submit t434_c21_icc_s0_q0 - $I2_CPUS $I2_MEM \
      "$SHORT_TIME" "$SHORT_CAP" "ONION_SHARD=0/$N_SHARD" "" \
      "$KIT/slurm/onion_eval/predict.sh" "$KIT" \
      "$O/runs_t434/$OWN_RUN/seed0" "$EV13" "$ISTORE"
    j0=$(jobid t434_c21_icc_s0_q0); js0=$(states "$j0")
    DEP0=""
    if live "$js0"; then DEP0=":$j0"
    else case "$js0" in *COMPLETED*) ;;
      *) echo "ICC shard 0 ($j0) is $js0; the metrics job is not submitted." >&2; exit 1 ;; esac
    fi
    DEP="$DEP0"
    for i in "${ICC_SHARDS[@]}"; do
      [ -n "$(jobid t434_c21_icc_s0_q$i)" ] || submit t434_c21_icc_s0_q$i - $I2_CPUS $I2_MEM \
        "$(hms "$STL")" "$SCAP" "ONION_SHARD=$i/$N_SHARD" "" \
        "$KIT/slurm/onion_eval/predict.sh" "$KIT" \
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
grid_for() {  # grid_for <run> <remote grid dir> <seeds> <tag> <n cores needed> [mean seeds]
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
grid_for "$MED_RUN" "grid_$MED_TAG" 0 "$MED_TAG" "$NT" 0

# 5. pull. Local grid_median always holds the current assay-median grid, whatever remote directory
# produced it; the first try's remote grid_median is left on scratch, superseded.
mkdir -p grid_own grid_median scores
pull_grid() {  # pull_grid <remote dir> <local dir>
  local n
  n=$(remote "ls $W/$1/*.tsv 2>/dev/null | wc -l" | tr -d ' ')
  if [ "${n:-0}" -gt 0 ]; then
    rsync -rq -e 'ssh -o BatchMode=yes' --include='*.tsv' --exclude='*' "$H:$W/$1/" "$2/"
  fi
  local have
  have=$(find "$2" -maxdepth 1 -name '*.tsv' | wc -l | tr -d ' ')
  if [ "$have" -ne "$NT" ]; then BLOCKED+=("PENDING $2: $have of $NT target files"); fi
}
pull_grid grid_own grid_own
pull_grid "grid_$MED_TAG" grid_median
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
if [ "$OWN_N" -eq "$NT" ]; then
  (cd "$REPO" && PYTHONPATH="$REPO/src:$REPO" "$PY" "$HERE/report.py") >&2
fi
ALL=$(awk -F'\t' 'NR>1{printf "%s%s", s, $3; s=","}' JOBS.tsv)
if [ -s ARM.tsv ] && [ "$MED_N" -eq "$NT" ] && ! live "$(states "$ALL")"; then
  ledger_cost
  { printf 'cost_cpu_h\t%s\ncharged_cpu_h\t%s\ncap_cpu_h\t%s\n' \
      "$(awk -F'\t' 'NR>1{s += $4} END{printf "%.2f", s}' ledger_cost.tsv)" "$(reserved)" "$CAP"; } > cost.tsv
  OUTS=(targets.tsv mode_targets.tsv probe.tsv plan.tsv icc_plan.tsv JOBS.tsv ledger_cost.tsv
        cost.tsv kit_stamp.txt ARM.tsv FORK5S.md pt_strength_own.tsv pt_strength_own_seed0.tsv
        pt_strength_median_seed0.tsv)
  if [ -s ICC_STRENGTH.md ]; then OUTS+=(ICC_STRENGTH.md scores/${OWN_RUN}_seed0.json); fi
  while IFS= read -r f; do OUTS+=("$f"); done < <(find grid_own grid_median -maxdepth 1 -name '*.tsv' | sort)
  { printf 'path\tbytes\tsha256\twhere\n'
    for f in "${OUTS[@]}"; do printf '%s\t%s\t%s\tgit\n' "$f" "$(wc -c < "$f" | tr -d ' ')" "$(shasum -a 256 "$f" | cut -d' ' -f1)"; done
    printf 'kit\t\t%s\tfir:%s (git sha of the kit that ran every job)\n' \
      "$(awk '{for (i = 1; i <= NF; i++) if ($i ~ /^git=/) {sub(/^git=/, "", $i); print $i}}' kit_stamp.txt)" "$KIT"
    printf 'pred_store\t\t\tfir:%s\n' "$ISTORE"
    printf 'cores\t\t\tfir:%s/{%s,%s}\n' "$STORE" "$OWN_RUN" "$MED_RUN"
    printf 'runs\t\t\tfir:%s/runs_t434/{%s,%s}/seed0 (and the superseded %s)\n' \
      "$O" "$OWN_RUN" "$MED_RUN" "$BAD_MED_RUN"; } > MANIFEST.tsv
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
echo "fork5_strength_scores: step $(step_now) of 7, $RESERVED of $CAP CPU-h charged"
for b in ${BLOCKED[@]+"${BLOCKED[@]}"}; do echo "$b"; done
exit 0
