#!/bin/bash
# t434 holiday blind entries (PI 2026-12-23: every model variant on both blind boards). Queues, on
# Fir and in one call, the whole blind chain of one entry, so it runs with nobody at the keyboard:
#   rundir (waits for the trainings) -> cores (51 targets per seed, 3 per array task: Fir caps a
#   user at about 5,000 queued tasks) -> seed mean -> mean-matched
#   blend with the neighbour-cell ridge (recipe v2, model share from the recipe file) -> render and
#   score on MOESM2 as released and MOESM4 corrected -> both board files
# then a second pass of the same chain (every step skips what is finished; D300).
#
#   [AFTER=<id:id:..>] [PKIT=<kit that trained the model>] [DRY_RUN=1] \
#     bash slurm/t434/submit_holiday_blind.sh <variant> <seeds>      e.g. peakw 0,1
#   bash slurm/t434/submit_holiday_blind.sh shared     once, first: Average role check, ridge 2nd pass
#   bash slurm/t434/submit_holiday_blind.sh smoke      path check of the scorer inputs (no data read)
# <variant> final = /scratch/mforooz/t434/final/runs/final_mm_nd_trainval; any other name =
# /scratch/mforooz/t434/holiday/runs/<variant>_trainval. AFTER: the training job ids (first
# submission and resumes); the chain waits `afterany` all of them, then requires DONE per seed.
# REFUSES unless the entry's two looks (final: blind2_moesm{2,4}; else hol_<variant>_moesm{2,4})
# are registered with an open gate, their stamps are on Fir and the freeze file names every run
# copy: cruxvault/results/t434/final/REGISTER_HOLIDAY.sh, run by the PI, does all of that.
# Files (Fir scratch quota): per seed 102 (core store) + 2 logs + 4 (run copy); per entry about 640
# (seed mean 102, blend 102, renders 204, scores 204, board files and logs about 25); `tidy` removes leftovers of
# failed tasks. 14 seeds in 5 entries: about 4,700. Job names start t434_h_blind_ (file guard).
# Output: fir:/scratch/mforooz/t434/holiday_blind/<variant>/entry/{board_moesm2.tsv,board_moesm4.tsv,
# board_stats.tsv}; per-track scores in entry/scores/. Budget gate before every sbatch.
set -euo pipefail
REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
PY=${PY:-/Users/mforooz/miniforge3/envs/candii/bin/python}
export PYTHONPATH="$REPO/src:$REPO"
V=${1:?variant, shared or smoke}; SEEDS=${2:-}
die() { echo "submit_holiday_blind: $*" >&2; exit 2; }
[[ "$V" =~ ^[a-z0-9_]+$ ]] || die "bad variant '$V'"
HB=/scratch/mforooz/t434/holiday_blind
D=$REPO/cruxvault/results/t434/final/holiday_blind
LEDGER=$D/JOBS.tsv
BKIT=/project/def-maxwl/mforooz/onion_kit/T434AUDITFIX     # mean, blend, render, score (recipe v2 code)
TABLES=/scratch/mforooz/t434_rebuild_v2/tables/eic_v1_7_acc34of34
TB=$HB/tables/eic_v1_7_acc34of34_blind_t434_cap50M
EV=$HB/eval_v17/evalset_blind.json
FREEZE=$HB/eval_v17/FREEZE.md
# The Average the blind pass reads. On tables eic_v1_3 it was the train-plus-validation Average
# minus 11 ids (--drop). On the complete dataset none of those ids is summed (job 12587673 refused
# the drop list), so the blind Average IS the train-plus-validation Average the model trained
# with; the role check against the blind tables (avgcheck) still gates every chain.
BAVG=/scratch/mforooz/t434/aux/eic_v1_7_acc34of34_nd_trainval_average.h5
AVGCTL=/scratch/mforooz/t434/final/avg_control_v17.h5
CFG_TV=/scratch/mforooz/t434/final/configs/final_mm_nd_trainval.json
RIDGE_W=/scratch/mforooz/t434/blind2          # the shared ridge (job t434_b2_ridge; training rows only)
RECIPE_RUN=base_mm_nd_trainval                # basename of the recipe's trainval_run
GATE=/scratch/mforooz/t434/gate
JOB=$HB/jobs/holiday_blind_job.sh
EX=fc10713,fc10715,fc30601,fc30568,fc30605,fc30564,fc30654,fc30435,fc30562,fc30355,fc30570,fc30455,fc30659,fc30565,fc30613,fc30649,fc30238,fc30343,fc30308
WEIGHT=$("$PY" -c 'import json,sys; print(json.load(open(sys.argv[1]))["cross_cell"]["weight"])' "$REPO/cruxvault/results/t434/recipe/recipe_v2.json")
NT=$(($(wc -l < "$REPO/cruxvault/results/t434/blind2/targets.tsv") - 1))
remote() { local rc=0; ssh -o BatchMode=yes fir "$1" </dev/null || rc=$?
  if [ "$rc" = 69 ] || [ "$rc" = 255 ]; then echo "ssh fir exited $rc: run 'hpc up fir', then rerun." >&2; exit 69; fi
  return "$rc"; }
jobid() { [ -f "$LEDGER" ] && awk -F'\t' -v k="$1" 'NR>1 && $1==k{print $3}' "$LEDGER" | tail -1 || true; }
q() {  # name array|- cpus h:mm:ss mem dependency|- env|- command...   (a recorded name is skipped)
  local name=$1 arr=$2 cpus=$3 tl=$4 mem=$5 dep=$6 envs=$7; shift 7
  local id; id=$(jobid "$name"); if [ -n "$id" ]; then echo "$id"; return 0; fi
  local n=1 a="" out="$HB/logs/%x_%j.out" d=""
  if [ "$arr" != - ]; then n=$((${arr#*-} + 1)); a="--array=$arr%12"; out="$HB/logs/%x_%A.out"; fi   # one log per array (file-count budget): tasks append
  [ "$dep" = - ] || d="--dependency=$dep --kill-on-invalid-dep=yes"
  [ "$envs" = - ] && envs=""
  local cap; cap=$(awk -v n=$n -v c="$cpus" -v t="$tl" 'BEGIN{split(t, p, ":"); x = n * c * (p[1] + p[2] / 60); printf "%d", (x == int(x)) ? x : int(x) + 1}')
  local cmd="$envs sbatch --parsable --account=def-maxwl --gres=none --export=ALL --open-mode=append --exclude=$EX --job-name=$name $a --cpus-per-task=$cpus --mem=$mem --time=$tl $d --output=$out $*"
  if [ -n "${DRY_RUN:-}" ]; then echo "  would (+$cap CPU-h): $cmd" >&2; echo "<$name>"; return 0; fi
  # Fir's queue is full cluster-wide (MaxJobCount): sbatch sleeps and retries, and a lost ssh can
  # leave a job queued that no ledger names. So a job of this name already on Fir is adopted.
  id=$(remote "squeue -h -u \$USER -n $name -o %F | sort -u | head -1" || true)
  if ! [[ "$id" =~ ^[0-9]+$ ]]; then
    (cd "$REPO" && "$PY" -m tools.t434.budget gate --add "$cap") >&2 || die "budget gate refused $name (+$cap CPU-h); nothing more submitted"
    id=$(remote "$cmd" 2>/dev/null | tail -1); id=${id%%;*}
  fi
  [[ "$id" =~ ^[0-9]+$ ]] || die "sbatch gave no job id for $name: $id"
  mkdir -p "$D"; [ -f "$LEDGER" ] || printf 'name\tcluster\tjob_id\tarray\tcpus\ttime_limit\tcpu_h_cap\tsubmitted_utc\n' > "$LEDGER"
  printf '%s\tfir\t%s\t%s\t%s\t%s\t%s\t%s\n' "$name" "$id" "$arr" "$cpus" "$tl" "$cap" "$(date -u +%Y-%m-%dT%H:%M:%SZ)" >> "$LEDGER"
  echo "$name $id" >&2; echo "$id"
}
livedep() {  # prints ":id" for each given job id that Fir still knows as pending or running
  local ids; ids=$(echo "$*" | tr ' :' ',,' | sed 's/^,*//; s/,*$//'); [ -n "$ids" ] || return 0
  [ -n "${DRY_RUN:-}" ] && { echo ":$(echo "$ids" | tr ',' ':')"; return 0; }
  remote "squeue -h -j $ids -o %F 2>/dev/null | sort -u | tr '\n' ' '" | awk '{for (i = 1; i <= NF; i++) printf ":%s", $i}' || true
}
stage() {  # the job bodies, the targets and the genome link; nothing else
  [ -n "${DRY_RUN:-}" ] && return 0
  remote "mkdir -p $HB/jobs $HB/logs $HB/cores $HB/runs && { [ -e $HB/genome ] || ln -s /scratch/mforooz/t434_rebuild_v2/genome $HB/genome; }"
  rsync -a -e 'ssh -o BatchMode=yes' "$REPO/slurm/t434/holiday_blind_job.sh" "$REPO/slurm/t434/holiday_blind_scorer.py" "fir:$HB/jobs/"
  rsync -a -e 'ssh -o BatchMode=yes' "$REPO/cruxvault/results/t434/blind2/targets.tsv" "fir:$HB/targets.tsv"
}

if [ "$V" = smoke ]; then
  stage
  remote "cd $BKIT && module load StdEnv/2023 python/3.11 scipy-stack 2>/dev/null; PYTHONPATH=$BKIT/src:$BKIT python $HB/jobs/holiday_blind_scorer.py paths"
  exit
fi
if [ "$V" = shared ]; then
  stage
  a=$(livedep "$(jobid_b2() { awk -F'\t' -v k="$1" 'NR>1 && $1==k{print $3}' "$REPO/cruxvault/results/t434/blind2/JOBS.tsv" | tail -1; }; jobid_b2 t434_b2_avg_blind)")
  q t434_h_blind_avgcheck - 2 1:00:00 8000M "$([ -n "$a" ] && echo "afterany$a" || echo -)" - "$JOB" avgcheck "$BKIT" "$TB" "$CFG_TV" "$BAVG" >/dev/null
  r=$(livedep "$(awk -F'\t' 'NR>1 && $1=="t434_b2_ridge"{print $3}' "$REPO/cruxvault/results/t434/blind2/JOBS.tsv" | tail -1)")
  q t434_h_blind_ridge_p2 "0-$((NT - 1))" 6 2:00:00 24000M "$([ -n "$r" ] && echo "afterany$r" || echo -)" \
    "STEPS=ridge KIT=$BKIT FUSED=$RIDGE_W/cores_late TABLES=$TABLES AVERAGE=/scratch/mforooz/t434_rebuild_v2/aux/eic_v1_7_acc34of34_average.h5" \
    "$BKIT/slurm/t434/fusion_job.sh" /scratch/mforooz/t434/cores "$RECIPE_RUN" blind all "$RIDGE_W/targets.tsv" >/dev/null
  exit 0
fi

[[ "$SEEDS" =~ ^[0-9]+(,[0-9]+)*$ ]] || die "seeds must be a comma list, e.g. 0,1"
if [ "$V" = final ]; then SRC=/scratch/mforooz/t434/final/runs/final_mm_nd_trainval; LOOKS=(blind2_moesm2 blind2_moesm4); PKIT=${PKIT:-$BKIT}
else SRC=${BLIND_SRC:-${SRC_ROOT:-/scratch/mforooz/t434/holiday/runs}/${V}_trainval}
  LOOKS=("${LOOK_PREFIX:-hol}_${V}_moesm2" "${LOOK_PREFIX:-hol}_${V}_moesm4"); PKIT=${PKIT:-/scratch/mforooz/t434/holiday/kit}; fi
# Switches of the second wave (unset = as before): SRC_ROOT (runs folder; source = $SRC_ROOT/<variant>_trainval),
# BLIND_SRC (the source runs folder itself), LOOK_PREFIX (iter), CORE_STRIDE (tiling stride in bins of a
# long-context model: half its context; the kit's core_job.sh must know it), CORE_ENV (exported to the
# core jobs, e.g. MINICANDI_ITER=k=2,ctl_plain=1), CORE_T1 and CORE_T2 (time limit PER TARGET of the
# first and second core pass, h:mm:ss; a grouped task of 3 targets gets 3 times that).
x3() { awk -v t="$1" 'BEGIN{split(t, p, ":"); printf "%d:00:00", 3 * (p[1] + (p[2] > 0 || p[3] > 0))}'; }
CENV="STATS_TABLES=$TABLES${CORE_STRIDE:+ CORE_STRIDE=$CORE_STRIDE}${CORE_ENV:+ $CORE_ENV}"
LOOK=${LOOKS[0]}; RUN=${V}_blindavg; W=$HB/$V; N=t434_h_blind_${V}_g

# The refusal: registration, open gate, stamps on Fir, freeze file. Nothing is submitted without all.
guard() {
  (cd "$REPO" && "$PY" - "${LOOKS[@]}" <<'PYEOF'
import sys
from tools.t434 import prereg as PR
rows = PR.read_looks(PR.ROOT)
for l in sys.argv[1:]:
    r = [x for x in rows if x["look_id"] == l]
    if not r:
        sys.exit(f"look {l} is not registered")
    if r[0]["status"] != "registered" or r[0]["gate_open_utc"] in ("", "-"):
        sys.exit(f"look {l}: status {r[0]['status']}, gate {r[0]['gate_open_utc']!r} (need registered, gate open)")
PYEOF
  ) || return 1
  local l s
  for l in "${LOOKS[@]}"; do remote "test -s $GATE/$l.json" || { echo "no gate stamp fir:$GATE/$l.json" >&2; return 1; }; done
  for s in ${SEEDS//,/ }; do remote "grep -qF '$HB/runs/$RUN/seed$s' $FREEZE" || { echo "fir:$FREEZE does not name $HB/runs/$RUN/seed$s" >&2; return 1; }; done
}
if guard; then :; elif [ -n "${DRY_RUN:-}" ]; then echo "  (the guard refuses now; the lines below run only after the PI runs REGISTER_HOLIDAY.sh)"
else die "refused: entry '$V' is not registered for blind scoring (cruxvault/results/t434/final/REGISTER_HOLIDAY.sh is the PI's); nothing submitted"; fi
[ -n "${DRY_RUN:-}" ] || [ -z "${CORE_STRIDE:-}" ] || remote "grep -q CORE_STRIDE $PKIT/slurm/t434/core_job.sh" || die "CORE_STRIDE is set, and $PKIT/slurm/t434/core_job.sh does not read it"
[ -n "${DRY_RUN:-}" ] || remote "test -s $PKIT/slurm/t434/core_job.sh && test -s $BKIT/slurm/t434/fusion_job.sh && test -s $TB/measurements.tsv && test -s $EV" \
  || die "a kit ($PKIT, $BKIT), the blind tables or the evaluation set is missing on Fir"
stage
[ -n "${DRY_RUN:-}" ] || remote "mkdir -p $W/store_view/$RECIPE_RUN $W/cores_late $W/entry && cp $HB/targets.tsv $W/targets.tsv \
  && ln -sfn $HB/cores/$RUN/ens_arithmetic $W/store_view/$RECIPE_RUN/ens_arithmetic && ln -sfn $RIDGE_W/cores_late/_ridge $W/cores_late/_ridge"

chk=$(jobid t434_h_blind_avgcheck); [ -n "$chk" ] || [ -n "${DRY_RUN:-}" ] || die "run 'submit_holiday_blind.sh shared' first"
dep=$(livedep "${AFTER:-}" "$chk")
rd=$(q ${N}_rundir - 1 1:00:00 4000M "$([ -n "$dep" ] && echo "afterany$dep" || echo -)" - "$JOB" rundir "$PKIT" "$SRC" "$BAVG" "$HB/runs/$RUN" "$SEEDS")
ridge=$(livedep "$(jobid t434_h_blind_ridge_p2)")
chain() {  # suffix core-time first-dependency
  local sfx=$1 ct=$2 first=$3 cores="" s id
  for s in ${SEEDS//,/ }; do
    id=$(q ${N}_core_s$s$sfx "0-$((G3 - 1))" 3 "$ct" 12000M "$first" "$CENV" \
      "$JOB" multi 3 $NT "$PKIT/slurm/t434/core_job.sh" predict "$PKIT" "$HB/runs/$RUN/seed$s" blind all "$HB/targets.tsv" "$HB/cores" "$TB" "$EV" "$FREEZE" "$LOOK")
    cores="$cores:$id"
  done
  local m b e bt=6:00:00; [ -z "$sfx" ] || bt=${P2_TIME:-6:00:00}   # P2_TIME: blend and entry limit of the second pass
  m=$(q ${N}_mean$sfx - 2 4:00:00 8000M "afterany$cores" - "$BKIT/slurm/t434/core_job.sh" mean "$BKIT" "$HB/cores" "$RUN" "$SEEDS" blind arithmetic)
  b=$(q ${N}_blend$sfx "0-$((G9 - 1))" 4 "$bt" 16000M "afterany:$m$ridge" "STEPS=blend LOOK=$LOOK KIT=$BKIT FUSED=$W/cores_late WEIGHT=$WEIGHT TABLES=$TABLES" \
    "$JOB" multi 9 $NT "$BKIT/slurm/t434/fusion_job.sh" "$W/store_view" "$RECIPE_RUN" blind all "$W/targets.tsv")
  e=$(q ${N}_entry$sfx "0-$((G3 - 1))" 5 "$bt" 20000M "afterany:$b" "LOOK=$LOOK AVGCTL=$AVGCTL" "$JOB" multi 3 $NT "$JOB" entry "$BKIT" "$W")
  q ${N}_collect$sfx - 2 1:00:00 8000M "afterany:$e" "LOOK=$LOOK" "$JOB" collect "$BKIT" "$W"
}
G3=$(((NT + 2) / 3)); G9=$(((NT + 8) / 9))   # array tasks at 3 and at 9 targets per task (queue cap)
c1=$(chain "" "$(x3 "${CORE_T1:-8:00:00}")" "afterok:$rd")
c2=$(chain _p2 "$(x3 "${CORE_T2:-4:00:00}")" "afterany:$c1")
q ${N}_tidy - 1 0:30:00 4000M "afterany:$c2:$rd" - "$JOB" tidy "$BKIT" "$W" "$HB/runs/$RUN" "$HB/cores/$RUN" >/dev/null
[ -n "${DRY_RUN:-}" ] && exit 0
ids=$(awk -F'\t' -v n="$N" 'NR>1 && index($1, n "_") == 1 && $1 !~ /_rundir$/{printf "%sfir:%s", s, $3; s=","}' "$LEDGER")
for l in "${LOOKS[@]}"; do (cd "$REPO" && "$PY" -m tools.t434.prereg update --look "$l" --job-ids "$ids" --status submitted) >/dev/null || echo "WARNING: prereg update --look $l failed; run it by hand" >&2; done
echo "entry '$V' queued. Commit cruxvault/results/t434/prereg/LOOKS.tsv and $LEDGER, then push."
