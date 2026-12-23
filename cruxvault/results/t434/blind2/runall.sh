#!/bin/bash
# t434 C23 blind entry 2: recipe v2 (../recipe/recipe_v2.json, sha256 ebd720fa...) on EIC blind
# MOESM2 and MOESM4, train+val model the retrained train+val model seeds 0-2, 51 targets (targets.tsv, from
# `python -m tools.t434.fusion targets --split blind`). Submitter: slurm/t434/submit_blind.sh. Job
# bodies: slurm/t434/core_job.sh, slurm/t434/fusion_job.sh, blind_job.sh. Decisions: DECISIONS.md.
#
#   bash runall.sh            (no arguments; skips what exists; never resubmits a name recorded in
#                              JOBS.tsv; prints WAITING/PENDING/REGISTER and exits 0 while a person
#                              or a job is needed; STOP exits 1)
#   bash runall.sh --status   the step reached, then one line per JOBS.tsv job; exits 0
#
# Order (each step runs only after the one before it is done):
#   P1 kit     T434C23b on Nibi, T434C23 on Fir (tools/onion_kit/push_kit.sh when absent). A kit
#              is never refreshed in place; T434C23b is a new kit, pushed 2026-12-15 before any
#              blind prediction existed, to carry the Average base-view fix (D44, D49).
#              push_kit.sh makes `wheels` and `.kit_stamp` AFTER rsync, and rsync deletes
#              both when it runs again, so a push that fails mid-rsync leaves the kit
#              without them and the job dies in pip (Nibi 30447688). Check the kit's top
#              level against a working kit after any push, not just the files you expect.
#   R  ridge   Fir t434_b2_ridge (training rows only; no look): submitted right after the kit,
#              before the registration, so it overlaps the waits below
#   P2 ckpts   train+val ckpt.pt, run.json, DONE of seeds 0-2: Fir -> laptop -> Nibi (4 MB each;
#              the t406 E6 route), md5 checked (= ../base/runall.sh --verify-copy for the ckpts)
#   P3 Globus  the blind Average and the class-average training control, Fir -> Nibi, by the
#              Globus CLI on Fir (globus_move; task ids in GLOBUS.tsv; PENDING while a task runs)
#   P4 check   Nibi job t434_b2_prep_bavgcheck: digest of the blind Average (= Fir digest) and its
#              role check in blind mode against the blind tables under the train+val config
#              (nodedup rule); 0 conflicts
#   P5 rundirs Nibi jobs t434_b2_prep_rundir_s<k>: runs_t434/base_mm_nd_trainval_blindavg/seed<k>,
#              the checkpoint with average_h5 -> the blind Average (tools/t399/blind_run_dir.py)
#   P6 freeze  WAITING until FREEZE.md names the 3 blindavg runs (text: FREEZE_ADDITION.md)
#   1  order   order.py check; REGISTER (the commands in REGISTRATION.md) until it passes
#   2  gate    submit_blind.sh gate (gate_open_utc), then commit and push LOOKS.tsv (by a person)
#   3  stamp   submit_blind.sh stamp (the look check made on the laptop -> Nibi gate stamps)
#   4  probe   submit_blind.sh probe (seed 0, C05M17, every chromosome, 24 h limit)
#   5  cores   from the probe: plan.tsv; STOP if the projection is above CAP; else cores + mean
#   6  ridge   the Fir ridge folder -> Nibi by the Globus CLI (globus_move), then a file count
#   7  blend   once the mean is COMPLETED; 8 entry once the blend ended; 9 collect after the entry
#   10 pull    board/ (board_stats.tsv, board_moesm2.tsv, board_moesm4.tsv, nmse.tsv, SUMMARY.md),
#              cost.tsv, MANIFEST.tsv; then the foreman sets result_path and status reported
# ssh exit 69/255: the tunnel is down; run `hpc up <cluster>`.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
HERE=$(pwd)
REPO=$(cd ../../../.. && pwd)
PY=${PY:-/Users/mforooz/miniforge3/envs/candii/bin/python}
SB="bash $REPO/slurm/t434/submit_blind.sh blind2"
# FILL AFTER THE RETRAIN, three lines. A new kit (the recipe v2 job body and the recipe file),
# the retrained train+val run, and the rebuilt blind Average. The run name must differ from
# entry 1's, so that no core job name repeats one already in a JOBS.tsv.
KITID=${KITID:-T434C24}                       # FILL: push a new kit; never refresh one in place
TVNAME=${TVNAME:-base_mm_nd_trainval_r2}      # FILL: the retrained train+val run
BAVGNAME=${BAVGNAME:-eic_v1_3_nd_trainval_r2_blind_average.h5}   # FILL: the rebuilt Average
KIT=/project/def-maxwl/mforooz/onion_kit/$KITID
# The Fir side may use another kit and another run folder: Fir /project is at its file limit, so
# the final models and the kit that trained them stay where they are (slurm/t434/submit_finalblind.sh
# sets these). Defaults keep the one-kit, same-path layout of entry 1.
KITID_FIR=${KITID_FIR:-$KITID}
KIT_FIR=/project/def-maxwl/mforooz/onion_kit/$KITID_FIR
export KIT_FIR
O=/project/def-maxwl/mforooz/ONION
TV=$O/runs_t434/$TVNAME
TV_FIR=${TV_FIR:-$TV}                         # where Fir holds the trained seeds
BA=$O/runs_t434/${TVNAME}_blindavg
AUX=/scratch/mforooz/t434/aux
BAVG=$AUX/$BAVGNAME
# class-average training control, rebuilt on tables eic_v1_7_acc34of34 (D281; Fir job 12318307).
# Exported: submit_blind.sh passes it to blind_job.sh entry, whose default is the eic_v1_3 file.
export AVGCTL=${AVGCTL:-/scratch/mforooz/t434/final/avg_control_v17.h5}
export TABLES_BLIND=${TABLES_BLIND:-/scratch/mforooz/t399/blind/tables/eic_v1_3_blind_t399_cap50M}
export FREEZE=${FREEZE:-/scratch/mforooz/t399/blind/eval_tv_cap50M/FREEZE.md}
W=/scratch/mforooz/t434/blind2
RIDGE=$W/cores_late/_ridge/${RECIPE_RUN:-base_mm_nd_trainval}/blind   # the name submit_blind.sh writes under
GATE_DIR=/scratch/mforooz/t434/gate
# Stop threshold on the PROJECTION, not a reservation. One clean pass caps at 4,198 CPU-h
# (prediction 3,366, ridge 383, render and score 306, probe 48, blend 102, seed mean 8, prep 5,
# collect 2). The projection below uses the MEASURED probe cost, which came to about 2,100 for
# entry 1, so this stops a runaway without stopping a normal pass. Raise it only on a PI ruling.
CAP=2600
NT=$(($(wc -l < targets.tsv) - 1))
# expected CPU-h of the stages after the cores (plan C23: fusion 70, render and score 60);
# the ridge estimate is C22's (valboard/runall.sh FUSION_EST, ~3 CPU-h per genome-wide target)
RIDGE_EST=153; BLEND_EST=15; ENTRY_EST=60; OTHER_EST=12
export PYTHONPATH="$REPO/src:$REPO"
EXCL_NIBI=c321,c156,m4,c626,c630,c633,c666,c635,c649,c632,c644,c645,c685,c503,c506,c507,c508,c509,c516,c525,m3

remote() {
  local rc=0
  ssh -o BatchMode=yes "$1" "$2" </dev/null 2>/dev/null || rc=$?
  if [ "$rc" = 69 ] || [ "$rc" = 255 ]; then
    echo "ssh $1 exited $rc: the tunnel is down. Run 'hpc up $1', then rerun." >&2; exit "$rc"
  fi
  return "$rc"
}
jobid() { [ -f JOBS.tsv ] && awk -F'\t' -v k="$1" 'NR>1 && $1==k{print $3}' JOBS.tsv | tail -1 || true; }
states() { { remote "$1" "squeue -h -j $2 -o %T" || true; remote "$1" "sacct -S 2026-12-14 -j $2 -X -n -o State%20" || true; } | tr -s ' \n' ' '; }
live() { case "$1" in *PENDING*|*RUNNING*|*REQUEUED*|*CONFIGURING*|*COMPLETING*) return 0 ;; esac; return 1; }
ended_ok() { case "$1" in *COMPLETED*) ! live "$1" ;; *) return 1 ;; esac; }
hms() { awk -v s="$1" 'BEGIN{printf "%d:%02d:%02d", s/3600, (s%3600)/60, s%60}'; }
sub_prep() {  # name cpus mem time -- final_job.sh args (non-blind preparation on Nibi)
  local name=$1 cpus=$2 mem=$3 tl=$4; shift 5
  [ -z "$(jobid "$name")" ] || return 0
  local cap; cap=$(awk -v c="$cpus" -v t="$tl" 'BEGIN{split(t, p, ":"); x = c * (p[1] + p[2] / 60 + p[3] / 3600); printf "%d", (x == int(x)) ? x : int(x) + 1}')
  (cd "$REPO" && "$PY" -m tools.t434.budget gate --add "$cap") >&2 || { echo "budget gate refused $name" >&2; exit 1; }
  local j; j=$(remote nibi "mkdir -p $W/logs && sbatch --parsable --account=def-maxwl --gres=none --export=ALL --exclude=$EXCL_NIBI --job-name=$name --cpus-per-task=$cpus --mem=$mem --time=$tl --output=$W/logs/%x_%j.out $KIT/slurm/t406/final_job.sh $*")
  j=${j%%;*}; [[ "$j" =~ ^[0-9]+$ ]] || { echo "sbatch gave no id for $name: $j" >&2; exit 1; }
  [ -f JOBS.tsv ] || printf 'name\tcluster\tjob_id\tarray\tcpus\ttime_limit\tcpu_h_cap\tsubmitted_utc\n' > JOBS.tsv
  printf '%s\tnibi\t%s\t\t%s\t%s\t%s\t%s\n' "$name" "$j" "$cpus" "$tl" "$cap" "$(date -u +%Y-%m-%dT%H:%M:%SZ)" >> JOBS.tsv
  echo "$name $j"
}

if [ "${1:-}" = --status ]; then
  if (cd "$REPO" && "$PY" "$HERE/order.py" check >/dev/null 2>&1); then r="registered and pushed"; else r="not registered (order check refuses; no blind job may run)"; fi
  echo "blind2: looks blind2_moesm2, blind2_moesm4: $r"
  if [ ! -s JOBS.tsv ]; then echo "blind2: no job recorded"; exit 0; fi
  tail -n +2 JOBS.tsv | while IFS=$'\t' read -r name cl id arr _c _t cap sub; do
    s=$(ssh -o BatchMode=yes "$cl" "sacct -S 2026-12-14 -j $id -X -n -o State%20 | sort | uniq -c | tr -s ' ' | paste -sd' ' -" </dev/null 2>/dev/null) \
      || s="UNKNOWN (ssh to $cl failed: run 'hpc up $cl')"
    echo "blind2 $name $cl $id array=$arr cap=$cap submitted=$sub: ${s:-not in sacct yet}"
  done
  exit 0
fi
[ $# -eq 0 ] || { echo "usage: runall.sh [--status]" >&2; exit 2; }
[ "$NT" = 51 ] && [ "$(awk -F'\t' 'NR==2{print $1}' targets.tsv)" = C05M17 ] || { echo "targets.tsv: want 51 rows, C05M17 first" >&2; exit 1; }

# globus_move <label> <path> [--recursive]: Fir -> Nibi, the same path on both, with the Globus CLI
# on the Fir login node (~/globus_cli_env; the PI logged in and consented once, D150). The task id
# goes to GLOBUS.tsv, so a rerun reads the same task and never submits a second one. Returns when
# the task SUCCEEDED; prints PENDING and exits 0 while it is active after one 25-minute wait;
# STOP on a failed task. If the CLI has no session, prints WAITING for a person, as before.
GLOBUS_FIR=8dec4129-9ab4-451d-a45f-5b4b8471f7a3
GLOBUS_NIBI=07baf15f-d7fd-4b6a-bf8a-5b5ef2e229d3
GCLI="source ~/globus_cli_env/bin/activate &&"
globus_move() {
  local label=$1 path=$2 rec=${3:-} t st
  t=$(awk -F'\t' -v k="$label" '$1==k{print $2}' GLOBUS.tsv 2>/dev/null | tail -1 || true)
  if [ -z "$t" ]; then
    t=$(remote fir "$GCLI globus transfer $GLOBUS_FIR:$path $GLOBUS_NIBI:$path $rec --sync-level checksum --verify-checksum --label 't434 blind2 $label' --jq task_id --format unix" || true)
    [[ "$t" =~ ^[0-9a-f-]{36}$ ]] || { echo "WAITING: Globus fir:$path -> nibi:$path (the Globus CLI on Fir gave no task: '$t'; a person runs 'globus login' on Fir or moves it)"; exit 0; }
    printf '%s\t%s\t%s\t%s\n' "$label" "$t" "$path" "$(date -u +%Y-%m-%dT%H:%M:%SZ)" >> GLOBUS.tsv
    echo "globus $label: task $t"
  fi
  remote fir "$GCLI globus task wait $t --timeout 1500 --polling-interval 60" >/dev/null || true
  st=$(remote fir "$GCLI globus task show $t --jq status --format unix" || true)
  case "$st" in
    SUCCEEDED) return 0 ;;
    ACTIVE) echo "PENDING globus $label (task $t)"; exit 0 ;;
    *) echo "STOP: globus task $t ($label) is '$st'" >&2; exit 1 ;;
  esac
}

# P1 kit
for h in nibi fir; do
  if [ "$h" = fir ] && [ "$KITID_FIR" != "$KITID" ]; then   # an existing Fir kit: never pushed here
    remote fir "test -s $KIT_FIR/slurm/t434/fusion_job.sh" || { echo "STOP: fir:$KIT_FIR has no fusion_job.sh" >&2; exit 1; }
    continue
  fi
  remote "$h" "test -f $KIT/cruxvault/results/t434/blind2/blind_job.sh" || (cd "$REPO" && bash tools/onion_kit/push_kit.sh --cluster "$h" $KITID) >&2
done
# R ridge on Fir: training rows only, no look
[ -n "$(jobid t434_b2_ridge)" ] || $SB ridge
# P2 checkpoints (small files; never a dataset)
for s in 0 1 2; do
  a=$(remote fir "md5sum $TV_FIR/seed$s/ckpt.pt" | awk '{print $1}')
  b=$(remote nibi "md5sum $TV/seed$s/ckpt.pt 2>/dev/null" | awk '{print $1}' || true)
  if [ -z "$a" ]; then echo "STOP: fir:$TV_FIR/seed$s/ckpt.pt missing" >&2; exit 1; fi
  if [ "$a" != "$b" ]; then
    t=$(mktemp -d); rsync -a -e 'ssh -o BatchMode=yes' "fir:$TV_FIR/seed$s/ckpt.pt" "fir:$TV_FIR/seed$s/run.json" "fir:$TV_FIR/seed$s/DONE" "$t/"
    remote nibi "mkdir -p $TV/seed$s" >/dev/null; rsync -a -e 'ssh -o BatchMode=yes' "$t/" "nibi:$TV/seed$s/"; rm -rf "$t"
    b=$(remote nibi "md5sum $TV/seed$s/ckpt.pt" | awk '{print $1}')
    [ "$a" = "$b" ] || { echo "STOP: ckpt seed $s md5 differs after the copy" >&2; exit 1; }
    echo "copied ckpt seed $s to Nibi (md5 $a)"
  fi
done
# P2b the measurement-model track table the checkpoints' config names (129 kB; never a dataset).
# The seed copies above do not carry it, and without it every blind core dies on a missing file.
MMT=${MMT:-$O/runs_t434/mm_tracks_eic_v1_3_nd.tsv}
a=$(remote fir "md5sum $MMT" | awk '{print $1}')
b=$(remote nibi "md5sum $MMT 2>/dev/null" | awk '{print $1}' || true)
if [ -z "$a" ]; then echo "STOP: fir:$MMT missing" >&2; exit 1; fi
if [ "$a" != "$b" ]; then
  t=$(mktemp -d); rsync -a -e 'ssh -o BatchMode=yes' "fir:$MMT" "$t/"
  remote nibi "mkdir -p $(dirname $MMT)" >/dev/null
  rsync -a -e 'ssh -o BatchMode=yes' "$t/$(basename $MMT)" "nibi:$MMT"; rm -rf "$t"
  b=$(remote nibi "md5sum $MMT" | awk '{print $1}')
  [ "$a" = "$b" ] || { echo "STOP: the track table md5 differs after the copy" >&2; exit 1; }
  echo "copied the measurement-model track table to Nibi (md5 $a)"
fi
# P3 Globus (a person)
miss=""
remote nibi "test -s $BAVG" || miss="$miss fir:$BAVG (9.3 GB)"
remote nibi "test -s $AVGCTL" || miss="$miss fir:$AVGCTL (13.1 GB)"
if [ -n "$miss" ]; then
  remote nibi "test -s $BAVG" || { remote fir "test -s $BAVG && test -s $BAVG.digest.json" || { echo "STOP: fir:$BAVG or its digest is missing" >&2; exit 1; }
    remote nibi "mkdir -p $AUX" >/dev/null; globus_move blind_average "$BAVG"; }
  remote nibi "test -s $AVGCTL" || { remote nibi "mkdir -p $(dirname $AVGCTL)" >/dev/null; globus_move avg_control "$AVGCTL"; }
fi
# P4 blind Average check (non-blind: the Average and the blind tables' metadata)
if [ -z "$(jobid t434_b2_prep_bavgcheck)" ]; then
  remote fir "cat $BAVG.digest.json" > fir_blind_average.digest.json
  # $W is made by the first submitted job; this copy runs before any of them, so make it here too
  remote nibi "mkdir -p $W/logs" >/dev/null
  rsync -a -e 'ssh -o BatchMode=yes' fir_blind_average.digest.json "nibi:$W/fir_blind_average.digest.json"
  sub_prep t434_b2_prep_bavgcheck 2 8000M 1:00:00 -- avgtool "$KIT" "$KIT" \
    "'digest --average $BAVG --out $W/nibi_blind_average.digest.json'" \
    "'check --tables $TABLES_BLIND --config $KIT/tools/minicandi/configs/t434/$TVNAME.json --mode blind --average $BAVG --out $W/rolecheck_blindavg.tsv'"
  echo "PENDING bavgcheck"; exit 0
fi
s=$(states nibi "$(jobid t434_b2_prep_bavgcheck)"); if live "$s"; then echo "PENDING bavgcheck"; exit 0; fi
if [ ! -s rolecheck_blindavg.tsv ]; then
  remote nibi "cmp -s $W/fir_blind_average.digest.json $W/nibi_blind_average.digest.json" \
    || { echo "STOP: blind Average digest on Nibi differs from Fir (or the check failed: $s)" >&2; exit 1; }
  rsync -a -e 'ssh -o BatchMode=yes' "nibi:$W/rolecheck_blindavg.tsv" rolecheck_blindavg.tsv
fi
# The gate (D39, 2026-12-15). Every summed-but-unexpected row must be a one-for-one swap inside one
# experiment: its experiment accession must also appear on that track's expected-but-not-summed
# side. Anything else stops the run. A row only on the not-summed side is information, not a fault:
# the undeduplicated base-view rule leaves 10 DNase-seq base views unsummed by design.
# SPLIT_CHECK.md holds the stronger check this rests on: all 338 summed rows are train or val.
awk -F'\t' 'NR>1 && $3+0 > 0 {
       n = split($4, u, ","); m = split($6, e, ",")
       for (i = 1; i <= n; i++) {
         split(u[i], a, "."); ok = 0
         for (j = 1; j <= m; j++) { split(e[j], b, "."); if (a[1] == b[1]) ok = 1 }
         if (!ok) { print "track " $1 ": " u[i] " was summed and is not a swap of any row this track expects"; bad++ }
       }
     }
     END{ exit (bad == 0) ? 0 : 1 }' rolecheck_blindavg.tsv \
  || { echo "STOP: the blind Average fails the blind role check (rolecheck_blindavg.tsv); see the lines above and SPLIT_CHECK.md" >&2; exit 1; }
# P5 run dirs whose checkpoint reads the blind Average
if [ -z "$(jobid t434_b2_prep_rundir_s0)" ]; then
  for s in 0 1 2; do
    sub_prep t434_b2_prep_rundir_s$s 1 4000M 0:30:00 -- rundir "$KIT" "$KIT" "$TV/seed$s" "$BAVG" "$BA/seed$s"
  done
  echo "PENDING rundirs"; exit 0
fi
for s in 0 1 2; do
  st=$(states nibi "$(jobid t434_b2_prep_rundir_s$s)"); if live "$st"; then echo "PENDING rundir s$s"; exit 0; fi
  remote nibi "test -s $BA/seed$s/SOURCE.md" || { echo "STOP: rundir s$s ended '$st' without SOURCE.md" >&2; exit 1; }
done
# P6 freeze file (written only by a person under the PI's approval)
if [ ! -s FREEZE_ADDITION.md ]; then
  { echo "## Added $(date -u +%Y-%m-%d): t434 blind entry 1 (C23)"; echo
    echo "Recipe v2 (cruxvault/results/t434/recipe/recipe_v2.json, sha256 ebd720fa...) with the train+val model, looks blind2_moesm2 and blind2_moesm4 (cruxvault/results/t434/prereg/LOOKS.tsv). One blind prediction pass per seed; chosen on validation only."
    echo; echo "Frozen runs (may read blind data from this eval set):"
    for s in 0 1 2; do
      echo "- $BA/seed$s (blind-Average ckpt.pt sha256 $(remote nibi "sha256sum $BA/seed$s/ckpt.pt" | awk '{print $1}'))"
    done; } > FREEZE_ADDITION.md
fi
for s in 0 1 2; do
  remote nibi "grep -qF '$BA/seed$s' $FREEZE" || { echo "WAITING: append FREEZE_ADDITION.md to nibi:$FREEZE (a person, under the PI's approval)"; exit 0; }
done
# 1 registration
if ! (cd "$REPO" && "$PY" "$HERE/order.py" check); then
  echo "REGISTER: run the two commands of REGISTRATION.md on the umbrella branch, push it, then rerun"; exit 0
fi
# 2 gates
if (cd "$REPO" && "$PY" -c 'import sys; from tools.t434 import prereg as PR
rows = PR.read_looks(PR.ROOT)
sys.exit(0 if any(PR._row(rows, l)["gate_open_utc"] in ("", "-") for l in sys.argv[1:]) else 1)' blind2_moesm2 blind2_moesm4); then
  $SB gate; exit 0
fi
# 3 stamps (needs the gate rows on origin; core stamp refuses otherwise)
for l in blind2_moesm2 blind2_moesm4; do
  remote nibi "test -s $GATE_DIR/$l.json" || { $SB stamp; break; }
done
# 4 probe
PNAME=t434_core_${TVNAME}_blindavg_s0_blind_probe
if [ -z "$(jobid $PNAME)" ]; then $SB probe; echo "PENDING probe"; exit 0; fi
PID=$(jobid $PNAME)
used() {
  local cl ids t=0 x
  for cl in nibi fir; do
    ids=$(awk -F'\t' -v c="$cl" 'NR>1 && $2==c{printf "%s%s", s, $3; s=","}' JOBS.tsv)
    [ -n "$ids" ] || continue
    x=$(remote "$cl" "sacct -j $ids -X -n -P -o ElapsedRaw,AllocCPUS" | awk -F'|' '{t += $1 * $2 / 3600} END {printf "%.1f", t}')
    t=$(awk -v a="$t" -v b="$x" 'BEGIN{printf "%.1f", a + b}')
  done
  echo "$t"
}
# 5 cores, from the probe
if [ -z "$(jobid t434_core_${TVNAME}_blindavg_s1_blind)" ]; then
  s="$(states nibi "$PID")"; if live "$s"; then echo "PENDING $PID (probe)"; exit 0; fi
  if [ ! -s probe.tsv ]; then
    { printf 'job\tstate\telapsed_s\tcpus\tcpu_h\tmax_rss\n'
      remote nibi "sacct -j $PID -n -P -o JobID,State,ElapsedRaw,AllocCPUS,MaxRSS" | awk -F'|' -v id="$PID" '
        $1 == id"_0" {st = $2; e = $3; a = $4} $1 == id"_0.batch" {m = $5}
        END {printf "%s_0\t%s\t%d\t%d\t%.3f\t%s\n", id, st, e, a, e * a / 3600, m}'; } > probe.tsv
  fi
  read -r PST PE PCH PRSS <<< "$(awk -F'\t' 'NR==2{print $2, $3, $5, $6}' probe.tsv)"
  case "$PST" in COMPLETED*) ;; *) echo "STOP: probe $PID ended $PST (nibi:$W/logs)" >&2; exit 1 ;; esac
  read -r RSSMB CC <<< "$(awk -v r="$PRSS" 'BEGIN{u = substr(r, length(r)); v = r + 0;
    mb = (u == "K") ? v / 1024 : (u == "G") ? v * 1024 : (u == "M") ? v : v / 1048576;
    c = (mb <= 6000) ? 2 : int(mb / 0.75 / 4000) + 1; printf "%d %d", mb, c}')"
  [ "$CC" -le 4 ] || { echo "STOP: probe MaxRSS $RSSMB MB needs $CC CPUs (> 4)" >&2; exit 1; }
  CT=$(hms "$(awk -v e="$PE" 'BEGIN{x = 1.25 * e + 600; printf "%d", int((x + 299) / 300) * 300}')")
  SPENT=$(used)
  PROJ=$(awk -v p="$PCH" -v sp="$SPENT" -v n=$((3 * NT - 1)) -v r=$RIDGE_EST -v b=$BLEND_EST -v e=$ENTRY_EST -v o=$OTHER_EST \
    'BEGIN{printf "%.1f", sp + p * n + r + b + e + o}')
  { printf 'probe_cpu_h\t%s\nprobe_elapsed_s\t%s\nprobe_max_rss_mb\t%s\n' "$PCH" "$PE" "$RSSMB"
    printf 'core_cpus\t%s\ncore_mem\t%sM\ncore_time\t%s\nmean_time\t4:00:00\n' "$CC" $((CC * 4000)) "$CT"
    printf 'blend_time\t1:00:00\nentry_time\t1:30:00\nridge_time\t1:15:00\n'
    printf 'spent_cpu_h\t%s\nexpected_total_cpu_h\t%s\ncap_cpu_h\t%s\n' "$SPENT" "$PROJ" $CAP; } > plan.tsv
  awk -v a="$PROJ" -v c=$CAP 'BEGIN{exit !(a <= c)}' \
    || { echo "STOP: expected total $PROJ CPU-h > cap $CAP (probe $PCH CPU-h per core); nothing more submitted" >&2; exit 1; }
  $SB cores
  $SB mean
  echo "PENDING cores and mean submitted"; exit 0
fi
# 6 ridge files on Nibi (Globus, a person)
MID=$(jobid t434_b2_mean)
ms="$(states nibi "$MID")"
if live "$ms"; then echo "PENDING cores/mean ($(awk -F'\t' 'NR>1 && $2=="nibi"{printf "%s ", $3}' JOBS.tsv))"; exit 0; fi
ended_ok "$ms" || { echo "STOP: core mean $MID ended '$ms'" >&2; exit 1; }
RS=$(states fir "$(jobid t434_b2_ridge)")
if live "$RS"; then echo "PENDING ridge on Fir"; exit 0; fi
nf=$(remote fir "ls $RIDGE/pred/full/counts/*.h5 $RIDGE/rows/fail_*.txt 2>/dev/null | wc -l" | tr -d ' ')
[ "${nf:-0}" -ge "$NT" ] || { echo "STOP: Fir ridge holds ${nf:-0} of $NT targets (ridge ended '$RS')" >&2; exit 1; }
nn=$(remote nibi "ls $RIDGE/pred/full/counts/*.h5 $RIDGE/rows/fail_*.txt 2>/dev/null | wc -l" | tr -d ' ')
if [ "${nn:-0}" -lt "$nf" ]; then
  remote nibi "mkdir -p $RIDGE" >/dev/null
  globus_move ridge "$RIDGE/" --recursive
  nn=$(remote nibi "ls $RIDGE/pred/full/counts/*.h5 $RIDGE/rows/fail_*.txt 2>/dev/null | wc -l" | tr -d ' ')
  [ "${nn:-0}" -ge "$nf" ] || { echo "STOP: Globus ended, but Nibi holds ${nn:-0} of $nf ridge files" >&2; exit 1; }
fi
# 7 blend, 8 entry, 9 collect
step() {  # name mode prev
  local n=$1 m=$2 p=$3 ps
  if [ -z "$(jobid "$n")" ]; then
    if [ -n "$p" ]; then ps=$(states nibi "$(jobid "$p")"); live "$ps" && { echo "PENDING $p"; exit 0; }; fi
    $SB "$m"; echo "PENDING $m submitted"; exit 0
  fi
}
step t434_b2_blend blend ""
step t434_b2_entry entry t434_b2_blend
step t434_b2_collect collect t434_b2_entry
CID=$(jobid t434_b2_collect); cs=$(states nibi "$CID")
if live "$cs"; then echo "PENDING collect $CID"; exit 0; fi
ended_ok "$cs" || { echo "STOP: collect $CID ended '$cs'" >&2; exit 1; }
# 10 pull, cost, manifest
mkdir -p board
for f in board_stats.tsv board_moesm2.tsv board_moesm4.tsv nmse.tsv SUMMARY.md; do
  [ -s "board/$f" ] || rsync -a -e 'ssh -o BatchMode=yes' "nibi:$W/entry/$f" "board/$f"
done
awk -F'\t' '$2=="all_published"' board/board_stats.tsv
if live "$(states nibi "$(awk -F'\t' 'NR>1 && $2=="nibi"{printf "%s%s", s, $3; s=","}' JOBS.tsv)")"; then echo "PENDING (cost after every job ends)"; exit 0; fi
if [ ! -s cost.tsv ]; then
  { printf 'cluster\tjob\tname\tstate\telapsed_s\tcpus\tcpu_h\n'
    for cl in nibi fir; do
      ids=$(awk -F'\t' -v c="$cl" 'NR>1 && $2==c{printf "%s%s", s, $3; s=","}' JOBS.tsv)
      [ -n "$ids" ] && remote "$cl" "sacct -j $ids -X -n -P -o JobID,JobName,State,ElapsedRaw,AllocCPUS" | \
        awk -F'|' -v c="$cl" '{printf "%s\t%s\t%s\t%s\t%d\t%d\t%.3f\n", c, $1, $2, $3, $4, $5, $4 * $5 / 3600}'
    done; } > cost.tsv
fi
find . -type f ! -name MANIFEST.tsv ! -name '*.pyc' | LC_ALL=C sort | while read -r f; do
  printf '%s\t%s\n' "${f#./}" "$(shasum -a 256 "$f" | cut -d' ' -f1)"; done > MANIFEST.tsv
echo "blind2: done ($(awk -F'\t' 'NR>1{t+=$7} END{printf "%.1f", t}' cost.tsv) CPU-h). Foreman: prereg update --look <each> --result-path cruxvault/results/t434/blind2/board --status reported"
