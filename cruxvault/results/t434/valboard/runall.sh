#!/bin/bash
# t434 C22: recipe v1 (../recipe/recipe_v1.json) on the genome-wide EIC validation board (Fir).
# Set: 45 validation experiments; 43 recipe tracks (targets.tsv, = ../valpilot/targets.tsv) on the
# train-only twin base_mm_nd_trainonly, seeds 0-2; C34M02, C50M02 filled with the round-1 Average
# (entry.tsv, DECISIONS.md). Submitter: slurm/t434/submit_valboard.sh. Job body: valboard_job.sh.
#
#   bash runall.sh            (no arguments; skips what exists; never resubmits a name recorded in
#                              JOBS.tsv; prints PENDING <ids> and exits 0 while a job lives)
#   bash runall.sh --status   one line per JOBS.tsv job (name, id, state); exits 0
#
# Steps:
#   0. fits    fits/ from ../arms/fork8/grid (make_fits.py) when absent; kit T434C22b pushed when
#              absent on Fir (never refreshed)
#   1. probe   core of seed 0, C02M22, every chromosome (kit T434C8), 2 CPUs; a 25-min check
#   2. stage A once the probe is finished: probe.tsv (sacct), plan.tsv. CPUs 2, or more when the
#              probe MaxRSS is above 0.75 x 8000 MB (STOP above 4 CPUs). Core time = 1.25 x the
#              probe elapsed + 10 min. STOP if the expected total (probe CPU-h x 128 + estimates)
#              or the measured use plus the worst case of stage A (tasks x CPUs x time) is above
#              CAP. Else `submit_valboard.sh cores`: seeds 0, 1, 2 one after another, then the mean.
#   2b. stage B once the mean is COMPLETED: STOP if the measured use plus the worst case of stage B
#              (B_WORST_FIXED) is above CAP; else `submit_valboard.sh board`: fusion, entry, collect.
#   3. pull    once t434_vb_collect is COMPLETED: board files of entry_v1, entry_v1_43 and
#              earlier_avgfill (the t390 1-of-11 entry with the same 2 Average fills) -> board/, ridge fail records -> board/fusion_fails.txt
#   4. board   valboard.py -> row_validation.json, VALBOARD.md (MOESM6 pulled to ~/.cache)
#   5. cost    sacct over every JOBS.tsv id once none lives -> cost.tsv; MANIFEST.tsv
# ssh exit 69/255: the tunnel is down; run `hpc up fir`.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
REPO=$(cd ../../../.. && pwd)
PY=${PY:-/Users/mforooz/miniforge3/envs/candii/bin/python}
H=fir
KITID=T434C22b   # retry 1; T434C22 holds the first job bodies, unused
KIT=/project/def-maxwl/mforooz/onion_kit/$KITID
W=/scratch/mforooz/t434/valboard
ENTRY=$W/entry_v1
FUSED=$W/cores_late
CAP=1200
FUSION_EST=130   # expected: pilot ridge 160-280 s at 6 CPUs on 14 % of the genome (fork8 logs) -> ~3 CPU-h x 43
ENTRY_EST=70     # expected: t390 validation convert+score 4.5 min at 13 CPUs; render ~1 min -> ~1.5 CPU-h x 45
OTHER_EST=12     # expected: mean (2 CPUs, < 4 h), collect, progress checks
FUSION_TIME=1:15:00   # 1.5 x the ~50 min a genome-wide task takes (fork 8 probe 419 s on 14 % of the genome)
ENTRY_TIME=0:45:00    # materialize ~1 min + score ~5 min (t390), with room for I/O
# stage B worst case = tasks x CPUs x time: fusion 43 x 6 x 1.25 h (323) + entry 45 x 5 x 0.75 h (169)
# + 2 progress checks (1 each) + collect 2 x 0.5 h (1)
B_WORST_FIXED=495
PUB=$HOME/.cache/candii/t434_valboard/13059_2023_2915_MOESM6_ESM.csv
PUB_FIR=/project/def-maxwl/mforooz/ONION/eic/published/13059_2023_2915_MOESM6_ESM.csv
export PYTHONPATH="$REPO/src:$REPO"

remote() {
  local rc=0
  ssh -o BatchMode=yes "$H" "$1" </dev/null 2>/dev/null || rc=$?
  if [ "$rc" = 69 ] || [ "$rc" = 255 ]; then
    echo "ssh $H exited $rc: the tunnel is down. Run 'hpc up $H', then rerun." >&2; exit "$rc"
  fi
  return "$rc"
}
jobid() { [ -f JOBS.tsv ] && awk -F'\t' -v k="$1" 'NR>1 && $1==k{print $3}' JOBS.tsv | tail -1 || true; }
states() { { remote "squeue -h -j $1 -o %T" || true; remote "sacct -S 2026-12-14 -j $1 -X -n -o State%20" || true; } | tr -s ' \n' ' '; }
live() { case "$1" in *PENDING*|*RUNNING*|*REQUEUED*|*CONFIGURING*|*COMPLETING*) return 0 ;; esac; return 1; }
hms() { awk -v s="$1" 'BEGIN{printf "%d:%02d:%02d", s/3600, (s%3600)/60, s%60}'; }

if [ "${1:-}" = --status ]; then
  if [ ! -s JOBS.tsv ]; then echo "valboard: no job recorded"; exit 0; fi
  tail -n +2 JOBS.tsv | while IFS=$'\t' read -r name cl id arr _c _t _cap sub; do
    s=$(ssh -o BatchMode=yes "$cl" "sacct -S 2026-12-14 -j $id -X -n -o State%20 | sort | uniq -c | tr -s ' ' | paste -sd' ' -" </dev/null 2>/dev/null) \
      || s="UNKNOWN (ssh to $cl failed: run 'hpc up $cl')"
    echo "valboard $name $cl $id array=$arr submitted=$sub: ${s:-not in sacct yet}"
  done
  exit 0
fi

[ "$(awk -F'\t' 'NR==2{print $1}' targets.tsv)" = C02M22 ] || { echo "targets.tsv row 0 is not C02M22" >&2; exit 1; }
# 0. fits and kit
if [ ! -s fits/loco_late.json ]; then (cd "$REPO" && "$PY" cruxvault/results/t434/valboard/make_fits.py) >&2; fi
if ! remote "test -f $KIT/cruxvault/results/t434/valboard/valboard_job.sh"; then
  (cd "$REPO" && bash tools/onion_kit/push_kit.sh --cluster fir $KITID) >&2
fi
# 1. probe
if [ -z "$(jobid t434_vb_core_s0_probe)" ]; then
  bash "$REPO/slurm/t434/submit_valboard.sh" probe
  echo "PENDING $(jobid t434_vb_core_s0_probe) (probe submitted)"; exit 0
fi
PID=$(jobid t434_vb_core_s0_probe)
# measured CPU-h of every recorded job (elapsed x CPUs; a running job counts its time so far)
used() {
  local ids; ids=$(awk -F'\t' 'NR>1{printf "%s%s", s, $3; s=","}' JOBS.tsv)
  remote "sacct -j $ids -X -n -P -o ElapsedRaw,AllocCPUS" | awk -F'|' '{t += $1 * $2 / 3600} END {printf "%.1f", t}'
}
fits_cap() { awk -v a="$1" -v c=$CAP 'BEGIN{exit !(a <= c)}'; }
# 2. stage A: cores and mean
if [ -z "$(jobid t434_vb_core_s0)" ]; then
  s="$(states "$PID")"
  if live "$s"; then echo "PENDING $PID (probe)"; exit 0; fi
  if [ ! -s probe.tsv ]; then
    { printf 'job\tstate\telapsed_s\tcpus\tcpu_h\tmax_rss\n'
      remote "sacct -j $PID -n -P -o JobID,State,ElapsedRaw,AllocCPUS,MaxRSS" | awk -F'|' -v id="$PID" '
        $1 == id"_0" {st = $2; e = $3; a = $4} $1 == id"_0.batch" {m = $5}
        END {printf "%s_0\t%s\t%d\t%d\t%.3f\t%s\n", id, st, e, a, e * a / 3600, m}'; } > probe.tsv
  fi
  read -r PST PE PCH PRSS <<< "$(awk -F'\t' 'NR==2{print $2, $3, $5, $6}' probe.tsv)"
  case "$PST" in COMPLETED*) ;; *) echo "probe $PID ended $PST (fir:$W/logs); nothing more submitted" >&2; exit 1 ;; esac
  # memory: the probe ran at 2 CPUs x 4000 MB. MaxRSS above 0.75 x 8000 MB raises the CPUs (4000 MB
  # each) to hold MaxRSS / 0.75; above 4 CPUs, STOP.
  read -r RSSMB CC <<< "$(awk -v r="$PRSS" 'BEGIN{u = substr(r, length(r)); v = r + 0;
    mb = (u == "K") ? v / 1024 : (u == "G") ? v * 1024 : (u == "M") ? v : v / 1048576;
    c = (mb <= 6000) ? 2 : int(mb / 0.75 / 4000) + 1; printf "%d %d", mb, c}')"
  if [ "$CC" -gt 4 ]; then
    echo "STOP: probe MaxRSS $RSSMB MB needs $CC CPUs at 4000 MB (> 4); nothing more submitted" >&2; exit 1
  fi
  CT=$(hms "$(awk -v e="$PE" 'BEGIN{x = 1.25 * e + 600; printf "%d", int((x + 299) / 300) * 300}')")
  SPENT=$(used)
  read -r A_WORST B_WORST PROJ <<< "$(awk -v p="$PCH" -v e="$PE" -v c="$CC" -v sp="$SPENT" \
    -v f=$FUSION_EST -v n=$ENTRY_EST -v o=$OTHER_EST -v bw=$B_WORST_FIXED 'BEGIN{
      split("'"$CT"'", t, ":"); h = t[1] + t[2] / 60 + t[3] / 3600
      aw = 128 * c * h + 1 + 2 * 4; printf "%.1f %.1f %.1f", aw, bw, sp + p * 128 * c / 2 + f + n + o}')"
  A_CHECK=$(awk -v s="$SPENT" -v a="$A_WORST" 'BEGIN{printf "%.1f", s + a}')
  ALL_WORST=$(awk -v s="$A_CHECK" -v b="$B_WORST" 'BEGIN{printf "%.1f", s + b}')
  { printf 'probe_cpu_h\t%s\nprobe_elapsed_s\t%s\nprobe_max_rss_mb\t%s\n' "$PCH" "$PE" "$RSSMB"
    printf 'core_cpus\t%s\ncore_mem\t%sM\ncore_time\t%s\nmean_time\t4:00:00\n' "$CC" $((CC * 4000)) "$CT"
    printf 'fusion_time\t%s\nentry_time\t%s\n' "$FUSION_TIME" "$ENTRY_TIME"
    printf 'spent_cpu_h\t%s\nstage_a_worst_cpu_h\t%s\nstage_b_worst_cpu_h\t%s\n' "$SPENT" "$A_WORST" "$B_WORST"
    printf 'spent_plus_stage_a_worst\t%s\nspent_plus_all_worst\t%s\n' "$A_CHECK" "$ALL_WORST"
    printf 'expected_total_cpu_h\t%s\ncap_cpu_h\t%s\n' "$PROJ" $CAP; } > plan.tsv
  if ! fits_cap "$PROJ"; then
    echo "STOP: expected total $PROJ CPU-h > cap $CAP (probe $PCH CPU-h per core task); nothing more submitted" >&2; exit 1
  fi
  if ! fits_cap "$A_CHECK"; then
    echo "STOP: spent + stage A worst case $A_CHECK CPU-h > cap $CAP; nothing more submitted" >&2; exit 1
  fi
  fits_cap "$ALL_WORST" || echo "WARNING: spent + every worst case = $ALL_WORST CPU-h > $CAP; stage B is checked again on measured use" >&2
  bash "$REPO/slurm/t434/submit_valboard.sh" cores
  echo "PENDING stage A submitted"; exit 0
fi
# 2b. stage B: fusion, entry, collect, once the mean has finished
if [ -z "$(jobid t434_vb_fusion)" ]; then
  ms="$(states "$(jobid t434_vb_coremean)")"
  if live "$ms"; then
    echo "PENDING stage A ($(awk -F'\t' 'NR>1{printf "%s ", $3}' JOBS.tsv))"; exit 0
  fi
  case "$ms" in *COMPLETED*) ;; *) echo "core mean ended '$ms' (fir:$W/logs); nothing more submitted" >&2; exit 1 ;; esac
  SPENT=$(used)
  B_CHECK=$(awk -v s="$SPENT" -v b="$B_WORST_FIXED" 'BEGIN{printf "%.1f", s + b}')
  printf 'stage_b_spent_cpu_h\t%s\nstage_b_spent_plus_worst\t%s\n' "$SPENT" "$B_CHECK" >> plan.tsv
  if ! fits_cap "$B_CHECK"; then
    echo "STOP: spent $SPENT + stage B worst case $B_WORST_FIXED = $B_CHECK CPU-h > cap $CAP; nothing more submitted" >&2; exit 1
  fi
  bash "$REPO/slurm/t434/submit_valboard.sh" board
  echo "PENDING stage B submitted"; exit 0
fi
# 3. pull
ALL=$(awk -F'\t' 'NR>1{printf "%s%s", s, $3; s=","}' JOBS.tsv)
CID=$(jobid t434_vb_collect)
cs="$(states "$CID")"
if live "$cs"; then
  n=$(remote "ls $ENTRY/scores/validation_C*M*.tsv 2>/dev/null | wc -l" | tr -d ' ')
  echo "PENDING ${ALL//,/ } (${n:-0} of 45 scores)"; exit 0
fi
case "$cs" in *COMPLETED*) ;; *) echo "collect $CID ended '$cs' (fir:$W/logs); see --status" >&2; exit 1 ;; esac
mkdir -p board
if [ ! -s board/board_validation.tsv ]; then
  rsync -a -e 'ssh -o BatchMode=yes' "$H:$ENTRY/board_validation.tsv" "$H:$ENTRY/SUMMARY.md" board/
  rsync -a -e 'ssh -o BatchMode=yes' "$H:${ENTRY}_43/board_validation.tsv" board/board_validation_43.tsv
  rsync -a -e 'ssh -o BatchMode=yes' "$H:${ENTRY}_43/SUMMARY.md" board/SUMMARY_43.md
  rsync -a -e 'ssh -o BatchMode=yes' "$H:$W/earlier_avgfill/board_validation.tsv" board/board_validation_earlier_avgfill.tsv
  rsync -a -e 'ssh -o BatchMode=yes' "$H:$W/earlier_avgfill/SUMMARY.md" board/SUMMARY_earlier_avgfill.md
  remote "ls $FUSED/_ridge/base_mm_nd_trainonly/val/rows/ 2>/dev/null | grep '^fail_' || true" > board/fusion_fails.txt
fi
# 4. board
if [ ! -s VALBOARD.md ] || [ board/board_validation.tsv -nt VALBOARD.md ]; then
  mkdir -p "$(dirname "$PUB")"
  [ -s "$PUB" ] || rsync -a -e 'ssh -o BatchMode=yes' "$H:$PUB_FIR" "$PUB"
  (cd "$REPO" && "$PY" cruxvault/results/t434/valboard/valboard.py --published "$PUB")
fi
# 5. cost
if live "$(states "$ALL")"; then echo "PENDING ${ALL//,/ } (cost after every job ends)"; exit 0; fi
if [ ! -s cost.tsv ]; then
  { printf 'job\tname\tstate\telapsed_s\tcpus\tcpu_h\n'
    remote "sacct -j $ALL -X -n -P -o JobID,JobName,State,ElapsedRaw,AllocCPUS" | \
      awk -F'|' '{printf "%s\t%s\t%s\t%d\t%d\t%.3f\n", $1, $2, $3, $4, $5, $4 * $5 / 3600; t += $4 * $5 / 3600}
        END {printf "total\t-\t-\t-\t-\t%.2f\n", t}'; } > cost.tsv
fi
find . -type f ! -name MANIFEST.tsv ! -name '*.pyc' | LC_ALL=C sort | while read -r f; do
  printf '%s\t%s\n' "${f#./}" "$(shasum -a 256 "$f" | cut -d' ' -f1)"; done > MANIFEST.tsv
echo "valboard: done ($(awk -F'\t' '$1=="total"{print $6}' cost.tsv) CPU-h)"
