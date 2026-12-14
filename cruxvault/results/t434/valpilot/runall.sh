#!/bin/bash
# t434 C8: core store of the 43 validation targets (targets.tsv) on chr1, chr8, chr21 for the 3 base
# train-only seeds (runs_t434/base_mm_nd_trainonly), then the seed means (arithmetic, geometric).
#
#   bash runall.sh            (no arguments; Fir; skips what exists; never resubmits a name
#                              recorded in JOBS.tsv; prints PENDING <ids> while a job lives)
#   bash runall.sh --status   one line per JOBS.tsv job (name, id, state); exits 0
#
# Submitter (budget gate, ledger): slurm/t434/submit_core.sh. Job body: slurm/t434/core_job.sh.
# Steps:
#   0. kit     T434C8 absent on Fir: push it (tools/onion_kit/push_kit.sh); never refreshed
#   1. probes  task 0 (C02M22) of the existing Max-head seed 0 (runs_t408/rcp_combo_w2x_unet_ext_mm)
#              at 8 CPUs (into the core store, then check_counts.py against C6's direct count
#              prediction of the same target), 4 CPUs and 2 CPUs (scratch stores); a 25-min
#              progress check of the 8-CPU probe
#   2. batch   once no probe lives: probe.tsv (sacct ElapsedRaw x AllocCPUS, MaxRSS). The cheapest
#              CPU count sets the batch: projection = its CPU-h x 43 targets x 3 seeds; it must fit
#              CAP minus the probes' measured cost minus 6 CPU-h of mean and check jobs, else STOP
#              (nothing more submitted; the measured rate is in VALPILOT.md). Time limit 1.5 x the
#              probe's elapsed + 15 min. Then 3 arrays (%12), 2 `core mean` jobs, 1 progress check.
#   3. report  check_counts.tsv pulled; store counts; VALPILOT.md rewritten
#   4. cost    sacct over every JOBS.tsv id, once both means are finished
#   5. MANIFEST.tsv (git rows written once, then re-hashed on every run)
# Cluster outputs: Fir /scratch/mforooz/t434/cores/{rcp_combo_w2x_unet_ext_mm,base_mm_nd_trainonly},
# /scratch/mforooz/t434/valpilot/{logs,probe_cpus4,probe_cpus2}. ssh exit 69/255: `hpc up fir`.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
REPO=$(cd ../../../.. && pwd)
H=fir
KITID=T434C8
KIT=/project/def-maxwl/mforooz/onion_kit/$KITID
W=/scratch/mforooz/t434/valpilot
STORE=/scratch/mforooz/t434/cores
RUN=base_mm_nd_trainonly
PROBE_RUN=runs_t408/rcp_combo_w2x_unet_ext_mm
CAP=450
SUB="$REPO/slurm/t434/submit_core.sh"
CHROMS=chr1,chr8,chr21
export KIT=$KITID

remote() {
  local rc=0
  ssh -o BatchMode=yes "$H" "$1" 2>/dev/null || rc=$?
  if [ "$rc" = 69 ] || [ "$rc" = 255 ]; then
    echo "ssh $H exited $rc: the tunnel is down. Run 'hpc up $H', then rerun." >&2; exit "$rc"
  fi
  return "$rc"
}
jobid() { [ -f JOBS.tsv ] && awk -F'\t' -v k="$1" 'NR>1 && $1==k{print $3}' JOBS.tsv | tail -1 || true; }
states() { { remote "squeue -h -j $1 -o %T" || true; remote "sacct -S 2026-12-13 -j $1 -X -n -o State%20" || true; } </dev/null | tr -s ' \n' ' '; }
live() { case "$1" in *PENDING*|*RUNNING*|*REQUEUED*|*CONFIGURING*|*COMPLETING*) return 0 ;; esac; return 1; }
hms() { awk -v s="$1" 'BEGIN{printf "%d:%02d:%02d", s/3600, (s%3600)/60, s%60}'; }

if [ "${1:-}" = --status ]; then
  if [ ! -s JOBS.tsv ]; then echo "valpilot: no job recorded"; exit 0; fi
  tail -n +2 JOBS.tsv | while IFS=$'\t' read -r name cl id arr _c _t _cap sub; do
    s=$(ssh -o BatchMode=yes "$cl" "sacct -S 2026-12-13 -j $id -X -n -o State%20 | sort | uniq -c | tr -s ' ' | paste -sd' ' -" </dev/null 2>/dev/null) \
      || s="UNKNOWN (ssh to $cl failed: run 'hpc up $cl')"
    [ -n "$s" ] || s=$(ssh -o BatchMode=yes "$cl" "squeue -h -j $id -o %T | sort | uniq -c | tr -s ' ' | paste -sd' ' -" </dev/null 2>/dev/null || true)
    echo "valpilot $name $cl $id array=$arr submitted=$sub: ${s:-not in sacct or squeue}"
  done
  exit 0
fi

NT=$(($(wc -l < targets.tsv) - 1))
[ "$(awk -F'\t' 'NR==2{print $1}' targets.tsv)" = C02M22 ] || { echo "targets.tsv row 0 is not C02M22 (the check's target)" >&2; exit 1; }
# 0. kit
if ! remote "test -f $KIT/slurm/t434/core_job.sh"; then
  (cd "$REPO" && bash tools/onion_kit/push_kit.sh --cluster fir $KITID) >&2
fi
# 1. probes
PN=t434_core_rcp_combo_w2x_unet_ext_mm_s0_val
if [ -z "$(jobid ${PN}_probe8)" ]; then
  TASKS=0 NAME_SUFFIX=probe8 CPUS=8 MEM=32000M TIME=3:00:00 CAP_PER_SEED=24 STORE=$STORE \
    CHECK_COUNTS=/scratch/mforooz/t434/proxy/pred/counts/C02M22.h5 CHECK_OUT=$W/check_counts.tsv \
    bash "$SUB" $PROBE_RUN 0 val $CHROMS fir valpilot >&2
fi
for ct in 4:3 2:4; do        # CPUs:hours (cap = CPUs x hours)
  c=${ct%:*}; h=${ct#*:}
  if [ -z "$(jobid ${PN}_probe$c)" ]; then
    TASKS=0 NAME_SUFFIX=probe$c CPUS=$c MEM=$((c * 4000))M TIME=$h:00:00 \
      CAP_PER_SEED=$((c * h)) STORE=$W/probe_cpus$c NO_PROGRESS=1 \
      bash "$SUB" $PROBE_RUN 0 val $CHROMS fir valpilot >&2
  fi
done
PIDS=$(for c in 8 4 2; do jobid ${PN}_probe$c; done | paste -sd, -)
# 2. batch
if [ -z "$(jobid t434_core_${RUN}_s0_val)" ]; then
  s="$(states "$PIDS")"
  if live "$s"; then echo "PENDING ${PIDS//,/ } (probes)"; exit 0; fi
  if [ ! -s probe.tsv ]; then
    { printf 'cpus\tjob\tstate\telapsed_s\tcpu_h\tmax_rss\n'
      for c in 8 4 2; do
        j=$(jobid ${PN}_probe$c)
        remote "sacct -j $j -n -P -o JobID,State,ElapsedRaw,AllocCPUS,MaxRSS" </dev/null | awk -F'|' -v id="$j" -v c=$c '
          $1 == id"_0" {st = $2; e = $3; a = $4} $1 == id"_0.batch" {m = $5}
          END {printf "%d\t%s_0\t%s\t%d\t%.3f\t%s\n", c, id, st, e, e * a / 3600, m}'
      done; } > probe.tsv
  fi
  read -r BC BE BCH SPENT <<< "$(awk -F'\t' 'NR>1{sp += $5; if ($3 ~ /^COMPLETED/ && (b == "" || $5 < bch)) {b = $1; be = $4; bch = $5}}
    END{printf "%s %s %s %.3f", (b == "" ? "none" : b), be + 0, bch + 0, sp}' probe.tsv)"
  [ "$BC" != none ] || { echo "no probe COMPLETED (probe.tsv; fir:$W/logs); nothing more submitted" >&2; exit 1; }
  read -r PROJ AVAIL <<< "$(awk -v p="$BCH" -v n="$NT" -v sp="$SPENT" -v cap=$CAP 'BEGIN{printf "%.1f %.1f", p * n * 3, cap - sp - 6}')"
  printf 'chosen_cpus\t%s\nprobe_cpu_h\t%s\nprojection_cpu_h\t%s\navailable_cpu_h\t%s\n' "$BC" "$BCH" "$PROJ" "$AVAIL" > plan.tsv
  echo "probe: $BCH CPU-h per target at $BC CPUs; projection $PROJ CPU-h for $NT targets x 3 seeds; available $AVAIL of cap $CAP" >&2
  if ! awk -v p="$PROJ" -v a="$AVAIL" 'BEGIN{exit !(p <= a)}'; then
    printf 'stop\tprojection %s > available %s\n' "$PROJ" "$AVAIL" >> plan.tsv
    echo "STOP: projection $PROJ CPU-h > available $AVAIL CPU-h; nothing more submitted" >&2
  else
    T=$(hms "$(awk -v e="$BE" 'BEGIN{printf "%d", 1.5 * e + 900}')")
    CPS=$(awk -v p="$PROJ" -v a="$AVAIL" 'BEGIN{x = 1.2 * p / 3; if (x > a / 3) x = a / 3; printf "%d", x}')
    CPUS=$BC MEM=$((BC * 4000))M TIME=$T CAP_PER_SEED=$CPS STORE=$STORE \
      bash "$SUB" $RUN 0,1,2 val $CHROMS fir valpilot >&2
  fi
fi
# 3. report
TMP=$(mktemp -d); trap 'rm -rf "$TMP"' EXIT
rsync -a -e 'ssh -o BatchMode=yes' "$H:$W/check_counts.tsv" check_counts.tsv 2>/dev/null || true
cnt() { remote "ls $1 2>/dev/null | grep -c '\.h5\.done\$'" </dev/null || true; }
{ printf 'store\tdone\n'
  printf '%s/seed0/val\t%s\n' rcp_combo_w2x_unet_ext_mm "$(cnt $STORE/rcp_combo_w2x_unet_ext_mm/seed0/val)"
  for d in seed0 seed1 seed2 ens_arithmetic ens_geometric; do
    printf '%s/%s/val\t%s\n' $RUN $d "$(cnt $STORE/$RUN/$d/val)"; done; } > "$TMP/store.tsv"
cp "$TMP/store.tsv" store.tsv
NDONE=$(awk -F'\t' -v r="$RUN/ens_geometric/val" '$1==r{print $2}' store.tsv)
NDA=$(awk -F'\t' -v r="$RUN/ens_arithmetic/val" '$1==r{print $2}' store.tsv)
MIDS="$(jobid t434_coremean_${RUN}_arithmetic_val),$(jobid t434_coremean_${RUN}_geometric_val)"
# 4. cost, once both means are finished
if [ "$MIDS" != , ] && [ ! -s cost.tsv ] && ! live "$(states "$MIDS")"; then
  ALL=$(awk -F'\t' 'NR>1{printf "%s%s", s, $3; s=","}' JOBS.tsv)
  C=$(remote "sacct -S 2026-12-13 -j $ALL -X -n -P -o ElapsedRaw,AllocCPUS" </dev/null | awk -F'|' '{s+=$1*$2} END{printf "%.1f", s/3600}')
  printf 'cost_cpu_h\t%s\n' "$C" > cost.tsv
fi
{ echo "# t434 C8: validation cores on the pilot chromosomes"
  echo
  echo "Written by \`runall.sh\`. Run \`base_mm_nd_trainonly\` (train-only base, Max's head), seeds 0, 1, 2; $NT validation targets (\`targets.tsv\`; C34M02 and C50M02 have no target row in tables \`eic_v1_3\`); chr1, chr8, chr21; store Fir \`$STORE\` (plan I2)."
  echo
  echo "## Probe (task 0, C02M22, H3K4me3, count and control pass; existing Max-head seed 0 of runs_t408)"
  echo
  if [ -s probe.tsv ]; then
    echo "| CPUs | job | state | elapsed (s) | CPU-h | MaxRSS |"; echo "|---|---|---|---|---|---|"
    awk -F'\t' 'NR>1{printf "| %s | %s | %s | %s | %s | %s |\n", $1, $2, $3, $4, $5, $6}' probe.tsv
    echo
    [ -s plan.tsv ] && awk -F'\t' '{printf "- %s: %s\n", $1, $2}' plan.tsv
  else
    echo "Not finished. Jobs: ${PIDS//,/, }."
  fi
  echo
  echo "## Units check: core against a direct count prediction"
  echo
  if [ -s check_counts.tsv ]; then
    echo "The 8-CPU probe's core of C02M22, rendered by the head's own \`render_nb\` from mu0 = core x T x d / G_BP, against C6's direct count prediction of the same run, target and request (Fir \`/scratch/mforooz/t434/proxy/pred/counts/C02M22.h5\`, stored as float16, so 4.9e-4 bounds the relative difference). Target: \`$(head -1 check_counts.tsv | sed 's/^# //')\`."
    echo
    tail -n +2 check_counts.tsv | awk -F'\t' 'NR==1{h="|"; s="|"; for(i=1;i<=NF;i++){h=h" "$i" |"; s=s"---|"} print h; print s; next} {r="|"; for(i=1;i<=NF;i++) r=r" "$i" |"; print r}'
  else
    echo "Not run yet (it runs at the end of the 8-CPU probe; output Fir \`$W/check_counts.tsv\`)."
  fi
  echo
  echo "## Store"
  echo
  echo "| store | finished tracks (.h5.done) |"; echo "|---|---|"
  awk -F'\t' 'NR>1{printf "| %s | %s |\n", $1, $2}' store.tsv
  echo
  echo "## Jobs (JOBS.tsv)"
  echo
  echo "| name | job id | array | CPUs | time | cap CPU-h |"; echo "|---|---|---|---|---|---|"
  awk -F'\t' 'NR>1{printf "| %s | %s | %s | %s | %s | %s |\n", $1, $3, $4, $5, $6, $7}' JOBS.tsv
  [ -s cost.tsv ] && { echo; echo "Measured cost: $(cut -f2 cost.tsv) CPU-h (sacct ElapsedRaw x AllocCPUS over every JOBS.tsv id)."; }
  true; } > VALPILOT.md
BIDS=$(for n in s0_val s1_val s2_val; do jobid t434_core_${RUN}_$n; done | paste -sd, -)
if [ "${NDONE:-0}" -lt "$NT" ] || [ "${NDA:-0}" -lt "$NT" ]; then
  IDS="${BIDS}${MIDS:+,$MIDS}"; IDS=$(echo "$IDS" | tr -s ',' | sed 's/^,//; s/,$//')
  if [ -n "$IDS" ] && live "$(states "$IDS")"; then echo "PENDING ${IDS//,/ } (ens $NDA/$NDONE of $NT)"; exit 0; fi
  if [ -s plan.tsv ] && grep -q '^stop' plan.tsv; then echo "STOPPED at the probe projection; see VALPILOT.md" >&2; exit 1; fi
  echo "no live job and ens $NDA/$NDONE of $NT tracks; see fir:$W/logs" >&2; exit 1
fi
# 5. manifest
OUTS=(VALPILOT.md targets.tsv probe.tsv plan.tsv check_counts.tsv store.tsv cost.tsv JOBS.tsv)
if ! grep -q $'\tgit$' MANIFEST.tsv 2>/dev/null; then
  { printf 'path\tbytes\tsha256\twhere\n'
    for f in "${OUTS[@]}"; do printf '%s\t%s\t%s\tgit\n' "$f" "$(wc -c < "$f" | tr -d ' ')" "$(shasum -a 256 "$f" | cut -d' ' -f1)"; done
    printf 'cores\t\t\tfir:%s/%s\n' "$STORE" "$RUN"
    printf 'probe_core\t\t\tfir:%s/rcp_combo_w2x_unet_ext_mm/seed0/val\n' "$STORE"; } > MANIFEST.tsv
fi
bad=0; nrow=0
while IFS=$'\t' read -r p b h w; do
  [ "$w" = git ] || continue
  nrow=$((nrow + 1))
  [ "$(shasum -a 256 "$p" | cut -d' ' -f1)" = "$h" ] || { echo "MISMATCH $p" >&2; bad=$((bad + 1)); }
done < <(tail -n +2 MANIFEST.tsv)
echo "check: $((nrow - bad)) of $nrow outputs match MANIFEST.tsv"
[ "$bad" = 0 ]
