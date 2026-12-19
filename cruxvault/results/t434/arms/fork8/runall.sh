#!/bin/bash
# t434 C16: fork 8, late fusion (the PI's default) against no fusion, on the validation pilot.
# Set: the 43 validation targets with a core (../default/targets.tsv), chr1, chr8, chr21, train-only
# twin base_mm_nd_trainonly, C8 store Fir /scratch/mforooz/t434/cores. Fused store Fir
# /scratch/mforooz/t434/cores_late (I2 layout; ridge under _ridge/). Rule: ../RULES.md (I7).
# Tool: tools/t434/fusion.py. Job body: slurm/t434/fusion_job.sh (ridge, blend, arms score).
#
#   bash runall.sh            (no arguments; Fir; skips what exists; never resubmits a name recorded
#                              in JOBS.tsv; prints PENDING <ids> and exits 0 while a job lives)
#   bash runall.sh --status   one line per JOBS.tsv job (name, id, state); exits 0
#
# Steps:
#   0. kit     T434C16 absent on Fir: push it (tools/onion_kit/push_kit.sh); never refreshed
#   1. probe   task 0 (C02M22): ridge, blend, score (8 CPUs, 32000M); a 25-min progress check
#   2. batch   once the probe is finished: probe.tsv (sacct). CPUs = max(2, ceil(1.5 x MaxRSS /
#              4000 MB)); projection = probe CPU-h x CPUs / 8 x 42; if above CAP minus spent minus
#              3, STOP (nothing more submitted). Array 1-42 %12, time 2 x the probe's elapsed + 15 min.
#   3. pull    fir grid/<track>.tsv -> grid/, ridge fail records -> fails/
#   4. collect when all 43 grids are here and ARM.tsv is absent or older than a grid:
#              tools.t434.fusion collect -> pt_fork8_late.tsv, pt_fork8_no_fusion.tsv, ARM.tsv,
#              seed_noise.tsv, FORK8.md (the no-fusion side is C15's grid, ../default/grid)
#   5. cost    sacct over every JOBS.tsv id once none lives; MANIFEST.tsv
# ssh exit 69/255: the tunnel is down; run `hpc up fir`.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
REPO=$(cd ../../../../.. && pwd)
PY=${PY:-/Users/mforooz/miniforge3/envs/candii/bin/python}
H=fir
KITID=T434C16
KIT=/project/def-maxwl/mforooz/onion_kit/$KITID
W=/scratch/mforooz/t434/fusion
STORE=/scratch/mforooz/t434/cores
FUSED=/scratch/mforooz/t434/cores_late
RUN=base_mm_nd_trainonly
CHROMS=chr1,chr8,chr21
CAP=80
EXCL=fc10713,fc10715,fc30601,fc30568,fc30605,fc30564,fc30654,fc30435,fc30562,fc30355,fc30570,fc30455,fc30659,fc30565,fc30613,fc30649,fc30238
SB="--account=def-maxwl --gres=none --export=ALL --exclude=$EXCL --parsable"
PROBE=t434_fusion_probe
BATCH=t434_fusion_batch

remote() {
  local rc=0
  ssh -o BatchMode=yes "$H" "$1" 2>/dev/null || rc=$?
  if [ "$rc" = 69 ] || [ "$rc" = 255 ]; then
    echo "ssh $H exited $rc: the tunnel is down. Run 'hpc up $H', then rerun." >&2; exit "$rc"
  fi
  return "$rc"
}
jobid() { [ -f JOBS.tsv ] && awk -F'\t' -v k="$1" 'NR>1 && $1==k{print $3}' JOBS.tsv | tail -1 || true; }
states() { { remote "squeue -h -j $1 -o %T" || true; remote "sacct -S 2026-12-14 -j $1 -X -n -o State%20" || true; } </dev/null | tr -s ' \n' ' '; }
live() { case "$1" in *PENDING*|*RUNNING*|*REQUEUED*|*CONFIGURING*|*COMPLETING*) return 0 ;; esac; return 1; }
hms() { awk -v s="$1" 'BEGIN{printf "%d:%02d:%02d", s/3600, (s%3600)/60, s%60}'; }
record() {  # name job_id array cpus time cap
  [ -f JOBS.tsv ] || printf 'name\tcluster\tjob_id\tarray\tcpus\ttime_limit\tcpu_h_cap\tsubmitted_utc\n' > JOBS.tsv
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$1" "$H" "$2" "$3" "$4" "$5" "$6" "$(date -u +%Y-%m-%dT%H:%M:%SZ)" >> JOBS.tsv
}
submit() {  # name array cpus mem time cap [extra sbatch args] -- job args
  local name=$1 arr=$2 cpus=$3 mem=$4 tl=$5 cap=$6; shift 6
  local extra=()
  while [ $# -gt 0 ] && [ "$1" != -- ]; do extra+=("$1"); shift; done
  shift
  [ -z "$(jobid "$name")" ] || { echo "refused: $name is already in JOBS.tsv" >&2; exit 1; }
  local a="" out="$W/logs/%x_%j.out"
  [ "$arr" != - ] && { a="--array=$arr"; out="$W/logs/%x_%A_%a.out"; }
  (cd "$REPO" && PYTHONPATH="$REPO/src:$REPO" "$PY" -m tools.t434.budget gate --add "$cap") >&2 \
    || { echo "budget gate refused $name (+$cap CPU-h); nothing more submitted" >&2; exit 1; }
  local j
  j=$(remote "mkdir -p $W/logs && KIT=$KIT FUSED=$FUSED SCORE_GRID=$W/grid sbatch $SB --job-name=$name $a --cpus-per-task=$cpus --mem=$mem --time=$tl ${extra[*]:-} --output=$out $KIT/slurm/t434/fusion_job.sh $*" </dev/null)
  j=${j%%;*}
  [[ "$j" =~ ^[0-9]+$ ]] || { echo "sbatch gave no job id for $name: $j" >&2; exit 1; }
  record "$name" "$j" "$arr" "$cpus" "$tl" "$cap"
  echo "$name $j" >&2
}

if [ "${1:-}" = --status ]; then
  if [ ! -s JOBS.tsv ]; then echo "arms/fork8: no job recorded"; exit 0; fi
  tail -n +2 JOBS.tsv | while IFS=$'\t' read -r name cl id arr _c _t _cap sub; do
    s=$(ssh -o BatchMode=yes "$cl" "sacct -S 2026-12-14 -j $id -X -n -o State%20 | sort | uniq -c | tr -s ' ' | paste -sd' ' -" </dev/null 2>/dev/null) \
      || s="UNKNOWN (ssh to $cl failed: run 'hpc up $cl')"
    echo "arms/fork8 $name $cl $id array=$arr submitted=$sub: ${s:-not in sacct yet}"
  done
  exit 0
fi

TG=../default/targets.tsv
NT=$(($(wc -l < $TG) - 1))
[ "$(awk -F'\t' 'NR==2{print $1}' $TG)" = C02M22 ] || { echo "$TG row 0 is not C02M22" >&2; exit 1; }
JOB=(-- "$STORE" "$RUN" val "$CHROMS" "$W/targets_val.tsv")
# 0. kit
if ! remote "test -f $KIT/slurm/t434/fusion_job.sh" </dev/null; then
  (cd "$REPO" && bash tools/onion_kit/push_kit.sh --cluster fir $KITID) >&2
fi
remote "mkdir -p $W/grid $W/logs" </dev/null
rsync -a -e 'ssh -o BatchMode=yes' $TG "$H:$W/targets_val.tsv"
# 1. probe (cap = 8 CPUs x 2 h)
if [ -z "$(jobid $PROBE)" ]; then
  submit $PROBE 0 8 32000M 2:00:00 16 "${JOB[@]}"
  P0=$(jobid $PROBE)
  submit t434_fusionprogress_probe - 1 1000M 0:40:00 1 --dependency=after:${P0}_0 -- \
    progress "$W/logs/${PROBE}_${P0}_0.out" 1
fi
PID=$(jobid $PROBE)
# 2. batch
if [ -z "$(jobid $BATCH)" ]; then
  s="$(states "$PID")"
  if live "$s"; then echo "PENDING $PID (probe)"; exit 0; fi
  if [ ! -s probe.tsv ]; then
    { printf 'job\tstate\telapsed_s\tcpus\tcpu_h\tmax_rss\n'
      remote "sacct -j $PID -n -P -o JobID,State,ElapsedRaw,AllocCPUS,MaxRSS" </dev/null | awk -F'|' -v id="$PID" '
        $1 == id"_0" {st = $2; e = $3; a = $4} $1 == id"_0.batch" {m = $5}
        END {printf "%s_0\t%s\t%d\t%d\t%.3f\t%s\n", id, st, e, a, e * a / 3600, m}'; } > probe.tsv
  fi
  read -r PST PE PCH PRSS <<< "$(awk -F'\t' 'NR==2{print $2, $3, $5, $6}' probe.tsv)"
  case "$PST" in COMPLETED*) ;; *) echo "probe $PID ended $PST (fir:$W/logs); nothing more submitted" >&2; exit 1 ;; esac
  # MaxRSS like 15715576K -> MB; CPUs to hold 1.5 x it at 4000 MB per core
  BC=$(awk -v r="$PRSS" 'BEGIN{u = substr(r, length(r)); v = r + 0; mb = (u == "K") ? v / 1024 : (u == "G") ? v * 1024 : (u == "M") ? v : v / 1048576;
        c = int(1.5 * mb / 4000 + 0.999); if (c < 2) c = 2; if (c > 16) c = 16; print c}')
  SPENT=$(awk -v p="$PCH" 'BEGIN{printf "%.3f", p + 1}')
  read -r PROJ AVAIL <<< "$(awk -v p="$PCH" -v c="$BC" -v n=$((NT - 1)) -v sp="$SPENT" -v cap=$CAP \
    'BEGIN{printf "%.1f %.1f", p * c / 8 * n, cap - sp - 3}')"
  { printf 'probe_cpu_h\t%s\nprobe_max_rss\t%s\nbatch_cpus\t%s\n' "$PCH" "$PRSS" "$BC"
    printf 'projection_cpu_h\t%s\navailable_cpu_h\t%s\n' "$PROJ" "$AVAIL"; } > plan.tsv
  if ! awk -v p="$PROJ" -v a="$AVAIL" 'BEGIN{exit !(p <= a)}'; then
    echo "STOP: projection $PROJ CPU-h > available $AVAIL CPU-h; nothing more submitted" >&2
    exit 1
  fi
  T=$(hms "$(awk -v e="$PE" 'BEGIN{printf "%d", 2 * e + 900}')")
  BCAP=$(awk -v p="$PROJ" -v a="$AVAIL" 'BEGIN{x = 1.5 * p; if (x > a) x = a; printf "%d", x + 0.999}')
  submit $BATCH "1-$((NT - 1))%12" "$BC" "$((BC * 4000))M" "$T" "$BCAP" "${JOB[@]}"
  B0=$(jobid $BATCH)
  submit t434_fusionprogress_batch - 1 1000M 0:40:00 1 --dependency=after:${B0}_1 -- \
    progress "$W/logs/${BATCH}_${B0}_1.out" 1
fi
# 3. pull
mkdir -p grid fails
NR=$(remote "ls $W/grid/*.tsv 2>/dev/null | wc -l" </dev/null | tr -d ' ')
ALL=$(awk -F'\t' 'NR>1{printf "%s%s", s, $3; s=","}' JOBS.tsv)
if [ "${NR:-0}" -lt "$NT" ]; then
  if live "$(states "$ALL")"; then echo "PENDING ${ALL//,/ } (${NR:-0} of $NT grid files)"; exit 0; fi
  echo "no live job and ${NR:-0} of $NT grid files; see fir:$W/logs" >&2; exit 1
fi
rsync -a -e 'ssh -o BatchMode=yes' "$H:$W/grid/" grid/ --include='*.tsv' --exclude='*'
rsync -a -e 'ssh -o BatchMode=yes' "$H:$FUSED/_ridge/$RUN/val/rows/" fails/ --include='fail_*.txt' --exclude='*'
NG=$(ls grid/*.tsv 2>/dev/null | wc -l | tr -d ' ')
[ "$NG" -eq "$NT" ] || { echo "$NG grids in grid/, want $NT" >&2; exit 1; }
# 4. collect
COLLECTED=0
if [ ! -s ARM.tsv ] || [ -n "$(find grid -name '*.tsv' -newer ARM.tsv)" ]; then
  COLLECTED=1
  (cd "$REPO" && PYTHONPATH="$REPO/src:$REPO" "$PY" -m tools.t434.fusion collect \
    --grid cruxvault/results/t434/arms/fork8/grid --default-grid cruxvault/results/t434/arms/default/grid \
    --root cruxvault/results/t434/arms)
fi
# 5. cost and manifest
if ! live "$(states "$ALL")"; then
  C=$(remote "sacct -S 2026-12-14 -j $ALL -X -n -P -o ElapsedRaw,AllocCPUS" </dev/null | awk -F'|' '{s+=$1*$2} END{printf "%.2f", s/3600}')
  printf 'cost_cpu_h\t%s\n' "$C" > cost.tsv
fi
OUTS=(probe.tsv plan.tsv JOBS.tsv ARM.tsv FORK8.md pt_fork8_late.tsv pt_fork8_no_fusion.tsv seed_noise.tsv)
for f in grid/*.tsv fails/*.txt; do [ -e "$f" ] && OUTS+=("$f"); done
if [ ! -s MANIFEST.tsv ] || [ "$COLLECTED" = 1 ]; then
  { printf 'path\tbytes\tsha256\twhere\n'
    for f in "${OUTS[@]}"; do printf '%s\t%s\t%s\tgit\n' "$f" "$(wc -c < "$f" | tr -d ' ')" "$(shasum -a 256 "$f" | cut -d' ' -f1)"; done
    printf 'fused_store\t\t\tfir:%s/%s\n' "$FUSED" "$RUN"; } > MANIFEST.tsv
fi
bad=0; nrow=0
while IFS=$'\t' read -r p b h w; do
  [ "$w" = git ] || continue
  nrow=$((nrow + 1))
  [ "$(shasum -a 256 "$p" | cut -d' ' -f1)" = "$h" ] || { echo "MISMATCH $p" >&2; bad=$((bad + 1)); }
done < <(tail -n +2 MANIFEST.tsv)
echo "check: $((nrow - bad)) of $nrow outputs match MANIFEST.tsv"
[ "$bad" = 0 ]
