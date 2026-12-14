#!/bin/bash
# t434 C15: validation arms that need no new model (forks 4, 5, 6, 7) and the default recipe's fits.
# Set: the 43 validation targets with a core (targets.tsv, copied from ../../valpilot), chr1, chr8,
# chr21, train-only twin base_mm_nd_trainonly, 3-seed arithmetic ensemble core (C8 store). Rule:
# ../RULES.md (I7). Tool: tools/t434/arms.py. Job body: slurm/t434/arms_job.sh.
#
#   bash runall.sh            (no arguments; Fir; skips what exists; never resubmits a name recorded
#                              in JOBS.tsv; prints PENDING <ids> and exits 0 while a job lives)
#   bash runall.sh --status   one line per JOBS.tsv job (name, id, state); exits 0
#
# Steps:
#   0. kit     T434C15 absent on Fir: push it (tools/onion_kit/push_kit.sh); never refreshed
#   1. probe   task 0 (C02M22), every rendering, ensemble plus seeds 0, 1, 2 (2 CPUs); a 25-min
#              progress check
#   2. batch   once the probe is finished: probe.tsv (sacct). Projection = probe CPU-h x 42 tasks;
#              if above CAP minus spent minus 3, the batch drops the per-seed renders (projection
#              scaled by the ensemble's share of the probe's render seconds); if still above, STOP
#              (nothing more submitted). Array 1-42 %12, time 1.5 x the probe's elapsed + 15 min.
#   2b. rerun  (foreman review 2026-12-14: the top 1 % threshold is now taken on the truth cut to
#              the render's scorer bins, as pefold_score) kit T434C15b, all 43 tasks into fir grid2/,
#              same seeds, time and cap rule as the batch. The first batch's grid/ on Fir is kept,
#              superseded.
#   3. pull    fir grid2/<track>.tsv -> grid/ (sums per rendering and ceiling; < 100 kB each)
#   4. collect when all 43 grids are here and fork5/ARM.tsv is absent or older than a grid:
#              tools.t434.arms collect ->
#              fit_cap.tsv, fit_rho.tsv, fit_loco.tsv, pt_default.tsv, ../fork{4,5,6,7}/{ARM.tsv,
#              FORK<n>.md, pt_*.tsv}
#   5. cost    sacct over every JOBS.tsv id once none lives; MANIFEST.tsv
# ssh exit 69/255: the tunnel is down; run `hpc up fir`.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
REPO=$(cd ../../../../.. && pwd)
PY=${PY:-/Users/mforooz/miniforge3/envs/candii/bin/python}
H=fir
KITID=T434C15
KIT=/project/def-maxwl/mforooz/onion_kit/$KITID
KITID2=T434C15b
KIT2=/project/def-maxwl/mforooz/onion_kit/$KITID2
GRID2=grid2
W=/scratch/mforooz/t434/arms
CAP=80
EXCL=fc10713,fc10715,fc30601,fc30568,fc30605,fc30564,fc30654,fc30435,fc30562,fc30355,fc30570,fc30455,fc30659,fc30565,fc30613,fc30649,fc30238
SB="--account=def-maxwl --gres=none --export=ALL --exclude=$EXCL --parsable"
PROBE=t434_arms_probe
BATCH=t434_arms_batch
BATCH2=t434_arms3_batch   # t434_arms2_batch (10626357) ran the T434C15 job body by mistake: every task skipped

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
  j=$(remote "mkdir -p $W/logs && sbatch $SB --job-name=$name $a --cpus-per-task=$cpus --mem=$mem --time=$tl ${extra[*]:-} --output=$out ${JOBKIT:-$KIT}/slurm/t434/arms_job.sh $*" </dev/null)
  j=${j%%;*}
  [[ "$j" =~ ^[0-9]+$ ]] || { echo "sbatch gave no job id for $name: $j" >&2; exit 1; }
  record "$name" "$j" "$arr" "$cpus" "$tl" "$cap"
  echo "$name $j" >&2
}

if [ "${1:-}" = --status ]; then
  if [ ! -s JOBS.tsv ]; then echo "arms/default: no job recorded"; exit 0; fi
  tail -n +2 JOBS.tsv | while IFS=$'\t' read -r name cl id arr _c _t _cap sub; do
    s=$(ssh -o BatchMode=yes "$cl" "sacct -S 2026-12-13 -j $id -X -n -o State%20 | sort | uniq -c | tr -s ' ' | paste -sd' ' -" </dev/null 2>/dev/null) \
      || s="UNKNOWN (ssh to $cl failed: run 'hpc up $cl')"
    echo "arms/default $name $cl $id array=$arr submitted=$sub: ${s:-not in sacct yet}"
  done
  exit 0
fi

NT=$(($(wc -l < targets.tsv) - 1))
[ "$(awk -F'\t' 'NR==2{print $1}' targets.tsv)" = C02M22 ] || { echo "targets.tsv row 0 is not C02M22" >&2; exit 1; }
# 0. kit
if ! remote "test -f $KIT/slurm/t434/arms_job.sh" </dev/null; then
  (cd "$REPO" && bash tools/onion_kit/push_kit.sh --cluster fir $KITID) >&2
fi
remote "mkdir -p $W/grid $W/logs" </dev/null
rsync -a -e 'ssh -o BatchMode=yes' targets.tsv "$H:$W/targets.tsv"
# 1. probe (cap = 2 CPUs x 3 h)
if [ -z "$(jobid $PROBE)" ]; then
  submit $PROBE 0 2 8000M 3:00:00 6 -- task "$KIT" 0,1,2      # kit T434C15 signature
  P0=$(jobid $PROBE)
  submit t434_armsprogress_probe - 1 1000M 0:40:00 1 --dependency=after:${P0}_0 -- \
    progress "$W/logs/${PROBE}_${P0}_0.out" 3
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
  read -r PST PE PCH <<< "$(awk -F'\t' 'NR==2{print $2, $3, $5}' probe.tsv)"
  case "$PST" in COMPLETED*) ;; *) echo "probe $PID ended $PST (fir:$W/logs); nothing more submitted" >&2; exit 1 ;; esac
  mkdir -p grid
  rsync -a -e 'ssh -o BatchMode=yes' "$H:$W/grid/C02M22.tsv" grid/
  FRAC=$(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)h[$i]=i; next} {t += $h["seconds"]; if ($h["source"] == "ens") e += $h["seconds"]} END{printf "%.4f", e / t}' grid/C02M22.tsv)
  SPENT=$(awk -v p="$PCH" 'BEGIN{printf "%.3f", p + 1}')
  read -r PSEED PENS AVAIL <<< "$(awk -v p="$PCH" -v f="$FRAC" -v n=$((NT - 1)) -v sp="$SPENT" -v cap=$CAP \
    'BEGIN{printf "%.1f %.1f %.1f", p * n, p * f * n, cap - sp - 3}')"
  if awk -v p="$PSEED" -v a="$AVAIL" 'BEGIN{exit !(p <= a)}'; then SEEDS=0,1,2; PROJ=$PSEED; SCALE=1
  elif awk -v p="$PENS" -v a="$AVAIL" 'BEGIN{exit !(p <= a)}'; then SEEDS=""; PROJ=$PENS; SCALE=$FRAC
  else SEEDS=stop; PROJ=$PENS; SCALE=$FRAC; fi
  { printf 'probe_cpu_h\t%s\nens_share_of_render_s\t%s\nprojection_with_seeds_cpu_h\t%s\n' "$PCH" "$FRAC" "$PSEED"
    printf 'projection_ensemble_only_cpu_h\t%s\navailable_cpu_h\t%s\nseeds\t%s\n' "$PENS" "$AVAIL" "${SEEDS:-none}"; } > plan.tsv
  if [ "$SEEDS" = stop ]; then
    echo "STOP: projection $PENS CPU-h (ensemble only) > available $AVAIL CPU-h; nothing more submitted" >&2
    exit 1
  fi
  T=$(hms "$(awk -v e="$PE" -v s="$SCALE" 'BEGIN{printf "%d", 1.5 * e * s + 900}')")
  BCAP=$(awk -v p="$PROJ" -v a="$AVAIL" 'BEGIN{x = 1.2 * p; if (x > a) x = a; printf "%d", x + 0.999}')
  submit $BATCH "1-$((NT - 1))%12" 2 8000M "$T" "$BCAP" -- task "$KIT" ${SEEDS:+$SEEDS}
  B0=$(jobid $BATCH)
  submit t434_armsprogress_batch - 1 1000M 0:40:00 1 --dependency=after:${B0}_1 -- \
    progress "$W/logs/${BATCH}_${B0}_1.out" 3
fi
# 2b. rerun of every task with the scorer's threshold (kit T434C15b, grid2)
if ! remote "test -f $KIT2/slurm/t434/arms_job.sh" </dev/null; then
  (cd "$REPO" && bash tools/onion_kit/push_kit.sh --cluster fir $KITID2) >&2
fi
if [ -z "$(jobid $BATCH2)" ]; then
  B1=$(jobid $BATCH)
  if live "$(states "$B1")"; then echo "PENDING $B1 (first batch)"; exit 0; fi
  SEEDS=$(awk -F'\t' '$1=="seeds"{print $2}' plan.tsv); [ "$SEEDS" != none ] || SEEDS=""
  T=$(awk -F'\t' -v k=$BATCH 'NR>1 && $1==k{print $6}' JOBS.tsv)
  PCH=$(awk -F'\t' '$1=="probe_cpu_h"{print $2}' plan.tsv)
  FRAC=$(awk -F'\t' '$1=="ens_share_of_render_s"{print $2}' plan.tsv)
  BCAP=$(awk -v p="$PCH" -v f="$FRAC" -v n="$NT" -v s="$SEEDS" 'BEGIN{x = 1.2 * p * n * (s == "" ? f : 1); printf "%d", x + 0.999}')
  remote "mkdir -p $W/$GRID2" </dev/null
  JOBKIT=$KIT2 submit $BATCH2 "0-$((NT - 1))%12" 2 8000M "$T" "$BCAP" -- task "$KIT2" $GRID2 ${SEEDS:+$SEEDS}
  B2=$(jobid $BATCH2)
  JOBKIT=$KIT2 submit t434_arms3progress_batch - 1 1000M 0:40:00 1 --dependency=after:${B2}_0 -- \
    progress "$W/logs/${BATCH2}_${B2}_0.out" 3
fi
# 3. pull
mkdir -p grid
NR2=$(remote "ls $W/$GRID2/*.tsv 2>/dev/null | wc -l" </dev/null | tr -d ' ')
ALL=$(awk -F'\t' 'NR>1{printf "%s%s", s, $3; s=","}' JOBS.tsv)
if [ "${NR2:-0}" -lt "$NT" ]; then
  if live "$(states "$ALL")"; then echo "PENDING ${ALL//,/ } (${NR2:-0} of $NT grid2 files)"; exit 0; fi
  echo "no live job and ${NR2:-0} of $NT grid2 files; see fir:$W/logs" >&2; exit 1
fi
rsync -a -e 'ssh -o BatchMode=yes' "$H:$W/$GRID2/" grid/ --include='*.tsv' --exclude='*'
NG=$(ls grid/*.tsv 2>/dev/null | wc -l | tr -d ' ')
[ "$NG" -eq "$NT" ] || { echo "$NG grids in grid/, want $NT" >&2; exit 1; }
# 4. collect
COLLECTED=0
if [ ! -s ../fork5/ARM.tsv ] || [ -n "$(find grid -name '*.tsv' -newer ../fork5/ARM.tsv)" ]; then
  COLLECTED=1
  (cd "$REPO" && PYTHONPATH="$REPO/src:$REPO" "$PY" -m tools.t434.arms collect \
    --grid cruxvault/results/t434/arms/default/grid --root cruxvault/results/t434/arms)
fi
# 5. cost and manifest
if ! live "$(states "$ALL")"; then
  C=$(remote "sacct -S 2026-12-13 -j $ALL -X -n -P -o ElapsedRaw,AllocCPUS" </dev/null | awk -F'|' '{s+=$1*$2} END{printf "%.2f", s/3600}')
  printf 'cost_cpu_h\t%s\n' "$C" > cost.tsv
fi
OUTS=(targets.tsv probe.tsv plan.tsv JOBS.tsv fit_cap.tsv fit_rho.tsv fit_loco.tsv pt_default.tsv)
for f in ../fork4/* ../fork5/* ../fork6/* ../fork7/* grid/*.tsv; do OUTS+=("$f"); done
if [ ! -s MANIFEST.tsv ] || [ "$COLLECTED" = 1 ]; then
  { printf 'path\tbytes\tsha256\twhere\n'
    for f in "${OUTS[@]}"; do printf '%s\t%s\t%s\tgit\n' "$f" "$(wc -c < "$f" | tr -d ' ')" "$(shasum -a 256 "$f" | cut -d' ' -f1)"; done
    printf 'grid\t\t\tfir:%s/grid\n' "$W"; } > MANIFEST.tsv
fi
bad=0; nrow=0
while IFS=$'\t' read -r p b h w; do
  [ "$w" = git ] || continue
  nrow=$((nrow + 1))
  [ "$(shasum -a 256 "$p" | cut -d' ' -f1)" = "$h" ] || { echo "MISMATCH $p" >&2; bad=$((bad + 1)); }
done < <(tail -n +2 MANIFEST.tsv)
echo "check: $((nrow - bad)) of $nrow outputs match MANIFEST.tsv"
[ "$bad" = 0 ]
