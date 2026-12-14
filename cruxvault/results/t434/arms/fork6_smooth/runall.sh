#!/bin/bash
# t434 C18: fork 6 smooth arm. The 3-seed geometric-mean core with no ceiling against the default
# (arithmetic mean, ceiling and rho fitted leaving the cell type out; C15), plus the ablation
# (arithmetic mean, no ceiling). Set: the 43 validation targets of ../default/targets.tsv, chr1, chr8,
# chr21, train-only twin base_mm_nd_trainonly. Rule: ../RULES.md (I7). Tools: tools/t434/arms.py
# (score, on Fir, kit T434C15b), tools/t434/smooth_cap.py (collect, laptop). Job body: smooth_job.sh.
#
#   bash runall.sh            (no arguments; Fir; skips what exists; never resubmits a name recorded
#                              in JOBS.tsv; prints PENDING <ids> and exits 0 while a job lives)
#   bash runall.sh --status   one line per JOBS.tsv job (name, id, state); exits 0
#
# Steps:
#   0. stage   kit T434C15b must hold this commit's tools/t434/{arms,proxy,recipe,core}.py (sha256);
#              targets.tsv and smooth_job.sh -> fir:$W
#   1. probe   task 0 (C02M22), geometric core, every rendering of arms score (2 CPUs); a 20-min
#              progress check
#   2. batch   once the probe is finished: probe.tsv (sacct). Projection = probe CPU-h x 42 tasks; if
#              above CAP minus spent minus 1, STOP (nothing more submitted). Array 1-42 %12, time
#              1.5 x the probe's elapsed + 15 min.
#   3. pull    fir:$W/grid/<track>.tsv -> grid/ (sums per rendering and ceiling; < 100 kB each)
#   4. collect when all 43 grids are here and ARM.tsv is absent or older than a grid:
#              tools.t434.smooth_cap collect -> pt_*.tsv, ARM.tsv, FORK6S.md
#   5. cost    sacct over every JOBS.tsv id once none lives; MANIFEST.tsv
# ssh exit 69/255: the tunnel is down; run `hpc up fir`.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
REPO=$(cd ../../../../.. && pwd)
PY=${PY:-/Users/mforooz/miniforge3/envs/candii/bin/python}
H=fir
KIT=/project/def-maxwl/mforooz/onion_kit/T434C15b
W=/scratch/mforooz/t434/arms/fork6_smooth
CAP=20
EXCL=fc10713,fc10715,fc30601,fc30568,fc30605,fc30564,fc30654,fc30435,fc30562,fc30355,fc30570,fc30455,fc30659,fc30565,fc30613,fc30649,fc30238
SB="--account=def-maxwl --gres=none --export=ALL --exclude=$EXCL --parsable"
PROBE=t434_smooth_probe
BATCH=t434_smooth_batch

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
  j=$(remote "sbatch $SB --job-name=$name $a --cpus-per-task=$cpus --mem=$mem --time=$tl ${extra[*]:-} --output=$out $W/smooth_job.sh $*" </dev/null)
  j=${j%%;*}
  [[ "$j" =~ ^[0-9]+$ ]] || { echo "sbatch gave no job id for $name: $j" >&2; exit 1; }
  record "$name" "$j" "$arr" "$cpus" "$tl" "$cap"
  echo "$name $j" >&2
}

if [ "${1:-}" = --status ]; then
  if [ ! -s JOBS.tsv ]; then echo "arms/fork6_smooth: no job recorded"; exit 0; fi
  tail -n +2 JOBS.tsv | while IFS=$'\t' read -r name cl id arr _c _t _cap sub; do
    s=$(ssh -o BatchMode=yes "$cl" "sacct -S 2026-12-14 -j $id -X -n -o State%20 | sort | uniq -c | tr -s ' ' | paste -sd' ' -" </dev/null 2>/dev/null) \
      || s="UNKNOWN (ssh to $cl failed: run 'hpc up $cl')"
    echo "arms/fork6_smooth $name $cl $id array=$arr submitted=$sub: ${s:-not in sacct yet}"
  done
  exit 0
fi

NT=$(($(wc -l < targets.tsv) - 1))
[ "$(awk -F'\t' 'NR==2{print $1}' targets.tsv)" = C02M22 ] || { echo "targets.tsv row 0 is not C02M22" >&2; exit 1; }
cmp -s targets.tsv ../default/targets.tsv || { echo "targets.tsv differs from ../default/targets.tsv" >&2; exit 1; }
# 0. stage
for f in arms proxy recipe core; do
  a=$(shasum -a 256 "$REPO/tools/t434/$f.py" | cut -d' ' -f1)
  b=$(remote "sha256sum $KIT/tools/t434/$f.py" </dev/null | cut -d' ' -f1)
  [ "$a" = "$b" ] || { echo "kit $KIT tools/t434/$f.py differs from this commit; nothing submitted" >&2; exit 1; }
done
remote "mkdir -p $W/grid $W/logs" </dev/null
rsync -a -e 'ssh -o BatchMode=yes' targets.tsv smooth_job.sh "$H:$W/"
# 1. probe (cap = 2 CPUs x 1 h)
if [ -z "$(jobid $PROBE)" ]; then
  submit $PROBE 0 2 8000M 1:00:00 2 -- task "$KIT" fork6_smooth/grid
  P0=$(jobid $PROBE)
  submit t434_smoothprogress_probe - 1 1000M 0:30:00 1 --dependency=after:${P0}_0 -- \
    progress "$W/logs/${PROBE}_${P0}_0.out" 3
fi
PID=$(jobid $PROBE)
# 2. batch
if [ -z "$(jobid $BATCH)" ]; then
  if live "$(states "$PID")"; then echo "PENDING $PID (probe)"; exit 0; fi
  if [ ! -s probe.tsv ]; then
    { printf 'job\tstate\telapsed_s\tcpus\tcpu_h\tmax_rss\n'
      remote "sacct -j $PID -n -P -o JobID,State,ElapsedRaw,AllocCPUS,MaxRSS" </dev/null | awk -F'|' -v id="$PID" '
        $1 == id"_0" {st = $2; e = $3; a = $4} $1 == id"_0.batch" {m = $5}
        END {printf "%s_0\t%s\t%d\t%d\t%.3f\t%s\n", id, st, e, a, e * a / 3600, m}'; } > probe.tsv
  fi
  read -r PST PE PCH <<< "$(awk -F'\t' 'NR==2{print $2, $3, $5}' probe.tsv)"
  case "$PST" in COMPLETED*) ;; *) echo "probe $PID ended $PST (fir:$W/logs); nothing more submitted" >&2; exit 1 ;; esac
  read -r PROJ AVAIL <<< "$(awk -v p="$PCH" -v n=$((NT - 1)) -v cap=$CAP 'BEGIN{printf "%.2f %.2f", p * n, cap - p - 1 - 1}')"
  printf 'probe_cpu_h\t%s\nprojection_cpu_h\t%s\navailable_cpu_h\t%s\n' "$PCH" "$PROJ" "$AVAIL" > plan.tsv
  if ! awk -v p="$PROJ" -v a="$AVAIL" 'BEGIN{exit !(p <= a)}'; then
    echo "STOP: projection $PROJ CPU-h > available $AVAIL CPU-h; nothing more submitted" >&2; exit 1
  fi
  T=$(hms "$(awk -v e="$PE" 'BEGIN{printf "%d", 1.5 * e + 900}')")
  BCAP=$(awk -v p="$PROJ" -v a="$AVAIL" 'BEGIN{x = 1.2 * p; if (x > a) x = a; printf "%d", x + 0.999}')
  submit $BATCH "1-$((NT - 1))%12" 2 8000M "$T" "$BCAP" -- task "$KIT" fork6_smooth/grid
  B0=$(jobid $BATCH)
  submit t434_smoothprogress_batch - 1 1000M 0:30:00 1 --dependency=after:${B0}_1 -- \
    progress "$W/logs/${BATCH}_${B0}_1.out" 3
fi
# 3. pull
ALL=$(awk -F'\t' 'NR>1{printf "%s%s", s, $3; s=","}' JOBS.tsv)
NR=$(remote "ls $W/grid/*.tsv 2>/dev/null | wc -l" </dev/null | tr -d ' ')
if [ "${NR:-0}" -lt "$NT" ]; then
  if live "$(states "$ALL")"; then echo "PENDING ${ALL//,/ } (${NR:-0} of $NT grid files)"; exit 0; fi
  echo "no live job and ${NR:-0} of $NT grid files; see fir:$W/logs" >&2; exit 1
fi
mkdir -p grid
rsync -a -e 'ssh -o BatchMode=yes' "$H:$W/grid/" grid/ --include='*.tsv' --exclude='*'
NG=$(ls grid/*.tsv 2>/dev/null | wc -l | tr -d ' ')
[ "$NG" -eq "$NT" ] || { echo "$NG grids in grid/, want $NT" >&2; exit 1; }
# 4. collect
COLLECTED=0
if [ ! -s ARM.tsv ] || [ -n "$(find grid -name '*.tsv' -newer ARM.tsv)" ]; then
  COLLECTED=1
  (cd "$REPO" && PYTHONPATH="$REPO/src:$REPO" "$PY" -m tools.t434.smooth_cap collect)
fi
# 5. cost and manifest
if [ ! -s cost.tsv ] && ! live "$(states "$ALL")"; then
  C=$(remote "sacct -S 2026-12-14 -j $ALL -X -n -P -o ElapsedRaw,AllocCPUS" </dev/null | awk -F'|' '{s+=$1*$2} END{printf "%.2f", s/3600}')
  printf 'cost_cpu_h\t%s\n' "$C" > cost.tsv
fi
OUTS=(targets.tsv smooth_job.sh probe.tsv plan.tsv JOBS.tsv ARM.tsv FORK6S.md pt_geometric_no_ceiling.tsv pt_arithmetic_no_ceiling.tsv)
for f in grid/*.tsv; do OUTS+=("$f"); done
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
