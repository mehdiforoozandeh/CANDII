#!/bin/bash
# t434 C6 proxy: Max's recipe on the Max-head seed 0 (train-only), the validation targets, the
# pilot chromosomes chr1, chr8, chr21. Rebuilds this folder:
#
#   bash runall.sh            (no arguments; Fir only; skips what exists; never resubmits a name
#                              recorded in JOBS.tsv)
#   bash runall.sh --status   one line per JOBS.tsv job (name, id, state); exits 0
#
# Tool: tools/t434/proxy.py. Job body: slurm/t434/proxy_job.sh. Submitter (budget gate + ledger):
# slurm/t434/submit_proxy.sh. Steps:
#   0. kit       kit T434C6 absent on Fir: push it (tools/onion_kit/push_kit.sh); never refreshed
#   1. targets   targets.tsv (proxy.py targets, Fir login node, stdlib python3)
#   2. probe     array task 0 (8 CPUs, 32000M, 3 h) and a 25-min progress check
#   3. array     after the probe COMPLETED: probe.tsv (sacct ElapsedRaw x AllocCPUS, MaxRSS); the
#                projection probe x n targets must be <= CAP, else STOP (nothing more submitted);
#                then tasks 1..n-1 (%12) and a progress check of task 1
#   4. collect   pull the grid rows; proxy.py collect writes grid.tsv, proxy_per_target.tsv,
#                proxy_summary.tsv and PROXY.md (with the probe's cost); `PENDING <ids>` while a
#                job lives
#   5. cost (sacct over every JOBS.tsv id) once every target has a grid row
#   6. MANIFEST.tsv (git rows written once, then re-hashed on every run)
# Cluster outputs: /scratch/mforooz/t434/proxy/{pred,grid,logs}. ssh exit 69/255: `hpc up fir`.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
REPO=$(cd ../../../.. && pwd)
PY=${PY:-/Users/mforooz/miniforge3/envs/candii/bin/python}
H=fir
KIT=/project/def-maxwl/mforooz/onion_kit/T434C6
R=/scratch/mforooz/t434/proxy
CAP=80
SUB="$REPO/slurm/t434/submit_proxy.sh"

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

if [ "${1:-}" = --status ]; then
  if [ ! -s JOBS.tsv ]; then echo "proxy: no job recorded"; exit 0; fi
  tail -n +2 JOBS.tsv | while IFS=$'\t' read -r name cl id arr _c _t _cap sub; do
    s=$(ssh -o BatchMode=yes "$cl" "sacct -S 2026-12-13 -j $id -X -n -o State%20 | sort | uniq -c | tr -s ' ' | paste -sd' ' -" </dev/null 2>/dev/null) \
      || s="UNKNOWN (ssh to $cl failed: run 'hpc up $cl')"
    [ -n "$s" ] || s=$(ssh -o BatchMode=yes "$cl" "squeue -h -j $id -o %T | sort | uniq -c | tr -s ' ' | paste -sd' ' -" </dev/null 2>/dev/null || true)
    echo "proxy $name $cl $id array=$arr submitted=$sub: ${s:-not in sacct or squeue}"
  done
  exit 0
fi

# 0. kit
if ! remote "test -f $KIT/tools/t434/proxy.py"; then
  (cd "$REPO" && bash tools/onion_kit/push_kit.sh --cluster fir T434C6) >&2
fi
# 1. targets
if [ ! -s targets.tsv ]; then
  remote "mkdir -p $R && cd $KIT && python3 -m tools.t434.proxy targets \
    --tables /project/def-maxwl/mforooz/ONION/tables/eic_v1_3 \
    --evalset /project/def-maxwl/mforooz/ONION/eval/eic_v1_3/evalset.json --out $R/targets.tsv" >&2
  rsync -a -e 'ssh -o BatchMode=yes' "$H:$R/targets.tsv" targets.tsv
fi
N=$(($(wc -l < targets.tsv) - 1))
# 2. probe
if [ -z "$(jobid t434_proxy_probe)" ]; then
  P=$(bash "$SUB" probe)
  bash "$SUB" progress t434_proxy_progress_probe t434_proxy_probe "$P" 0 >/dev/null
  echo "PENDING $P"; exit 0
fi
P=$(jobid t434_proxy_probe)
# 3. array
if [ -z "$(jobid t434_proxy)" ]; then
  s="$(states "$P")"
  if live "$s"; then echo "PENDING $P"; exit 0; fi
  case "$s" in *COMPLETED*) ;; *) echo "probe $P failed: $s ($R/logs/t434_proxy_probe_${P}_0.out)" >&2; exit 1 ;; esac
  if [ ! -s probe.tsv ]; then
    remote "sacct -j $P -n -P -o JobID,ElapsedRaw,AllocCPUS,MaxRSS" | awk -F'|' -v id="$P" '
      $1 == id"_0" {e = $2; c = $3} $1 == id"_0.batch" {m = $4}
      END {printf "job\telapsed_s\tcpus\tcpu_h\tmax_rss\n%s_0\t%d\t%d\t%.3f\t%s\n", id, e, c, e * c / 3600, m}' > probe.tsv
  fi
  PCH=$(awk -F'\t' 'NR==2{print $4}' probe.tsv)
  read -r PROJ ACAP <<< "$(awk -v p="$PCH" -v n="$N" -v cap=$CAP 'BEGIN{
    a = p * (n - 1) * 1.25; if (a > cap - p) a = cap - p; printf "%.1f %.0f", p * n, a + 0.999}')"
  echo "probe $P: $PCH CPU-h for 1 target; projection $PROJ CPU-h for $N targets (cap $CAP)" >&2
  awk -v p="$PROJ" -v c=$CAP 'BEGIN{exit !(p <= c)}' \
    || { echo "STOP: projection $PROJ CPU-h > cap $CAP; nothing more submitted" >&2; exit 1; }
  A=$(bash "$SUB" array "$N" "$ACAP")
  bash "$SUB" progress t434_proxy_progress_array t434_proxy "$A" 1 >/dev/null
fi
# 4. pull and collect
IDS="$P,$(jobid t434_proxy)"; IDS=${IDS%,}
TMP=$(mktemp -d); trap 'rm -rf "$TMP"' EXIT
rsync -a -e 'ssh -o BatchMode=yes' "$H:$R/grid/" "$TMP/grid/" 2>/dev/null || true
NG=$(ls "$TMP/grid" 2>/dev/null | grep -c '\.tsv$' || true)
# 5. cost, once every target has a grid row (before collect, so PROXY.md carries it)
if [ "$NG" -ge "$N" ] && [ ! -s cost.tsv ] && ! live "$(states "$IDS")"; then
  ALL=$(awk -F'\t' 'NR>1{printf "%s%s", s, $3; s=","}' JOBS.tsv)
  C=$(remote "sacct -S 2026-12-13 -j $ALL -X -n -P -o ElapsedRaw,AllocCPUS" | awk -F'|' '{s+=$1*$2} END{printf "%.1f", s/3600}')
  printf 'cost_cpu_h\t%s\n' "$C" > cost.tsv
fi
PL=""
if [ -s probe.tsv ]; then
  PL=$(awk -F'\t' -v n="$N" 'NR==2{printf "Probe (Fir job %s, 1 target, predict and score): %s s on %s CPUs = %s CPU-h; MaxRSS %s. Projection: %s x %d targets = %.1f CPU-h (cap 80).", $1, $2, $3, $4, $5, $4, n, $4 * n}' probe.tsv)
fi
COST=$(awk -F'\t' '$1=="cost_cpu_h"{print $2}' cost.tsv 2>/dev/null || true)
[ -n "$COST" ] && PL="$PL Measured total: $COST CPU-h (sacct ElapsedRaw x AllocCPUS over every JOBS.tsv id)."
if [ "$NG" -gt 0 ]; then
  PYTHONPATH="$REPO/src:$REPO" "$PY" -m tools.t434.proxy collect --grid "$TMP/grid" --out . \
    --targets targets.tsv --probe-line "$PL"
fi
if [ "$NG" -lt "$N" ]; then
  if live "$(states "$IDS")"; then echo "PENDING ${IDS//,/ } ($NG of $N grid rows)"; exit 0; fi
  echo "no live job and $NG of $N grid rows; see fir:$R/logs" >&2; exit 1
fi
# 6. manifest
OUTS=(PROXY.md proxy_summary.tsv proxy_per_target.tsv grid.tsv targets.tsv probe.tsv cost.tsv JOBS.tsv)
if ! grep -q $'\tgit$' MANIFEST.tsv 2>/dev/null; then
  { printf 'path\tbytes\tsha256\twhere\n'
    for f in "${OUTS[@]}"; do printf '%s\t%s\t%s\tgit\n' "$f" "$(wc -c < "$f" | tr -d ' ')" "$(shasum -a 256 "$f" | cut -d' ' -f1)"; done
    printf 'pred\t\t\tfir:%s/pred\n' "$R"
    printf 'grid\t\t\tfir:%s/grid\n' "$R"; } > MANIFEST.tsv
fi
bad=0; nrow=0
while IFS=$'\t' read -r p b h w; do
  [ "$w" = git ] || continue
  nrow=$((nrow + 1))
  [ "$(shasum -a 256 "$p" | cut -d' ' -f1)" = "$h" ] || { echo "MISMATCH $p" >&2; bad=$((bad + 1)); }
done < <(tail -n +2 MANIFEST.tsv)
echo "check: $((nrow - bad)) of $nrow outputs match MANIFEST.tsv"
[ "$bad" = 0 ]
