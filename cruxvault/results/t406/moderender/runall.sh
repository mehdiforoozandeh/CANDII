#!/bin/bash
# t406 E8: NB-mode render (re-scoring only). Rules: PREREG.md. Tool: tools/t406/moderender.py.
# Job body: slurm/t406/moderender_job.sh. Rebuild this folder:   bash runall.sh   (no arguments;
# skip-if-exists; no job in JOBS.txt is ever resubmitted). Rerun after each job ends; it prints PENDING
# while a job lives.
#   0. Fir code: frozen copy of tools/t406, the job body and the ../recipe target lists at $R/code
#   1. smoke: task 0 (C02M22, all chromosomes) alone; its sacct time sets the projection
#   1b. Fir val array (57 tasks, all chromosomes, afterok smoke) + a 30-minute progress check
#   2. projection = 57 tasks x smoke CPU-h; wall = ceil(57 / 12) x smoke time. Over 80 CPU-h or 10 h:
#      cancel that array and run chr21 only (PREREG.md cost rule). Recorded as `chroms` in JOBS.txt.
#   4. pull rows, checks, ncheck; `moderender collect` writes val_*.tsv, ncheck_*.tsv
#   5. gate pass: wait (PENDING) until the E6 seed predictions show 51 tracks per seed and the E6 seed
#      mean (control) shows 51; then the Nibi blind array (51 tasks: seed mean of modes, truth-matched
#      render into a NEW entry, score MOESM2 and MOESM4 raw) + progress check + collect (afterany);
#      then pull both entries' boards to a temp dir; `moderender tables` writes BLIND.md
#   6. cost (sacct ElapsedRaw x AllocCPUS); MANIFEST.tsv
# ssh exit 69/255: run `hpc up fir` or `hpc up nibi`.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
REPO=$(cd ../../../.. && pwd)
PY=${PY:-/Users/mforooz/miniforge3/envs/candii/bin/python}
R=/scratch/mforooz/t406/moderender                      # Fir and Nibi
CODE=$R/code
JOB=$REPO/slurm/t406/moderender_job.sh
RC=../recipe
NS=43; NP=14; NB=51
O=/scratch/mforooz/t406/E6                              # Nibi: E6 per-seed predictions, seed mean, fair covariates
SCORER=/scratch/mforooz/t399/entry/code
FP=/scratch/mforooz/t406/FP_blind
SRC=/scratch/mforooz/t406/entry/blind_t401_seed0_cap50M_fair      # grid lengths only (as E6)
REF=/scratch/mforooz/t406/entry/blind_final_trainval_3seed_truthmatched
AVG=/scratch/mforooz/t406/E5/avg_sum.h5
ENTRY=/scratch/mforooz/t406/entry/blind_final_trainval_3seed_truthmatched_mode

remote() {  # remote <host> <command>
  local rc=0
  ssh -o BatchMode=yes "$1" "$2" 2>/dev/null || rc=$?
  if [ "$rc" = 69 ] || [ "$rc" = 255 ]; then
    echo "ssh $1 exited $rc: the tunnel is down. Run 'hpc up $1', then rerun." >&2; exit "$rc"
  fi
  return "$rc"
}
jobline() { [ -f JOBS.txt ] && awk -F'\t' -v k="$1" '$1==k{print $2}' JOBS.txt | tail -1 || true; }
record() { printf '%s\t%s\n' "$1" "$2" >> JOBS.txt; }
sb() { local j; j=$(remote "$1" "sbatch --parsable --account=def-maxwl --gres=none $2"); echo "${j%%;*}"; }
states() { { remote "$1" "squeue -h -j $2 -o %T" || true; remote "$1" "sacct -S 2026-12-11 -j $2 -X -n -o State%20" || true; } </dev/null | tr -s ' \n' ' '; }
live() { case "$1" in *PENDING*|*RUNNING*|*REQUEUED*|*CONFIGURING*|*COMPLETING*) return 0 ;; esac; return 1; }
VAL_SB="--job-name=t406_e8_val --time=2:00:00 --cpus-per-task=8 --mem=32000M"   # 16000M: smoke 10004726 OOM

# 0. Fir code
if ! remote fir "test -f $CODE/tools/t406/moderender.py"; then
  remote fir "mkdir -p $CODE/tools/t406 $R/logs"
  rsync -a -e 'ssh -o BatchMode=yes' "$REPO/tools/__init__.py" "fir:$CODE/tools/" 2>/dev/null || true
  rsync -a --exclude __pycache__ -e 'ssh -o BatchMode=yes' "$REPO/tools/t406/" "fir:$CODE/tools/t406/"
  rsync -a -e 'ssh -o BatchMode=yes' "$JOB" $RC/targets_sparse.tsv $RC/targets_pefold.tsv "fir:$CODE/"
  echo "0 code: frozen copy at fir:$CODE" >&2
fi
FJ=$CODE/moderender_job.sh
# 1. smoke
if [ -z "$(jobline smoke)" ]; then
  S=$(sb fir "$VAL_SB --array=0 --output=$R/logs/%x_smoke_%A_%a.out $FJ val $CODE all")
  record smoke "$S"; echo "SUBMITTED smoke $S (Fir)"; exit 0
fi
# 1b. val array on all chromosomes, held behind the smoke (afterok)
if [ -z "$(jobline val)" ]; then
  A=$(sb fir "$VAL_SB --array=0-$((NS + NP - 1))%12 --dependency=afterok:$(jobline smoke) \
    --output=$R/logs/%x_%A_%a.out $FJ val $CODE all")
  record val "$A"
  record progress_val "$(sb fir "--job-name=t406_e8_progress --time=0:40:00 --cpus-per-task=1 --mem=1000M \
    --dependency=after:${A}_1 --output=$R/logs/%x_%j.out $FJ progress $R/logs/t406_e8_val_${A}_1.out 'bins;' 1")"
  echo "SUBMITTED val $A (Fir, all chromosomes, afterok smoke)"; exit 0
fi
# 2. projection from the smoke; over 80 CPU-h or 10 h wall: cancel the all-chromosome array, run chr21
if [ -z "$(jobline chroms)" ]; then
  S=$(jobline smoke); s=$(states fir "$S")
  if live "$s"; then echo "PENDING smoke $S (val $(jobline val) waits on it)"; exit 0; fi
  case "$s" in *COMPLETED*) ;; *) echo "smoke $S: $s; see fir:$R/logs" >&2; exit 1 ;; esac
  read -r SEC CPU <<< "$(remote fir "sacct -j $S -X -n -P -o ElapsedRaw,AllocCPUS" | head -1 | tr '|' ' ')"
  read -r CPUH WALLH CH <<< "$(awk -v s="$SEC" -v c="$CPU" -v n=$((NS + NP)) 'BEGIN{cpuh=n*s*c/3600; wall=int((n+11)/12)*s/3600;
    printf "%.1f %.2f %s", cpuh, wall, (cpuh > 80 || wall > 10) ? "chr21" : "all"}')"
  record smoke_seconds "$SEC"; record projected_cpu_h "$CPUH"; record projected_wall_h "$WALLH"; record chroms "$CH"
  echo "projection: $CPUH CPU-h, $WALLH h wall -> chroms $CH" >&2
  if [ "$CH" = chr21 ]; then
    remote fir "scancel $(jobline val) $(jobline progress_val)" || true
    record val_all_cancelled "$(jobline val)"
    A=$(sb fir "$VAL_SB --array=0-$((NS + NP - 1))%12 --output=$R/logs/%x_%A_%a.out $FJ val $CODE chr21")
    record val "$A"; echo "SUBMITTED val $A (Fir, chr21 only)"; exit 0
  fi
fi
CH=$(jobline chroms)
# 4. pull and collect
if [ ! -f val_summary.tsv ]; then
  NA=$(remote fir "ls $R/val_$CH/rows 2>/dev/null | grep -c '\.tsv$'" || true)
  if [ "${NA:-0}" -lt $((NS + NP)) ]; then
    if live "$(states fir "$(jobline val)")"; then echo "PENDING val $(jobline val): ${NA:-0} of $((NS + NP))"; exit 0; fi
    echo "no live job and ${NA:-0} of $((NS + NP)) rows; see fir:$R/logs" >&2; exit 1
  fi
  TMP=$(mktemp -d); trap 'rm -rf "$TMP"' EXIT
  rsync -a -e 'ssh -o BatchMode=yes' "fir:$R/val_$CH/" "$TMP/val/"
  PYTHONPATH="$REPO/src:$REPO" "$PY" -m tools.t406.moderender collect --rows "$TMP/val" --out . \
    --expected-pefold $NP --expected-sparse $NS
fi
# 5. gate and blind
GATE=$(awk -F'\t' '$1=="gate"{print $2}' val_summary.tsv)
if [ "$GATE" = pass ]; then
  if [ -z "$(jobline blind)" ]; then
    D=$(remote nibi "for d in $O/pred_s0 $O/pred_s1 $O/pred_s2 $O/pred_avg; do ls \$d/done 2>/dev/null | grep -c json || true; done" | tr '\n' ' ')
    read -r D0 D1 D2 DA <<< "$D"
    if [ "${D0:-0}" -lt $NB ] || [ "${D1:-0}" -lt $NB ] || [ "${D2:-0}" -lt $NB ] || [ "${DA:-0}" -lt $NB ]; then
      echo "PENDING E6: done markers pred_s0 ${D0:-0}, pred_s1 ${D1:-0}, pred_s2 ${D2:-0}, pred_avg ${DA:-0} of $NB"; exit 0
    fi
    remote nibi "test -s $O/cov_fair.tsv && test -s $REF/covariates.tsv" || { echo "E6 covariates missing" >&2; exit 1; }
    if remote nibi "test -e $ENTRY/raw"; then echo "$ENTRY/raw exists: already built; never resubmit" >&2; exit 1; fi
    remote nibi "mkdir -p $CODE/tools/t406 $R/logs $ENTRY/logs"
    rsync -a -e 'ssh -o BatchMode=yes' "$REPO/tools/__init__.py" "nibi:$CODE/tools/" 2>/dev/null || true
    rsync -a --delete --exclude __pycache__ -e 'ssh -o BatchMode=yes' "$REPO/tools/t406/" "nibi:$CODE/tools/t406/"
    rsync -a -e 'ssh -o BatchMode=yes' "$JOB" "nibi:$CODE/"
    remote nibi "cp $REF/covariates.tsv $ENTRY/covariates.tsv"
    B=$(sb nibi "--job-name=t406_e8_blind --time=4:00:00 --cpus-per-task=2 --mem=48G \
      --array=0-$((NB - 1))%12 --output=$R/logs/%x_%A_%a.out \
      $FJ blind $CODE $O/cov_fair.tsv $R/pred_mode $SRC $ENTRY $AVG $SCORER $O/pred_s0 $O/pred_s1 $O/pred_s2")
    record blind "$B"
    record progress_blind "$(sb nibi "--job-name=t406_e8_progress --time=0:40:00 --cpus-per-task=1 \
      --mem=1000M --dependency=after:${B}_0 --output=$R/logs/%x_%j.out \
      $FJ progress $R/logs/t406_e8_blind_${B}_0.out 'rendered' 1")"
    C=$(sb nibi "--job-name=t406_e8_collect --time=0:30:00 --cpus-per-task=2 --mem=8G \
      --dependency=afterany:$B --output=$R/logs/%x_%j.out \
      $FP/submit_fair_val.sh collect $FP/code $SCORER blind $ENTRY")
    record collect "$C"
    echo "SUBMITTED blind $B collect $C (Nibi)"; exit 0
  fi
  C=$(jobline collect); s=$(states nibi "$C")
  if live "$s"; then
    echo "PENDING collect $C; scored $(remote nibi "ls $ENTRY/scores 2>/dev/null | grep -c moesm4_" || echo 0) of $NB"; exit 0
  fi
  case "$s" in *COMPLETED*) ;; *) echo "collect $C: $s" >&2; exit 1 ;; esac
  if [ ! -f BLIND.md ]; then
    TB=$(mktemp -d); trap 'rm -rf "$TB"' EXIT
    for nm in ref mode; do
      [ $nm = ref ] && E=$REF || E=$ENTRY
      mkdir -p "$TB/$nm"
      for f in board_stats.tsv board_moesm2.tsv board_moesm4.tsv nmse.tsv; do
        rsync -a -e 'ssh -o BatchMode=yes' "nibi:$E/$f" "$TB/$nm/$f"
      done
    done
    awk -F'\t' '$1=="moesm2"&&$2=="all_published"{n=$7} END{if (n!=51) {print "n_scored " n " of 51" > "/dev/stderr"; exit 1}}' "$TB/mode/board_stats.tsv"
    PYTHONPATH="$REPO/src:$REPO" "$PY" -m tools.t406.moderender tables --ref "$TB/ref" --mode "$TB/mode" --out BLIND.md
  fi
else
  echo "gate $GATE: no blind score (PREREG.md)"
fi
# 6. cost and manifest
if ! grep -q '^cost_cpu_h_fir' JOBS.txt; then
  COST=$(remote fir "sacct -S 2026-12-11 -j $(jobline smoke),$(jobline val),$(jobline progress_val),$(jobline smoke_oom_16G) -X -n -P -o ElapsedRaw,AllocCPUS" | awk -F'|' '{s+=$1*$2} END{printf "%.1f", s/3600}')
  record cost_cpu_h_fir "$COST"
fi
if [ -n "$(jobline collect)" ] && ! grep -q '^cost_cpu_h_nibi' JOBS.txt; then
  COST=$(remote nibi "sacct -S 2026-12-11 -j $(jobline blind),$(jobline progress_blind),$(jobline collect) -X -n -P -o ElapsedRaw,AllocCPUS" | awk -F'|' '{s+=$1*$2} END{printf "%.1f", s/3600}')
  record cost_cpu_h_nibi "$COST"
fi
OUTS=(PREREG.md val_summary.tsv val_effects.tsv val_effects_class.tsv val_arms.tsv val_decomp.tsv val_per_target.tsv val_checks.tsv ncheck_per_target.tsv ncheck_summary.tsv JOBS.txt)
[ -f BLIND.md ] && OUTS+=(BLIND.md)
if [ ! -s MANIFEST.tsv ] || { [ -f BLIND.md ] && ! grep -q '^BLIND.md' MANIFEST.tsv; }; then
  { printf 'path\tbytes\tsha256\twhere\n'
    for f in "${OUTS[@]}"; do printf '%s\t%s\t%s\tgit\n' "$f" "$(wc -c < "$f" | tr -d ' ')" "$(shasum -a 256 "$f" | cut -d' ' -f1)"; done
    printf 'val\t\t\tfir:%s/val_%s\n' "$R" "$CH"
    [ -n "$(jobline blind)" ] && printf 'entry\t\t\tnibi:%s\n' "$ENTRY"
    true; } > MANIFEST.tsv
fi
bad=0; nrow=0
while IFS=$'\t' read -r p b h w; do
  [ "$w" = git ] || continue
  [ "$p" = JOBS.txt ] && continue          # JOBS.txt grows after the manifest (cost lines)
  nrow=$((nrow + 1))
  [ "$(shasum -a 256 "$p" | cut -d' ' -f1)" = "$h" ] || { echo "MISMATCH $p" >&2; bad=$((bad + 1)); }
done < <(tail -n +2 MANIFEST.tsv)
echo "check: $((nrow - bad)) of $nrow outputs match MANIFEST.tsv"
[ "$bad" = 0 ]
