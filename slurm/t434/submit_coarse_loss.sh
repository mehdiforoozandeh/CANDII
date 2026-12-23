#!/bin/bash
# t434 coarse-scale loss lead. Runs on the laptop, from the lead's worktree.
#
#   bash slurm/t434/submit_coarse_loss.sh setup    folders and the two single-seed store links
#   bash slurm/t434/submit_coarse_loss.sh probe    loss magnitudes of the unchanged model
#   bash slurm/t434/submit_coarse_loss.sh base     score the unchanged model (seed 0), pilot board
#   SEEDK=1 bash slurm/t434/submit_coarse_loss.sh baseseed   the same for another seed (noise)
#   bash slurm/t434/submit_coarse_loss.sh train    train the coarse-loss run, seed 0
#   bash slurm/t434/submit_coarse_loss.sh arm      predict + score the coarse-loss run (after train)
#   DRY_RUN=1 prints the sbatch lines. SUFFIX=<s> gives a fresh job name for a retry.
# Every job is recorded in cruxvault/results/t434/leads/coarse-loss/JOBS.tsv; a recorded name is
# refused. The lead's cap is 130 CPU-h reserved (tasks x CPUs x time limit), checked here.
set -euo pipefail
REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
H=fir
KIT=/project/def-maxwl/mforooz/onion_kit/${KITID:-T434LCOARSELOSS3}
X=/scratch/mforooz/t434/leads/coarse-loss
O=/project/def-maxwl/mforooz/ONION
D=$REPO/cruxvault/results/t434/leads/coarse-loss
JOBS=$D/JOBS.tsv
CAPMAX=365   # 130, plus 10 for the fix and its check, plus 225 for the retrain (raised 2026-12-19)
EXCL=fc30606,fc30625,fc10713,fc10715,fc30601,fc30568,fc30605,fc30564,fc30654,fc30435,fc30562,fc30355,fc30570,fc30455,fc30659,fc30565,fc30613,fc30649,fc30238,fc30132
DRY=${DRY_RUN:-0}; SX=${SUFFIX:-}
JB=$KIT/slurm/t434/coarse_loss_job.sh
die() { echo "submit_coarse_loss: $*" >&2; exit 2; }
remote() {
  local rc=0
  ssh -o BatchMode=yes "$H" "$1" </dev/null 2>/dev/null || rc=$?
  if [ "$rc" = 69 ] || [ "$rc" = 255 ]; then
    echo "ssh $H exited $rc: the tunnel is down. Run 'hpc up $H', then rerun." >&2; exit 69
  fi
  return "$rc"
}
recorded() { [ -f "$JOBS" ] && awk -F'\t' -v n="$1" 'NR>1 && $1==n{print $3}' "$JOBS" | tail -1 || true; }
used() { [ -f "$JOBS" ] && awk -F'\t' 'NR>1{s+=$7} END{print s+0}' "$JOBS" || echo 0; }
submit() {  # submit <name> <array|-> <n tasks> <cpus> <time h:mm:ss> <mem> <extra sbatch> <command...>
  local name=$1 arr=$2 n=$3 cpus=$4 tl=$5 mem=$6 extra=$7; shift 7
  [ -z "$(recorded "$name")" ] || die "refused: $name is already in $JOBS"
  [ "${mem%M}" -le $((cpus * 4000)) ] || die "$name: mem $mem above 4000M x $cpus CPUs"
  local cap; cap=$(awk -v n="$n" -v c="$cpus" -v t="$tl" 'BEGIN{split(t, p, ":"); x = n * c * (p[1] + p[2] / 60 + p[3] / 3600); printf "%.1f", x}')
  awk -v u="$(used)" -v c="$cap" -v m="$CAPMAX" 'BEGIN{exit !(u + c <= m)}' \
    || die "$name: +$cap CPU-h would pass the lead cap of $CAPMAX (reserved so far $(used))"
  local a="" out="$X/logs/%x_%j.out"
  [ "$arr" != - ] && { a="--array=$arr"; out="$X/logs/%x_%A_%a.out"; }
  local line="sbatch --parsable --account=def-maxwl --gres=none --export=ALL --exclude=$EXCL --job-name=$name $a --cpus-per-task=$cpus --time=$tl --mem=$mem $extra --output=$out $*"
  if [ "$DRY" = 1 ]; then echo "DRY (+$cap CPU-h, reserved so far $(used)) $line"; return; fi
  local id
  id=$(remote "mkdir -p $X/logs && $line" | tail -1 | cut -d';' -f1)
  [[ "$id" =~ ^[0-9]+$ ]] || die "$name: sbatch gave '$id'"
  [ -f "$JOBS" ] || printf 'name\tcluster\tjob_id\tarray\tcpus\ttime_limit\tcpu_h_cap\tsubmitted_utc\n' > "$JOBS"
  printf '%s\tfir\t%s\t%s\t%s\t%s\t%s\t%s\n' "$name" "$id" "$arr" "$cpus" "$tl" "$cap" \
    "$(date -u +%Y-%m-%dT%H:%M:%SZ)" >> "$JOBS"
  echo "$name: $id (+$cap CPU-h, reserved now $(used))"
}
case "${1:-}" in
  setup)
    remote "mkdir -p $X/logs $X/scores $X/runs/base_mm_nd_trainonly_coarse/seed0 \
      $X/store/base_mm_nd_trainonly $X/store/base_mm_nd_trainonly_coarse/seed0/val \
      && ln -sfn /scratch/mforooz/t434/cores/base_mm_nd_trainonly/seed0 $X/store/base_mm_nd_trainonly/ens_arithmetic \
      && ln -sfn seed0 $X/store/base_mm_nd_trainonly_coarse/ens_arithmetic \
      && test -d $KIT/tools/t434 && ls -l $X/store/*/" ;;
  probe)
    submit "t434_coarse-loss_probe$SX" - 1 2 0:20:00 8000M "" "$JB" probe "$KIT" ;;
  base)
    submit "t434_coarse-loss_base$SX" - 1 2 0:45:00 8000M "" "$JB" base "$KIT" ;;
  baseseed)   # SEEDK=1|2: score another seed of the unchanged model; the job script runs from scratch
    K=${SEEDK:?SEEDK}
    [ "$DRY" = 1 ] || {
      remote "mkdir -p $X/code $X/store_s$K/base_mm_nd_trainonly && ln -sfn /scratch/mforooz/t434/cores/base_mm_nd_trainonly/seed$K $X/store_s$K/base_mm_nd_trainonly/ens_arithmetic"
      rsync -e 'ssh -o BatchMode=yes' "$REPO/slurm/t434/coarse_loss_job.sh" "$H:$X/code/coarse_loss_job.sh" || die "job script upload failed"
    }
    submit "t434_coarse-loss_base_s$K$SX" - 1 2 "${TL:-0:35:00}" 8000M "" "$X/code/coarse_loss_job.sh" baseseed "$KIT" "$K" ;;
  basesub)    # SEEDK=k CHR=chr21 TAG=_chr21: the unchanged model rendered on a chromosome subset
    K=${SEEDK:?SEEDK}
    [ "$DRY" = 1 ] || rsync -e 'ssh -o BatchMode=yes' "$REPO/slurm/t434/coarse_loss_job.sh" "$H:$X/code/coarse_loss_job.sh" || die "upload failed"
    submit "t434_coarse-loss_base_s$K${TAG:?TAG}$SX" - 1 2 "${TL:-0:12:00}" 8000M "" "$X/code/coarse_loss_job.sh" baseseed "$KIT" "$K" "${CHR:?CHR}" "$TAG" ;;
  armsub)     # CHR=chr21 TAG=_chr21: predict + score the coarse-loss run on a chromosome subset
    remote "test -s $X/runs/base_mm_nd_trainonly_coarse/seed0/DONE" || die "the coarse-loss run has no DONE"
    [ "$DRY" = 1 ] || rsync -e 'ssh -o BatchMode=yes' "$REPO/slurm/t434/coarse_loss_job.sh" "$H:$X/code/coarse_loss_job.sh" || die "upload failed"
    submit "t434_coarse-loss_arm${TAG:?TAG}$SX" "${TASKS:-0-42}%12" "${NTASKS:-43}" 2 "${TL:-0:10:00}" 8000M "" "$X/code/coarse_loss_job.sh" armsub "$KIT" "${CHR:?CHR}" "$TAG" ;;
  resume)     # DEP=<job id>: continue the coarse-loss training after a job that hit its limit
    submit "t434_coarse-loss_train_r${RN:-1}" - 1 12 "${TL:-3:15:00}" 48000M "--dependency=afterany:${DEP:?DEP}" \
      "$KIT/slurm/minicandi/train.sh" "$KIT" "$X/configs/base_mm_nd_trainonly_coarse.json" "$O/tables/eic_v1_3" 0 \
      "$X/runs/base_mm_nd_trainonly_coarse/seed0" cpu ;;
  gradcheck)  # WHICH=unchanged|coarse: the no-training gradient check (needs a kit with the fixed term)
    [ "$DRY" = 1 ] || rsync -e 'ssh -o BatchMode=yes' "$REPO/slurm/t434/coarse_loss_job.sh" "$H:$X/code/coarse_loss_job.sh" || die "upload failed"
    submit "t434_coarse-loss_gradcheck_${WHICH:?WHICH}$SX" - 1 2 "${TL:-0:25:00}" 8000M "" "$X/code/coarse_loss_job.sh" gradcheck "$KIT" "$WHICH" ;;
  fx)         # the retrain with the fixed pooled size (PI ruling 2026-12-18): training, then by
              # dependency the chr21 prediction and scoring, then the shape diagnostic (the gate)
    RN=base_mm_nd_trainonly_coarse_fixed
    LCFG=$REPO/tools/minicandi/configs/t434/$RN.json
    CFG=$X/configs/$RN.json
    [ -s "$LCFG" ] || die "$LCFG missing"
    if [ "$DRY" != 1 ]; then
      remote "mkdir -p $X/configs $X/code $X/runs/$RN/seed0"
      rsync -e 'ssh -o BatchMode=yes' "$LCFG" "$H:$CFG" || die "config upload failed"
      rsync -e 'ssh -o BatchMode=yes' "$REPO/slurm/t434/coarse_loss_job.sh" "$D/diag_shape.py" "$D/diag_job.sh" "$H:$X/code/" || die "upload failed"
    fi
    submit "t434_coarse-loss_fx_train$SX" - 1 12 "${TL:-8:00:00}" 48000M "" \
      "$KIT/slurm/minicandi/train.sh" "$KIT" "$CFG" "$O/tables/eic_v1_3" 0 "$X/runs/$RN/seed0" cpu
    T1=$(recorded "t434_coarse-loss_fx_train$SX")
    submit "t434_coarse-loss_fx_arm_chr21$SX" "0-42%12" 43 2 0:10:00 8000M "--dependency=afterok:$T1" \
      "$X/code/coarse_loss_job.sh" armsub "$KIT" chr21 _chr21 "$RN" fixed
    T2=$(recorded "t434_coarse-loss_fx_arm_chr21$SX")
    submit "t434_coarse-loss_fx_diag$SX" - 1 1 0:15:00 4000M "--dependency=afterany:$T2" \
      "$X/code/diag_job.sh" diag_shape_fixed.tsv "$X/store_fixed_chr21/$RN/seed0/val" ;;
  fxgate)     # the shape gate on the unfinished retrain's checkpoint: 4 targets on chr21, own store
    RN=base_mm_nd_trainonly_coarse_fixed
    [ "$DRY" = 1 ] || rsync -e 'ssh -o BatchMode=yes' "$REPO/slurm/t434/coarse_loss_job.sh" "$D/diag_shape.py" "$D/diag_job.sh" "$H:$X/code/" || die "upload failed"
    submit "t434_coarse-loss_fxp_arm_chr21$SX" "${GATE_TASKS:?GATE_TASKS}" 4 2 0:10:00 8000M "" \
      "$X/code/coarse_loss_job.sh" armsub "$KIT" chr21 _chr21 "$RN" fixedpartial partial
    T2=$(recorded "t434_coarse-loss_fxp_arm_chr21$SX")
    submit "t434_coarse-loss_fxp_diag$SX" - 1 1 0:15:00 4000M "--dependency=afterany:$T2" \
      "$X/code/diag_job.sh" diag_shape_fixedpartial.tsv "$X/store_fixedpartial_chr21/$RN/seed0/val" ;;
  fxresume)   # continue the retrain, then by dependency the chr21 scoring and the diagnostic
    RN=base_mm_nd_trainonly_coarse_fixed
    [ "$DRY" = 1 ] || rsync -e 'ssh -o BatchMode=yes' "$REPO/slurm/t434/coarse_loss_job.sh" "$D/diag_shape.py" "$D/diag_job.sh" "$H:$X/code/" || die "upload failed"
    submit "t434_coarse-loss_fx_train_r1$SX" - 1 12 "${TL:-4:00:00}" 48000M "" \
      "$KIT/slurm/minicandi/train.sh" "$KIT" "$X/configs/$RN.json" "$O/tables/eic_v1_3" 0 "$X/runs/$RN/seed0" cpu
    T1=$(recorded "t434_coarse-loss_fx_train_r1$SX")
    submit "t434_coarse-loss_fx_arm_chr21_b$SX" "0-42%12" 43 2 0:10:00 8000M "--dependency=afterok:$T1" \
      "$X/code/coarse_loss_job.sh" armsub "$KIT" chr21 _chr21 "$RN" fixed
    T2=$(recorded "t434_coarse-loss_fx_arm_chr21_b$SX")
    submit "t434_coarse-loss_fx_diag_b$SX" - 1 1 0:15:00 4000M "--dependency=afterany:$T2" \
      "$X/code/diag_job.sh" diag_shape_fixed.tsv "$X/store_fixed_chr21/$RN/seed0/val" ;;
  fxpilot)    # the finished retrain on chr1, chr8 and chr21: predict + render + score, own store
    RN=base_mm_nd_trainonly_coarse_fixed
    remote "test -s $X/runs/$RN/seed0/DONE" || die "the retrain has no DONE"
    [ "$DRY" = 1 ] || rsync -e 'ssh -o BatchMode=yes' "$REPO/slurm/t434/coarse_loss_job.sh" "$H:$X/code/" || die "upload failed"
    submit "t434_coarse-loss_fx_arm_pilot$SX" "${TASKS:-0-42}%12" "${NTASKS:-43}" 2 "${TL:-0:35:00}" 8000M "" \
      "$X/code/coarse_loss_job.sh" armsub "$KIT" chr1,chr8,chr21 _pilot "$RN" fixed ;;
  train)
    # the config is written after the probe (its weight comes from probe.json), so it travels
    # by itself to the lead's scratch folder; the kit holds the code only
    LCFG=$REPO/tools/minicandi/configs/t434/base_mm_nd_trainonly_coarse.json
    CFG=$X/configs/base_mm_nd_trainonly_coarse.json
    [ -s "$LCFG" ] || die "$LCFG missing"
    if [ "$DRY" != 1 ]; then
      remote "mkdir -p $X/configs"
      rsync -e 'ssh -o BatchMode=yes' "$LCFG" "$H:$CFG" || die "config upload failed"
      remote "test -s $CFG" || die "$CFG missing on $H"
    fi
    submit "t434_coarse-loss_train$SX" - 1 12 "${TL:-5:50:00}" 48000M "" \
      "$KIT/slurm/minicandi/train.sh" "$KIT" "$CFG" "$O/tables/eic_v1_3" 0 \
      "$X/runs/base_mm_nd_trainonly_coarse/seed0" cpu ;;
  arm)
    remote "test -s $X/runs/base_mm_nd_trainonly_coarse/seed0/DONE" || die "the coarse-loss run has no DONE"
    submit "t434_coarse-loss_arm$SX" "${TASKS:-0-42}%12" "${NTASKS:-43}" 2 "${TL:-0:38:00}" 8000M "" "$JB" arm "$KIT" ;;
  *) die "mode: setup, probe, base, baseseed, train or arm" ;;
esac
