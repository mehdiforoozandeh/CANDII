#!/bin/bash
# t434 latent_loss round 3: submit the arms named on the command line (run on the Solar head node).
#   bash latent_loss3_submit.sh plain crps3 plain121 [wpos crps3_wpos]
E=/project/compbio-lab/mfa76/explore/latent_loss
for a in "$@"; do
  case $a in
    plain)      SET='{}' ;;
    crps3)      SET='{"loss_crps_weight": 3}' ;;
    plain121)   SET='{"windows_seen": 193600}' ;;
    wpos)       SET='{"position_mask_prob": 0.5, "position_mask_frac": 0.25, "position_mask_span_bins": 40}'; export CODE=$E/code_m ;;
    crps3_wpos) SET='{"loss_crps_weight": 3, "position_mask_prob": 0.5, "position_mask_frac": 0.25, "position_mask_span_bins": 40}'; export CODE=$E/code_m ;;
    *) echo "unknown arm $a"; exit 2 ;;
  esac
  sbatch -p cs-gpu-research -J ll3_$a -o $E/logs/%x-%j.out ${CODE:-$E/code}/slurm/t434/latent_loss3_solar.sh $a "0 1 2" "$SET"
done
