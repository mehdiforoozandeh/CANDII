#!/bin/bash
# t434 next/proto_train submitter (laptop): slurm/t434/submit_single.sh with its own scratch root,
# ledger, job-name prefix and config folder. Same modes and arguments (kit, train, corerun, score).
#   root    /scratch/mforooz/t434/proto/train (kit, runs, cores, logs)
#   ledger  cruxvault/results/t434/next/proto_train/JOBS.tsv
#   names   t434_pt_*
#   configs tools/minicandi/configs/t434/proto_train/<name>.json
set -euo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REPO=$(cd "$HERE/../.." && pwd)
export SG_ROOT=/scratch/mforooz/t434/proto/train
export SG_LEDGER=$REPO/cruxvault/results/t434/next/proto_train/JOBS.tsv
export SG_PREFIX=t434_pt_
export SG_CFGDIR=proto_train
export SG_STORE=$SG_ROOT/cores
export SG_KIT_FILES="tools/minicandi/components.py tools/minicandi/losses.py tools/minicandi/rungs/unet.py tools/t434/core.py"
exec bash "$HERE/submit_single.sh" "$@"
