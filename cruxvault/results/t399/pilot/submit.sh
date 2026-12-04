#!/bin/zsh
# submit.sh <stage> <exp> [cpus] [mem] [time] [dependency ids colon-separated]
STAGE=$1; EXP=$2; C=${3:-4}; M=${4:-16G}; T=${5:-0-12:00}; DEP=$6
DEPOPT=""; [ -n "$DEP" ] && DEPOPT="--dependency=afterok:$DEP"
SAFE=${EXP//./_}
hpc run solar "sbatch --parsable -A compbio-lab -w cs-venus-03 -J e4_${STAGE}_${SAFE} -c $C --mem=$M -t $T $DEPOPT --output=/localscratch/mfa76/epi4d_pilot/logs/%x-%j.out <<\"EOF2\"
#!/bin/bash
set -euo pipefail
R=/localscratch/mfa76/epi4d_pilot
source \$R/code/pilot/pilot_env.sh
source \$R/env/miniforge/etc/profile.d/conda.sh
conda activate epi4d_py
echo \"== $STAGE $EXP job \$SLURM_JOB_ID \$(hostname) \$(date -u)\"
python \$R/code/pilot/pilot_run.py $STAGE $EXP
echo \"== done \$(date -u)\"
EOF2" < /dev/null
