#!/bin/bash
#SBATCH --account=def-maxwl
#SBATCH --job-name=e4redo_dn_pilot
#SBATCH --cpus-per-task=2
#SBATCH --mem=8000M
#SBATCH --time=12:00:00
#SBATCH --output=/scratch/mforooz/epi4d_build/encode_redo/dnase/logs/leader_%x_%j.out
# Caper leader for one DNase unit: caper run of dnase-seq-pipeline v3.0.0 with a local SIF and a per-unit file DB
# (call cache), run from the pipeline repo root (the WDL read_json()s wdl/*.json by relative path).
#   UNIT=<unit> sbatch --export=ALL dnase_pilot_leader.sbatch
set -u
D=/scratch/mforooz/epi4d_build/encode_redo/dnase
source /project/def-maxwl/mforooz/EIC_REPRO/003_pipeline/runner/env.sh
cd /scratch/mforooz/epi4d_build/encode_redo/pipelines/dnase-seq-pipeline
mkdir -p $D/db
echo "start $(date -u) $UNIT $(hostname)"
caper run dnase.wdl -c $D/caper.conf -i $D/json/$UNIT.json \
  --singularity $D/sif/dnase-seq-pipeline_v3.0.0.sif \
  --file-db $D/db/$UNIT --str-label $UNIT --max-concurrent-tasks 8 --options /scratch/mforooz/epi4d_build/encode_redo/dnase/cromwell_options.json --metadata-output $D/metadata_$UNIT.json
rc=$?
echo "end $(date -u) rc=$rc"
exit $rc
