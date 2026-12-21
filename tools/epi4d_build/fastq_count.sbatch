#!/bin/bash
#SBATCH --account=def-maxwl
#SBATCH --job-name=epi4d_fastq_cnt
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=03:00:00
#SBATCH --requeue
#SBATCH --output=/scratch/mforooz/epi4d_build/fastq/logs/cnt_%A_%a.out
# Count of one aligned FASTQ-route unit by the ENCODE route's code: `epi4d build <mid> --stage all --gates`
# with base_source our_filter (the assay's ENCODE filter, bam2ta, xcor for ChIP-seq, the base view and its
# halves), on a one-measurement catalogue (fastq_catalogue.py). Gate (b) (our count = MACS2 pileup) is the
# check of the count. After a pass: the FASTQ of the unit is deleted; the raw BAM is deleted for route G and
# kept for the anchors (route A). A unit not yet aligned exits 0 with ledger state "waiting".
#   KIT=<code dir with tools/> UNITS=<tsv> sbatch --array=...%K --export=ALL fastq_count.sbatch
exec 2>&1
set -uo pipefail
B=/scratch/mforooz/epi4d_build/fastq; UNITS=${UNITS:-$B/code/fastq_units.tsv}; KIT=${KIT:?}
CFG=$B/code/fastq_nibi.json; C=$B/count
col(){ awk -F'\t' -v i=$((SLURM_ARRAY_TASK_ID+2)) -v c="$1" 'NR==1{for(k=1;k<=NF;k++)h[$k]=k} NR==i{print $h[c]}' $UNITS; }
U=$(col unit); ROUTE=$(col route); L=$B/meta/ledger.d/$U.cnt.tsv; mkdir -p $B/meta/ledger.d $B/meta/locks
led(){ printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$U" "$1" "$(date -u +%FT%TZ)" "${SLURM_ARRAY_JOB_ID:-0}_${SLURM_ARRAY_TASK_ID:-0}" "$(hostname)" "${2:-}" > $L; }
echo "start $(date -u) $(hostname) $U restart=${SLURM_RESTART_COUNT:-0}"
[ -s $B/bam/$U.raw.bam ] && [ -s $B/meta/$U.align.txt ] || { led waiting "not aligned"; exit 0; }
mkdir $B/meta/locks/$U.lock 2>/dev/null || { echo "skip $U: another worker holds it"; exit 0; }
trap 'rmdir $B/meta/locks/$U.lock 2>/dev/null' EXIT
led counting
# the runtime of the ENCODE route (its epi4d_env.sh loads apptainer/1.4.5); caches and tmp in our own folder
module load apptainer/1.4.5 >/dev/null 2>&1
export APPTAINER_CACHEDIR=$C/cache/apptainer APPTAINER_TMPDIR=$C/cache/apptainer_tmp TMPDIR=$C/tmp PYTHONNOUSERSITE=1
mkdir -p $APPTAINER_CACHEDIR $APPTAINER_TMPDIR $TMPDIR
source /scratch/mforooz/epi4d/env/miniforge/etc/profile.d/conda.sh && conda activate /scratch/mforooz/epi4d/env/miniforge/envs/epi4d_py
export PYTHONPATH=$KIT/tools PYTHONUNBUFFERED=1
MID=$(python $KIT/tools/epi4d_build/fastq_catalogue.py $UNITS $U $B/meta/$U.align.txt \
      $KIT/configs/epi4d_v1/assays.tsv $KIT/configs/epi4d_v1/views.tsv $C/cat/$U) || { led failed catalogue; exit 2; }
mkdir -p $C/dl
ln -f $B/bam/$U.raw.bam $C/dl/$U.raw.bam
grep '^bam_md5=' $B/meta/$U.align.txt | cut -d= -f2 > $C/dl/$U.raw.bam.md5ok
T0=$(date +%s)
python -m epi4d build $MID --config $CFG --catalogue $C/cat/$U --stage all --gates --keep-inputs
rc=$?
echo "TIME $U count $(( $(date +%s) - T0 ))"
rm -f $C/dl/$U.raw.bam $C/dl/$U.raw.bam.md5ok        # the hard link only
R=$C/work/$MID/gate/reproduction.json
if [ $rc -eq 0 ] && [ -s $R ] && python -c "import json,sys;sys.exit(0 if json.load(open('$R'))['gate_b']['pass'] else 1)"; then
  rm -rf $B/dl/$U
  rm -f $C/work/$MID/gate/gate_b/*.bdg      # the MACS2 pileups of gate (b), about 1 GB each; the verdict stays
  [ "$ROUTE" = G ] && rm -f $B/bam/$U.raw.bam
  led counted "gate_b pass; mid $MID"
else
  led failed "count rc $rc or gate_b not passed; mid $MID"; exit 1
fi
echo "end $(date -u)"
