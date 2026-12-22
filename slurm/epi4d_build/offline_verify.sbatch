#!/bin/bash
#SBATCH --account=def-maxwl
#SBATCH --job-name=epi4d_offverify
#SBATCH --cpus-per-task=16
#SBATCH --mem-per-cpu=3900M
#SBATCH --time=1-00:00:00
#SBATCH --gres=none
#SBATCH --requeue
#SBATCH --open-mode=append
# Offline verify of one cluster's Epi4D count tracks (PI ruling 53), no internet needed. Reads only the
# build outputs; writes under $D/reports/$TAG: one TSV per source (tools/epi4d_build/offline_verify.py),
# the converter ledger (pilot_report.py), the step E failure markers, SUMMARY.md, then DONE.
# Requeue-safe: each TSV resumes from its .partial file.
#   sbatch -o LOG offline_verify.sbatch fir|nibi TAG
set -u
CL=$1; TAG=$2
B=/scratch/mforooz/epi4d_build; D=$B/offline_verify
K=$(cat $D/CODE); OUT=$D/reports/$TAG; mkdir -p $OUT; cd $OUT
export PYTHONPATH=$K/tools EPI4D_CODE_COMMIT=$(basename $K)
V=$K/tools/epi4d_build/offline_verify.py
NP=${SLURM_CPUS_PER_TASK:-4}
if [ $CL = fir ]; then
  module load python/3.10 >/dev/null 2>&1; source /project/def-maxwl/mforooz/candi_venv/bin/activate
  P=python
  ENC="fir_store:$B/encode/store: fir_store_p3:$B/encode/store_p3:"
  STATUS="$B/encode/status $B/encode/status/units $B/encode/p2/status $B/encode/p3/status"
else
  P=/scratch/mforooz/epi4d/env/miniforge/envs/epi4d_py/bin/python
  ENC="nibi_store:$B/encode/store: nibi_from_fir:$B/encode_from_fir/store:$D/fir_manifest/MANIFEST.d nibi_from_solar:$B/from_solar/encode_store: nibi_fastq:$B/fastq/count/store:"
  STATUS="$B/encode/status $B/encode/status/units"
fi
echo "== $(date -u +%FT%TZ) $CL $TAG kit $K procs $NP"
rc=0
for spec in $ENC; do
  IFS=: read -r LAB STORE MDIR <<<"$spec"
  [ -d "$STORE" ] || { echo "$LAB: $STORE absent"; continue; }
  [ -s enc_$LAB.tsv ] && { echo "$LAB: done before"; continue; }
  echo "== $(date -u +%FT%TZ) encode $LAB"
  $P $V encode --store $STORE ${MDIR:+--manifest-dir $MDIR} --label $LAB --out enc_$LAB.tsv --procs $NP || { rc=1; echo "FAILED encode $LAB"; }
done
W=$B/converter/full
if [ -s $W/jobs_all.tsv ] && [ ! -s ca_$CL.tsv ]; then
  echo "== $(date -u +%FT%TZ) chipatlas $CL"
  $P $V chipatlas --jobs $W/jobs_all.tsv --out-dir $W/out --label ${CL}_chipatlas --out ca_$CL.tsv --procs $NP || { rc=1; echo "FAILED chipatlas"; }
  BG_BAND=0,1e18 QC_FAIL_MAX=0.36 $P $K/tools/epi4d_build/pilot_report.py $W/jobs_all.tsv $W/out no_control_pairs \
    ledger_$CL.tsv ledger_summary_$CL.json > ledger_$CL.log 2>&1 || echo "ledger failed (see ledger_$CL.log); the TSV above stands"
fi
for s in $STATUS; do
  [ -d $s ] && for f in $s/*.fail; do [ -e "$f" ] && printf '%s\t%s\n' "$f" "$(head -c 300 "$f" | tr '\t\n' '  ')"; done
done > step_e_fail_markers.tsv
if [ $CL = nibi ] && [ -d $B/fastq/meta/ledger.d ]; then
  grep -h failed $B/fastq/meta/ledger.d/*.tsv > fastq_failed_ledger.tsv 2>/dev/null
fi
$P $V summary --out SUMMARY.md enc_*.tsv ca_*.tsv || rc=1
echo "fail markers: $(wc -l < step_e_fail_markers.tsv)" >> SUMMARY.md
du -sh $OUT | tee -a SUMMARY.md; find $OUT -type f | wc -l | sed 's/^/files: /' | tee -a SUMMARY.md
[ $rc = 0 ] && date -u +%FT%TZ > DONE
echo "== $(date -u +%FT%TZ) end rc=$rc"
exit $rc
