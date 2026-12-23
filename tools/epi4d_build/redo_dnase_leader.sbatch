#!/bin/bash
#SBATCH --account=def-maxwl
#SBATCH --job-name=e4redo_dn_leader
#SBATCH --cpus-per-task=2
#SBATCH --mem=7800M
#SBATCH --time=7-00:00:00
#SBATCH --output=/scratch/mforooz/epi4d_build/encode_redo/logs/dn_leader_%j.out
# Holiday leader of the ENCODE-DCC dnase-seq-pipeline v3.0.0 redo (PI rulings 47, 54; DRAC block 2026-12-23..2027-01-05).
# One unit at a time (peak disk of the largest unit ~0.4 TB, measured 2.3 GB per million reads), caper run with a
# per-unit file DB, so a chained leader resumes a unit from the Cromwell call cache. Per unit:
#   (1) a unit fetched as .sra is converted (sra2fq.sbatch, submitted and waited on), then make_jsons.py;
#   (2) wait while Nibi /scratch use is above $SPACE_CAP bytes (the space guard holds jobs above 19.3 TB);
#   (3) caper run; (4) on success the workflow outputs are copied to final/<unit>/ and the run dir is removed.
# A unit gets at most 2 failed attempts. State: encode_redo/ledger.d/<unit>.tsv (unit state time path note).
#   sbatch [--dependency=afterany:<prev>] redo_dnase_leader.sbatch
set -u
R=/scratch/mforooz/epi4d_build/encode_redo; D=$R/dnase; PIPE=$R/pipelines/dnase-seq-pipeline
SIF=$D/sif/dnase-seq-pipeline_v3.0.0.sif; SPACE_CAP=${SPACE_CAP:-18500000000000}
source /project/def-maxwl/mforooz/EIC_REPRO/003_pipeline/runner/env.sh
export PATH=$R/code/shim:$PATH          # sbatch that waits out the 1,000-job limit
mkdir -p $R/ledger.d $D/final $D/db $D/meta_out
led(){ printf '%s\t%s\t%s\t%s\t%s\n' "$1" "$2" "$(date -u +%FT%TZ)" "${3:-}" "${4:-}" > $R/ledger.d/$1.tsv; }
used(){ /usr/bin/quota --no-wrap -f /scratch 2>/dev/null | awk '/:\/scratch/{print $2*1024; exit}'; }
# a walltime kill is not a failed attempt: leave the unit "running" for the chained leader to resume
trap 'echo "TERM $(date -u)"; exit 143' TERM
echo "start $(date -u) $(hostname) job $SLURM_JOB_ID"
for U in $(cat $D/holiday_units.txt); do
  [ -f $D/final/$U/done.ok ] && continue
  nf=$(ls $D/final/$U/fail.* 2>/dev/null | wc -l); [ $nf -ge 2 ] && continue
  if ! grep -q "^$U	" $D/queue.tsv; then
    if [ -f $R/in/$U/fetch.ok ] && ls $R/in/$U/*.sra >/dev/null 2>&1 && [ ! -f $D/fq/$U/convert.ok ]; then
      led $U converting; sbatch --wait $D/code/sra2fq.sbatch $U
    fi
    (cd $D && python3 code/make_jsons.py)
    grep -q "^$U	" $D/queue.tsv || { led $U missing_input "" "no fetch.ok or conversion failed"; continue; }
  fi
  while [ "$(used)" -gt $SPACE_CAP ]; do led $U waiting_space "" "scratch $(used) B"; sleep 3600; done
  led $U running "$D/out/dnase" "job $SLURM_JOB_ID"
  mkdir -p $D/final/$U
  ( cd $PIPE && caper run dnase.wdl -c $D/caper.conf -i $D/json/$U.json --singularity $SIF \
      --file-db $D/db/$U --str-label $U --max-concurrent-tasks 8 --options $D/cromwell_options.json \
      --metadata-output $D/meta_out/$U.json ) > $D/logs/caper_$U.$SLURM_JOB_ID.log 2>&1
  rc=$?
  st=$(python3 -c "import json,sys;print(json.load(open(sys.argv[1])).get('status',''))" $D/meta_out/$U.json 2>/dev/null)
  if [ $rc = 0 ] && [ "$st" = Succeeded ]; then
    # copy every workflow-level output file, then drop the run dir (intermediates); keep the metadata
    python3 - $D/meta_out/$U.json $D/final/$U <<'PY'
import json, os, shutil, sys
m = json.load(open(sys.argv[1])); out = sys.argv[2]; n = 0
def walk(k, v):
    global n
    if "fastq" in k: return                      # the inputs stay where they are
    if isinstance(v, str) and v.startswith("/") and os.path.isfile(v):
        d = os.path.join(out, k.replace("dnase.", "")); os.makedirs(d, exist_ok=True)
        shutil.copy2(os.path.realpath(v), os.path.join(d, os.path.basename(v))); n += 1
    elif isinstance(v, list): [walk(k, x) for x in v]
    elif isinstance(v, dict): [walk(k + "." + kk, x) for kk, x in v.items()]
for k, v in m["outputs"].items(): walk(k, v)
print("copied", n, "files")
PY
    crc=$?; wd=$(python3 -c "import json,sys;print(json.load(open(sys.argv[1]))['workflowRoot'])" $D/meta_out/$U.json)
    if [ $crc = 0 ] && [ -n "$(ls -A $D/final/$U)" ]; then
      case "$wd" in $D/out/dnase/*) rm -rf "$wd";; esac
      date -u +%FT%TZ > $D/final/$U/done.ok; led $U done $D/final/$U "$(du -sb $D/final/$U | cut -f1) B kept"
    else led $U succeeded_copy_failed "$wd" "outputs left in the run dir"; date > $D/final/$U/done.ok; fi
  else
    date -u +%FT%TZ > $D/final/$U/fail.$SLURM_JOB_ID; led $U failed "$D/logs/caper_$U.$SLURM_JOB_ID.log" "rc $rc status ${st:-none}"
  fi
done
echo "end $(date -u)"
