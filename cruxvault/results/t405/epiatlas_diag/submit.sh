#!/bin/bash
# EpiATLAS p-value scale diagnosis (t405, decision row 19): submit arm jobs to Solar cs-venus-03.
#   bash submit.sh                 # default jobs: sval fraglen_ihec no_filter, on both experiments
#   bash submit.sh macs2_v114      # only once images/chip-seq-pipeline_v1.1.4.sif exists (C4 sets it up)
#   bash submit.sh noseq_repair    # decision A43: rebuild from repaired noseq BAMs (job names
#                                  # e4b_diag_noseq_*), planned at 3.0 job-h each, 12 h wall limit;
#                                  # ships tools/epi4d/{reads,ids,registry,download}.py to the node
# Budget: every job is planned at the pilot's mean signal-track time, 4,927.81 s = 1.37 job-h. The
# script refuses a submission that takes the planned total in jobs.tsv past 20 job-h (decision row 19).
# Each job writes diag.py from this checkout to the node, runs it, and appends one row to jobs.tsv.
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
TSV="$HERE/jobs.tsv"
D=/localscratch/mfa76/epi4d_build/epiatlas_diag
P=/localscratch/mfa76/epi4d_pilot
UNIT=1.37
CAP=20
EXPS=(IHECRE00000004.H3K27ac IHECRE00001002.H3K4me3)
JOBS=("$@")
[ ${#JOBS[@]} -eq 0 ] && JOBS=(sval fraglen_ihec no_filter)
for j in "${JOBS[@]}"; do
  case $j in sval|fraglen_ihec|no_filter|macs2_v114|noseq_repair) ;; *) echo "unknown job $j" >&2; exit 2 ;; esac
done

[ -f "$TSV" ] || printf 'job_id\tcluster\tnode\texperiment\tjob\tarms\tplanned_job_h\tsubmitted_utc\n' > "$TSV"
planned=$(awk -F'\t' 'NR>1 {s += $7} END {printf "%.2f", s + 0}' "$TSV")
unit_of() { case $1 in noseq_repair) echo 3.0 ;; *) echo "$UNIT" ;; esac; }
add=0
for j in "${JOBS[@]}"; do add=$(awk -v a="$add" -v u="$(unit_of "$j")" -v n="${#EXPS[@]}" 'BEGIN {printf "%.2f", a + n * u}'); done
total=$(awk -v p="$planned" -v a="$add" 'BEGIN {printf "%.2f", p + a}')
if awk -v t="$total" -v c="$CAP" 'BEGIN {exit !(t > c)}'; then
  echo "refused: $planned job-h planned + $add job-h = $total job-h > $CAP job-h" >&2
  exit 1
fi
echo "planned $planned job-h + $add job-h = $total job-h (cap $CAP)"

# the output directory must exist on the node before slurm opens the log file there
hpc run solar "srun -n 1 -A compbio-lab -w cs-venus-03 -c 1 --mem=1G -t 5 -J e4b_diag_mkdir \
  mkdir -p $D/logs $D/tmp $D/images $D/code $D/arms" < /dev/null

B64=$(base64 < "$HERE/diag.py" | tr -d '\n')
TOOLS="$HERE/../../../../tools/epi4d"
CODE64=$(tar -C "$TOOLS" -cf - reads.py ids.py registry.py download.py | gzip -n | base64 | tr -d '\n')
arms_of() { case $1 in sval) echo "replay,sval_ihec,sval_min" ;; *) echo "$1" ;; esac; }
name_of() { case $1 in noseq_repair) echo noseq ;; *) echo "$1" ;; esac; }
wall_of() { case $1 in noseq_repair) echo 0-12:00 ;; *) echo 0-08:00 ;; esac; }

for exp in "${EXPS[@]}"; do
  for job in "${JOBS[@]}"; do
    safe=${exp//./_}
    out=$(hpc run solar "sbatch --parsable -A compbio-lab -w cs-venus-03 -J e4b_diag_$(name_of "$job")_${safe} \
      -n 1 -c 4 --mem=64G -t $(wall_of "$job") --output=$D/logs/%x-%j.out <<\"EOF2\"
#!/bin/bash
set -euo pipefail
source $P/code/pilot/pilot_env.sh
export TMPDIR=$D/tmp
source $P/env/miniforge/etc/profile.d/conda.sh
conda activate epi4d_py
echo \"== $job $exp job \$SLURM_JOB_ID \$(hostname) \$(date -u)\"
echo '$B64' | base64 -d > $D/code/diag_\$SLURM_JOB_ID.py
export EPI4D_CODE=$D/code/epi4d_\$SLURM_JOB_ID
mkdir -p \$EPI4D_CODE
echo '$CODE64' | base64 -d | tar -xzf - -C \$EPI4D_CODE
python $D/code/diag_\$SLURM_JOB_ID.py $job $exp
echo \"== done \$(date -u)\"
EOF2" < /dev/null)
    id=$(printf '%s\n' "$out" | tr -d '\r' | grep -E '^[0-9]+$' | head -1 || true)
    if [ -z "$id" ]; then
      echo "submit failed for $job $exp: $out" >&2
      exit 1
    fi
    printf '%s\tsolar\tcs-venus-03\t%s\t%s\t%s\t%s\t%s\n' "$id" "$exp" "$job" "$(arms_of "$job")" \
      "$(unit_of "$job")" "$(date -u +%Y-%m-%dT%H:%M:%SZ)" >> "$TSV"
    echo "submitted $id $job $exp"
  done
done
