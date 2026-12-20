#!/bin/bash
#SBATCH --account=def-maxwl
#SBATCH --job-name=t434_stage2018b
#SBATCH --array=0-1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16000M
#SBATCH --time=1-00:00:00
#SBATCH --output=/scratch/mforooz/t434_fetch/stage2018b_%A_%a.out
# RERUN (2018b): the 2018 unfiltered files are SO:coordinate, and the DNase filter (filter_reads.py)
# needs name-sorted input. The first run (30859699) refused the C02M02 merge for that reason and
# staged C24M02 coordinate-sorted. This run uses the tool that name-sorts (samtools sort -n); C24M02
# restages with --force over its own work_fetch dir (the downloads are reused, md5-checked).
# t434, D249/D250: the two rows filled from the NAMED experiment's own archived 2018 ENCODE3
# alignments (2018 file-pair diagnosis: reproduction REPORT.md section 6, commit ac55c828).
# Task 0: C24M02 ENCSR921NMD row 113, both files per replicate, into work_fetch (the running
#         build 30817556_113 owns work/ENCSR921NMD/base until it is cancelled).
# Task 1: C02M02 ENCSR191FOV row 280: filtered ENCFF730MFU; its two unfiltered parents
#         ENCFF013QBP + ENCFF482VGY merged (samtools merge -n). Then the PARITY CHECK: the merged
#         parents through OUR DNase filter (filter_reads.py --min_mapq 10, then -F 512 and -F 4096)
#         must give ENCFF730MFU's record count within 1%. The mate-cigar and duplicate-marking
#         steps of the full filter only rewrite or flag records, so they do not change the count
#         and are skipped here. On failure the merged file is renamed out of the views' reach, so
#         base, depth and nodedup come from the filtered file and mapq0 is unavailable.
set -uo pipefail
module load StdEnv/2023 gcc/12.3 samtools/1.20 python/3.11.5 apptainer/1.3.5 2>/dev/null
K=/project/def-maxwl/mforooz/onion_kit/T434C23b
BL=/project/def-maxwl/mforooz/ONION/eic/build_list.tsv
cd "$K" || exit 3
if [ "$SLURM_ARRAY_TASK_ID" = 0 ]; then
  python3 /scratch/mforooz/t434_fetch/tool_v2/stage_published_bams.py --build-list "$BL" --row 113 \
    --work /scratch/mforooz/onion/work_fetch --file-status archived --pipeline-version "" --force
  rc=$?; echo "[stage2018] row 113 exit=$rc"; exit "$rc"
fi
D=/scratch/mforooz/onion/work/ENCSR191FOV/base
python3 /scratch/mforooz/t434_fetch/tool_v2/stage_published_bams.py --build-list "$BL" --row 280 \
  --work /scratch/mforooz/onion/work --file-status archived \
  --filtered-file ENCFF730MFU --unfiltered-files ENCFF013QBP,ENCFF482VGY
rc=$?; echo "[stage2018] row 280 stage exit=$rc"; [ "$rc" -eq 0 ] || exit "$rc"
SIF=/project/def-maxwl/mforooz/ONION/pipelines/dnase/dnase-seq-pipeline_v3.0.0.sif
NUC=/scratch/mforooz/onion/pipelines/dnase/refs/nuclear_chroms.txt
T=${SLURM_TMPDIR:-/scratch/mforooz/t434_fetch/tmp_$SLURM_JOB_ID}/parity; mkdir -p "$T"
N_OURS=$(apptainer exec --cleanenv -B /scratch -B /project -B "$T" --pwd "$T" "$SIF" bash -o pipefail -c \
  "python3 \$(which filter_reads.py) $D/rep1.unfiltered.bam flagged.bam $NUC --min_mapq 10 >/dev/null && samtools view -c -F 4608 flagged.bam") || { echo "[stage2018] parity filter FAILED"; exit 4; }
N_PUB=$(samtools view -c "$D/rep1.filtered.bam")
python3 - "$D" "$N_OURS" "$N_PUB" <<'PY'
import json, sys, os
d, ours, pub = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
rel = abs(ours - pub) / pub
ok = rel <= 0.01
rec = {"check": "merged unfiltered parents through our DNase filter (min_mapq 10, -F 512, -F 4096) vs ENCFF730MFU records",
       "records_ours": ours, "records_published_filtered": pub, "relative_difference": rel,
       "tolerance": 0.01, "pass": ok}
open(os.path.join(d, "PARITY.json"), "w").write(json.dumps(rec, indent=1) + "\n")
aj = os.path.join(d, "arm.json"); a = json.load(open(aj))
a["parity_check"] = rec
if not ok:
    os.rename(os.path.join(d, "rep1.unfiltered.bam"), os.path.join(d, "rep1.unfiltered.merged_parity_failed.bam"))
    a["mapq0"] = "unavailable: the merged unfiltered parents do not reproduce the filtered file's count within 1%"
open(aj, "w").write(json.dumps(a, indent=1) + "\n")
print(f"[stage2018] parity ours={ours} published={pub} rel={rel:.5f} pass={ok}")
PY
