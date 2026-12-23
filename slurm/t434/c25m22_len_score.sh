#!/bin/bash
#SBATCH --job-name=t434_c25m22_lenscore2
#SBATCH --account=def-maxwl
#SBATCH --cpus-per-task=2
#SBATCH --mem=8000M
#SBATCH --time=03:00:00
#SBATCH --gres=none
#SBATCH --output=/scratch/mforooz/t434_rebuild/encode3_d263/%x.%j.out
# D263, for the record (the rule decides, not the score): score C25M22's six pooled views, built
# from the head's replicate-1 reads, against the published C25M22 track on chr21, at three
# extension lengths: 210 (replicate 1's ENCODE3 value, the one the tables use), 248 (ENCODE3
# pooled), 260 (the head's xcor value, measurements_ext_t403). Each view is scored by pointing the
# base row at that view's counts; the control ENCSR720GSE is at its matching documented mean
# (204, 208, 210). Route `counts`, tools/t434/eic_verify.py pilot, as the D260 reproduction.
exec 2>&1
set -uo pipefail
CODE=/scratch/mforooz/t434/eic_verify/code
SYN=/project/def-maxwl/mforooz/DATA_EIC_SYNAPSE
BASE=/scratch/mforooz/t434_rebuild/tables/eic_v1_6_acc30of34
D=/scratch/mforooz/t434_rebuild/encode3_d263
OUT=$D/lenscore; mkdir -p "$OUT"
set +u; module load python/3.10.13 scipy-stack; set -u
python -m venv --system-site-packages "$SLURM_TMPDIR/venv"; source "$SLURM_TMPDIR/venv/bin/activate"
pip install --no-index -q h5py
# len  view-store  control-dir
CONF="210 $D/c25m22_210 $D/store/ENCSR720GSE.pooled.uniform.base 204
248 $D/c25m22_248 /scratch/mforooz/onion/measurements_superseded/ext_e3_replaced_by_D263/ENCSR720GSE.pooled.uniform.base 208
260 /scratch/mforooz/onion/measurements_ext_t403 HEAD 210"
echo "$CONF" | while read -r L VS CTL CL; do
  for V in base depth0.125 depth0.25 depth0.50 mapq0 nodedup; do
    T=$SLURM_TMPDIR/t_${L}_$V; mkdir -p "$T"
    python3 - "$BASE" "$T" "$VS/ENCSR539TKY.pooled.uniform.$V" "$L" "$CTL" "$CL" <<'EOF'
import csv, os, sys
base, t, vdir, L, ctl, cl = sys.argv[1:]
for f in os.listdir(base):
    if f not in ("measurements.tsv", "ext.tsv"):
        os.symlink(os.path.join(base, f), os.path.join(t, f))
def rw(name, fix):
    with open(os.path.join(base, name)) as fh:
        rd = csv.DictReader(fh, delimiter="\t"); rows = list(rd); cols = rd.fieldnames
    for r in rows: fix(r)
    with open(os.path.join(t, name), "w") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(rows)
B, C = "ENCSR539TKY.pooled.uniform.base", "ENCSR720GSE.pooled.uniform.base"
def m(r):
    if r["measurement_id"] == B:
        r["counts_path"] = "h5:" + vdir + "/counts.h5"; r["sha256"] = ""
    if r["measurement_id"] == C and ctl != "HEAD":
        r["counts_path"] = "h5:" + ctl + "/counts.h5"; r["sha256"] = ""
def e(r):
    if r["measurement_id"] == B: r["extsize"] = L
    if r["measurement_id"] == C: r["extsize"] = cl
rw("measurements.tsv", m); rw("ext.tsv", e)
EOF
    (cd "$CODE" && python eic_verify.py pilot --tables "$T" --synapse "$SYN" \
      --measurements /scratch/mforooz/onion/measurements --tracks C25M22 --splits train \
      --chrom chr21 --depth-check --blacklist "$CODE/hg38.blacklist.bed.gz" \
      --named "$CODE/eic_published_accessions.tsv" --tag "c25.$L.$V" --out "$OUT") ||
      echo "FAILED $L $V"
  done
done
python3 - "$OUT" <<'EOF'
import csv, glob, sys
print("len\tview\troute\tpearson\tspearman\tmean_ratio\textsize\tcontrol_extsize")
for p in sorted(glob.glob(sys.argv[1] + "/pilot.c25.*.tsv")):
    L, V = p.rsplit("/", 1)[1][len("pilot.c25."):-len(".tsv")].split(".", 1)
    for r in csv.DictReader(open(p), delimiter="\t"):
        print("\t".join([L, V, r["route"], r["pearson"], r["spearman"], r["mean_ratio"],
                         r["extsize"], r["control_extsize"]]))
EOF
