#!/bin/bash
#SBATCH --account=def-maxwl
#SBATCH --job-name=epi4d_matefix_pair
#SBATCH --cpus-per-task=30
#SBATCH --mem=120000M
#SBATCH --time=4:00:00
#SBATCH --gres=none
#SBATCH --output=/scratch/mforooz/epi4d_matefix/logs/pair_%A_%a.out
# MATEFIX.md sections 4 and 5. The build command of fresh2_pair.sbatch and srcdet_build.sbatch, plus --mate-aware
# (paired-end only; single-end pairs take the unchanged path). Then metrics.py (regression under the frozen rule),
# then the 5 tracks of the source-detection test are kept in $MF/npz. For a pair with an earlier array in
# $SRCDET_NPZ, the kept arrays are compared with it, key by key (bit equality expected for single-end pairs).
# env: JOBS = file of lines "<pairs tsv> <enc_fraglen tsv or -> <srx> <data dir> <d table>"; LIST = SRX per index;
#      TAG (default matefix); OUT (default $MF/full)
exec 2>&1
set -euo pipefail
module load StdEnv/2023 python/3.11.5 >/dev/null 2>&1
C=$SCRATCH/epi4d_caonly; F2=$SCRATCH/epi4d_fresh2; MF=$SCRATCH/epi4d_matefix; PY=$C/venv/bin/python
MASKDIR=$C/mapq/masks_final; TAG=${TAG:-matefix}; OUT=${OUT:-$MF/full}; KEEP=${KEEP:-$MF/npz}
SRCDET_NPZ=${SRCDET_NPZ:-$SCRATCH/epi4d_srcdet/npz}
CHROMS=$(echo chr{1..22} chrX | tr ' ' ,)
SRX=$(sed -n "$((SLURM_ARRAY_TASK_ID+1))p" "$LIST")
read -r P ENCFL _S DATA DTABLE < <(awk -v s=$SRX '$3==s' "$JOBS")
echo "start $(date) $(hostname) task=$SLURM_ARRAY_TASK_ID srx=$SRX data=$DATA dtable=$DTABLE"
export PYTHONUNBUFFERED=1 OMP_NUM_THREADS=2 NUMBA_CACHE_DIR=$MF/tmp/numba
mkdir -p $OUT $KEEP
EF=""; [ "$ENCFL" != "-" ] && EF="--enc-fraglen $ENCFL"
[ -s $OUT/$SRX.$TAG.metrics.tsv ] || [ -s $OUT/$SRX.$TAG.npz ] || \
$PY $MF/code/build_pair.py --pair-tsv $P --srx $SRX --data $DATA --out $OUT --chroms $CHROMS --tag $TAG $EF \
    --assay-fraglen $C/work/enc_fraglen_by_target.tsv --no-est --variants center,random,localp1 \
    --mapq-mask-dir $MASKDIR --d-table $DTABLE --knee-span --mate-aware
[ -s $OUT/$SRX.$TAG.metrics.tsv ] || $PY $MF/code/metrics.py $OUT/$SRX.$TAG.npz --ref-dir $C/data/ref --out $OUT/$SRX.$TAG.metrics.tsv
[ -s $KEEP/$SRX.npz ] || $PY - "$OUT/$SRX.$TAG.npz" "$KEEP/$SRX.npz" "$SRCDET_NPZ/$SRX.npz" "$KEEP/$SRX.bitcheck.json" <<'PYEOF'
import json, os, sys, numpy as np
z = np.load(sys.argv[1]); keep = ("ref", "h1", "h2", "t2_localp1_assay", "t3_localp1_assay")
new = {k: z[k] for k in z.files if k.split("|")[0] in keep}
np.savez(sys.argv[2], **new)
if os.path.exists(sys.argv[3]):
    old = np.load(sys.argv[3])
    eq = {k: bool(k in old.files and np.array_equal(new[k], old[k])) for k in new}
    tr = sorted({k.split("|")[0] for k in new})
    json.dump(dict(keys=len(eq), equal=sum(eq.values()), by_track={t: all(v for k, v in eq.items() if k.startswith(t + "|"))
                                                                    for t in tr}), open(sys.argv[4], "w"), indent=1)
    print("bitcheck", json.load(open(sys.argv[4])))
PYEOF
[ -s $KEEP/$SRX.npz ] && cp $OUT/$SRX.$TAG.json $KEEP/$SRX.json && rm -f $OUT/$SRX.$TAG.npz
echo "end $(date)"
