#!/bin/bash
# t434 lead "attention inside the model": render and score job body. Runs ON Fir from a kit;
# submitted only by slurm/t434/submit_attn_inmodel.sh. Writes only under $X.
#
#   attn_inmodel_job.sh cmp <kit> <chroms> <dir a> <dir b>
#       array task i: compares target i's core file in the two folders (bit equality per dataset).
#   attn_inmodel_job.sh score <kit> <chroms> <tag> "<arms>"
#       array task i = target i of $W/targets.tsv. Each arm "<name>:<weight>:<view>" is blended
#       with the ridge of neighbour cell types at model share <weight> (tools.t434.fusion blend;
#       share 1 copies the core bit for bit), rendered (tools.t434.recipe materialize: no ceiling,
#       the fitted shrinkage, exactly as the model-share sweep and the post-prediction attention
#       experiment render) and scored on <chroms> with the frozen scorer's measures
#       (score_reference) -> $X/<tag>/scores/<name>/<track>.tsv
#       <view> is a store whose base_mm_nd_trainonly/ens_arithmetic links to ONE seed's cores, so
#       the recipe reads that seed alone.
#SBATCH --account=def-maxwl
#SBATCH --gres=none
set -euo pipefail
exec 2>&1
MODE=${1:?mode}; KIT=${2:?kit}
TASK=${SLURM_ARRAY_TASK_ID:-0}
X=/scratch/mforooz/t434/leads/attn-inmodel
W=/scratch/mforooz/t434/valboard
STORE=/scratch/mforooz/t434/cores
RUN=base_mm_nd_trainonly
RIDGE=$W/cores_late/_ridge/base_mm_nd_trainonly/val
TABLES=/project/def-maxwl/mforooz/ONION/tables/eic_v1_3
AVGCTL=/scratch/mforooz/t406/F3/avg_control.h5
R=cruxvault/results/t434
echo "=== t434 attn_inmodel $MODE job ${SLURM_JOB_ID:-local} task $TASK host=$(hostname) $(date -u)"
set +eu
source /etc/profile >/dev/null 2>&1
module load StdEnv/2023 python/3.11 scipy-stack || exit 3
set -eu
export PYTHONUNBUFFERED=1 OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}" EIC_CLUSTER=fir
virtualenv -q --no-download --system-site-packages "$SLURM_TMPDIR/venv_s"
source "$SLURM_TMPDIR/venv_s/bin/activate"
pip install -q --no-index h5py
cd "$KIT"
export PYTHONPATH="$KIT/src:$KIT"
case "$MODE" in
  score)
    CHROMS=${3:?chroms}; TAG=${4:?tag}; ARMS=${5:?arms}
    TRACK=$(awk -F'\t' -v i="$TASK" 'NR == i + 2 {print $1}' "$W/targets.tsv")
    for arm in $ARMS; do
      IFS=: read -r NAME WT VIEW <<< "$arm"
      S=$X/$TAG/scores/$NAME/$TRACK.tsv
      [ -s "$S" ] && { echo "skip $NAME $TRACK"; continue; }
      t0=$(date +%s)
      FS=$SLURM_TMPDIR/fused_$NAME; OUT=$SLURM_TMPDIR/r_$NAME
      python -m tools.t434.fusion blend --store "$VIEW" --run $RUN --split val \
        --chroms "$CHROMS" --weight "$WT" --out "$FS" --targets "$W/targets.tsv" --task-id "$TASK" --ridge "$RIDGE"
      python -m tools.t434.recipe materialize --recipe "$R/recipe/recipe_v1.json" \
        --store "$STORE" --fused-store "$FS" --targets "$W/targets.tsv" --task-id "$TASK" \
        --truth validation --tables "$TABLES" --avg-ctl "$AVGCTL" \
        --loco-fits "$R/valboard/fits/loco_late.json" --cap-override inf --rho-scale 1 --chroms "$CHROMS" --out "$OUT"
      mkdir -p "$X/$TAG/scores/$NAME" "$X/$TAG/json/$NAME"
      python - "$OUT/raw/$TRACK/$TRACK.npy" "$TRACK" "$NAME" "$CHROMS" "$S.tmp" <<'PY'
import csv, sys
from pathlib import Path
import numpy as np
from tools.t406 import common as C
from tools.t406 import conversion as CV
npy, track, arm, chroms, out = sys.argv[1:6]
MEASURES = ("mse", "gwcorr", "gwspear", "mseprom", "msegene", "mseenh", "msevar", "mse1obs", "mse1imp")
SE = CV.frozen()[0]
_, E = C._frozen()
chroms = sorted(c for c in chroms.split(",") if c)
cache = SE.BOARDS["validation"]["cache"]
adir = E.asset_dir()
ann = E.load_annotations(adir)
bl = E.load_blacklist_bins(adir)
truth = {c: np.load(Path(cache) / "truth" / track / f"{c}.npy") for c in chroms}
pred = E.load_prediction(npy, chroms, bl)
P, T = E.align(pred, truth, chroms)
rows = []
for name, cs in [("pooled", chroms)] + [(c, [c]) for c in chroms]:
    r = E.score_reference(T, P, cs, *ann, None)
    yt = np.concatenate([T[c] for c in cs]).astype(np.float64)
    rows.append({"track": track, "arm": arm, "chrom_set": name,
                 **{m: repr(float(r[m])) for m in MEASURES}, "var_truth": repr(float(yt.var())),
                 "n_bins": int(yt.shape[0])})
with open(out, "w", newline="") as fh:
    w = csv.DictWriter(fh, list(rows[0]), delimiter="\t", lineterminator="\n")
    w.writeheader(); w.writerows(rows)
PY
      cp "$OUT/raw/$TRACK/$TRACK.npy.json" "$X/$TAG/json/$NAME/"
      mv "$S.tmp" "$S"; rm -rf "$OUT" "$FS"
      echo "TIMING $TRACK $NAME s=$(($(date +%s) - t0))"
    done ;;
  cmp)
    # cmp <kit> <chroms> <dir a> <dir b>: the task's core in both dirs, dataset by dataset
    CHROMS=${3:?chroms}; DA=${4:?a}; DB=${5:?b}
    TRACK=$(awk -F'\t' -v i="$TASK" 'NR == i + 2 {print $1}' "$W/targets.tsv")
    python - "$DA/$TRACK.h5" "$DB/$TRACK.h5" "$CHROMS" <<'PY'
import sys
import h5py
import numpy as np
a, b, chroms = sys.argv[1:4]
with h5py.File(a, "r") as fa, h5py.File(b, "r") as fb:
    print("groups", sorted(fa), sorted(fb))
    print("chroms b", sorted(fb["v"])[:30])
    for g in sorted(fa):
        for c in chroms.split(","):
            x, y = fa[g][c][:], fb[g][c][:]
            same = x.shape == y.shape and np.array_equal(x, y)
            d = float(np.abs(x.astype(np.float64) - y.astype(np.float64)).max()) if x.shape == y.shape else float("nan")
            print(f"CMP {g} {c} bit_equal={same} max_abs_diff={d:.3e} max_abs={float(np.abs(y).max()):.3e} shapes={x.shape},{y.shape}")
PY
    ;;
  *) echo "unknown mode $MODE" >&2; exit 2 ;;
esac
echo "=== done $(date -u)"
