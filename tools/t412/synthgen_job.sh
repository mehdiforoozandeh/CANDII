#!/bin/bash
#SBATCH --job-name=t412-synthgen
#SBATCH --account=compbio-lab
#SBATCH --cpus-per-task=12
#SBATCH --mem=64G
#SBATCH --time=06:00:00
#SBATCH --output=/project/compbio-lab/mfa76/slurm-logs/%x-%j.out
# CPU job: (optional) calibrate the measured priors against the realism gate, then generate a
# synthetic tables dir (tools/t412/synthgen.py; design and priors in SYNTHGEN.md) and gate it.
# Solar (defaults below): the final calibrated sets, from the calibrated priors in the repo
#   cd /project/compbio-lab/mfa76/t412/code
#   SET=anchored sbatch -w cs-venus-03 tools/t412/synthgen_job.sh
#   SET=unanchored sbatch -w cs-venus-03 tools/t412/synthgen_job.sh
#   SET=anchored_labelonly / unanchored_labelonly: the label-only controls (priors_map.py
#   --label-only of the calibrated file: labels vary, signal shape does not)
# SET picks PRIORS=tools/t412/priors_calibrated_<SET>.json, OUT=/project/compbio-lab/mfa76/t412/
# synth/<SET>, SEED=0, and (anchored) ANCHOR=$DATA/aux/eic_v1_3_1_c3_average.h5. With the same
# inputs the decoded counts and the tables equal those of the Fir calibration run: compare
# CONTENT_SHA256.tsv and TABLES_SHA256 (h5 file bytes can differ between h5py / zlib builds).
# Fir (override the header on the command line; DATA etc. as env vars):
#   sbatch --account=def-maxwl --cpus-per-task=16 --mem=64000M --time=3:00:00 \
#       --output=/scratch/mforooz/t412/synth/logs/%x-%j.out tools/t412/synthgen_job.sh
# Every knob is an env var (exported in the shell, then plain `sbatch`; never `--export=...,a,b`).
#   COVPRIORS, TRACKSTATS  covstudy priors.json and track_stats.tsv -> priors_map.py (MAP=1)
#   FEATURES               covstudy features h5 (mapproxy): empirical mappability, and the gate
#   ROUNDS                 calibration rounds (generate CAL_CELLS cells, gate, correct); 0 = none
#   ANCHOR                 Average h5 over training rows (--anchor-average); empty = unanchored
#   COUNTS_ROOT            counts_path root written into measurements.tsv (e.g. the Solar path)
#   BIOLOGY                planted (default) | average | shifted | single (synthgen --biology);
#                          average needs ANCHOR. Version 5 (SYNTHGEN.md): SET=covfx_v5 picks
#                          PRIORS=tools/t412/priors_covfx_v5.json, BIOLOGY=average and the
#                          fold-free aux/eic_v1_3_1_c3_xpe_average.h5 and
#                          aux/t412_covstudy_features_xpe.h5. Its version-4 counterpart:
#                          SET=v3_anchored BIOLOGY=average with ANCHOR and FEATURES set to the
#                          same xpe files (no ANCHOR default for it: average mode then stops)
#   Version 6 (SYNTHGEN.md "Version 6"): SET=v6 builds $OUT/priors_v6.json with priors_v6.py
#                          from tools/t412/fits (unless PRIORS is given), with BIOLOGY=average,
#                          the xpe Average and features, and no old gate and no Average of the
#                          set (GATE=0, AVERAGE=0; realism2.py is the version-6 QC). Its knobs:
#   UNWIRE                 comma list of components to restore to version 4 (priors_v6.py)
#   LIBVAR                 fitted | off (synthgen --library-var; off = the Average-alone arm)
#   ALLOCATION             allocation.json (synthgen --allocation), e.g. tools/t412/fits/...
#   CHROMS                 comma list (synthgen --chroms), e.g. chr21 for a QC set
#   GATE                   1 (default; 0 under SET=v6): run synth_gate.py after generation
#   EXCLUDE                held-out fold (tools/t412/pefold_exclude.txt): passed to priors_map.py
#                          and synth_gate.py; COVPRIORS must come from covstudy with that fold
set -euo pipefail
REPO=${REPO:-$SLURM_SUBMIT_DIR}
DATA=${DATA:-/project/compbio-lab/mfa76/t412/data}
PY=${PY:-/project/compbio-lab/mfa76/envs/t412/bin/python}  # numpy, h5py, torch (+ scipy: gate)
GENOME=${GENOME:-$DATA/genome}
COV=${COV:-$DATA/tables/eic_v1_3_1_c3/covariates.json}
WITHHELD=${WITHHELD:-$DATA/tables/eic_v1_3_1_c3/withheld.tsv}
SET=${SET:-}
BUILD_V6=0
if [[ "$SET" == v6 ]]; then            # version 6: fold-free inputs, priors built from the fits
    [[ -z "${PRIORS:-}" ]] && BUILD_V6=1
    BIOLOGY=${BIOLOGY:-average}
    ANCHOR=${ANCHOR:-$DATA/aux/eic_v1_3_1_c3_xpe_average.h5}
    FEATURES=${FEATURES:-$DATA/aux/t412_covstudy_features_xpe.h5}
    GATE=${GATE:-0}
    AVERAGE=${AVERAGE:-0}
    OUT=${OUT:-/project/compbio-lab/mfa76/t412/synth/v6}
    PRIORS=${PRIORS:-$OUT/priors_v6.json}
fi
if [[ "$SET" == covfx_v5 ]]; then      # fold-free (xpe) anchor and features: the 15 fold
    PRIORS=${PRIORS:-$REPO/tools/t412/priors_covfx_v5.json}     # experiments never enter
    BIOLOGY=${BIOLOGY:-average}
    ANCHOR=${ANCHOR:-$DATA/aux/eic_v1_3_1_c3_xpe_average.h5}
    FEATURES=${FEATURES:-$DATA/aux/t412_covstudy_features_xpe.h5}
fi
if [[ -n "$SET" ]]; then
    PRIORS=${PRIORS:-$REPO/tools/t412/priors_calibrated_$SET.json}
    OUT=${OUT:-/project/compbio-lab/mfa76/t412/synth/$SET}
    FEATURES=${FEATURES:-$DATA/aux/t412_covstudy_features.h5}
    [[ "$SET" == anchored* ]] && ANCHOR=${ANCHOR:-$DATA/aux/eic_v1_3_1_c3_average.h5}
fi
OUT=${OUT:?set OUT to the output root (or SET)}
NAME=${NAME:-synth}
N_CELLS=${N_CELLS:-32}
VIEWS=${VIEWS:-2}
N_EXTRA=${N_EXTRA:-3}
ARMS=${ARMS:-}
SEED=${SEED:-0}
PRIORS=${PRIORS:-}
MAP=${MAP:-0}
COVPRIORS=${COVPRIORS:-$REPO/cruxvault/results/t412/covstudy/priors.json}
TRACKSTATS=${TRACKSTATS:-$REPO/cruxvault/results/t412/covstudy/track_stats.tsv}
FEATURES=${FEATURES:-}
ROUNDS=${ROUNDS:-0}
CAL_CELLS=${CAL_CELLS:-12}
CAL_EXTRA=${CAL_EXTRA:-8}
CAL_SEED=${CAL_SEED:-100}
ANCHOR=${ANCHOR:-}
COUNTS_ROOT=${COUNTS_ROOT:-}
AVERAGE=${AVERAGE:-1}
GATE_VIEWS=${GATE_VIEWS:-0,1}
LABELONLY=${LABELONLY:-0}
EXCLUDE=${EXCLUDE:-}
BIOLOGY=${BIOLOGY:-planted}
GATE=${GATE:-1}
UNWIRE=${UNWIRE:-}
LIBVAR=${LIBVAR:-}
ALLOCATION=${ALLOCATION:-}
CHROMS=${CHROMS:-}
XARG=()
[[ -n "$EXCLUDE" ]] && XARG=(--exclude-experiments "$EXCLUDE")
W=${SLURM_CPUS_PER_TASK:-1}
GW=${GEN_WORKERS:-$W}
export PYTHONPATH=$REPO/src:$REPO/tools
T=$REPO/tools/t412
echo "host $(hostname) start $(date -Is) out $OUT"
mkdir -p "$OUT"
if [[ "$BUILD_V6" == 1 ]]; then
    $PY "$T/priors_v6.py" build --base "$T/priors_covfx_v5.json" \
        --noise "$T/fits/noise_params.json" --libvar "$T/fits/libvar_params.json" \
        --nuisance "$T/fits/nuisance_bounds.json" --unwire "$UNWIRE" --out "$PRIORS"
fi
COMMON=(--genome "$GENOME" --covariates "$COV" --views "$VIEWS" --workers "$GW")
[[ -f "$WITHHELD" ]] && COMMON+=(--withheld "$WITHHELD")
[[ -n "$FEATURES" ]] && COMMON+=(--features "$FEATURES")
[[ -n "$ANCHOR" ]] && COMMON+=(--anchor-average "$ANCHOR")
if [[ "$MAP" == 1 ]]; then
    mkdir -p "$OUT/calib"
    PRIORS=$OUT/calib/priors_r0.json
    START=()                       # START_PRIORS: continue from an earlier calibrated file
    [[ -n "${START_PRIORS:-}" ]] && START=(--prev "$START_PRIORS")
    [[ -f "$PRIORS" ]] || $PY "$T/priors_map.py" --priors "$COVPRIORS" --track-stats "$TRACKSTATS" \
        "${START[@]}" "${XARG[@]}" --out "$PRIORS"
    for ((r = 0; r < ROUNDS; r++)); do
        C=$OUT/calib/r$r
        echo "round $r generate $(date -Is)"
        $PY "$T/synthgen.py" generate "${COMMON[@]}" --out "$C" --name synth --n-cells "$CAL_CELLS" \
            --n-extra "$CAL_EXTRA" --seed "$CAL_SEED" --priors "$PRIORS"
        echo "round $r gate $(date -Is)"
        $PY "$T/synth_gate.py" --tables "$C/tables/synth" --features "$FEATURES" \
            --priors "$COVPRIORS" --out "$OUT/calib/gate_r$r.json" --workers "$W" \
            --views "$GATE_VIEWS" "${XARG[@]}" > /dev/null
        $PY "$T/priors_map.py" --priors "$COVPRIORS" --track-stats "$TRACKSTATS" --prev "$PRIORS" \
            --calib "$OUT/calib/gate_r$r.json" "${XARG[@]}" --out "$OUT/calib/priors_r$((r + 1)).json"
        PRIORS=$OUT/calib/priors_r$((r + 1)).json
        rm -rf "$C/measurements" "$OUT/calib/gate_r${r}_work/arrays"
    done
    cp "$PRIORS" "$OUT/priors_final.json"
fi
if [[ "$LABELONLY" == 1 ]]; then         # the label-only control of the priors in use
    $PY "$T/priors_map.py" --label-only "$PRIORS" --out "$OUT/priors_labelonly.json"
    PRIORS=$OUT/priors_labelonly.json
fi
EXTRA=()
[[ -n "$PRIORS" ]] && EXTRA+=(--priors "$PRIORS")
[[ -n "$COUNTS_ROOT" ]] && EXTRA+=(--counts-root "$COUNTS_ROOT")
[[ -n "$LIBVAR" ]] && EXTRA+=(--library-var "$LIBVAR")
[[ -n "$ALLOCATION" ]] && EXTRA+=(--allocation "$ALLOCATION")
$PY "$T/synthgen.py" generate --genome "$GENOME" --covariates "$COV" --out "$OUT" --name "$NAME" \
    --n-cells "$N_CELLS" --views "$VIEWS" --n-extra "$N_EXTRA" --arms "$ARMS" --chroms "$CHROMS" \
    --dry-run
echo "final generate $(date -Is)"
$PY "$T/synthgen.py" generate "${COMMON[@]}" --out "$OUT" --name "$NAME" --n-cells "$N_CELLS" \
    --n-extra "$N_EXTRA" --arms "$ARMS" --seed "$SEED" --biology "$BIOLOGY" --chroms "$CHROMS" \
    "${EXTRA[@]}"
if [[ "$GATE" == 1 && -n "$FEATURES" && -f "$COVPRIORS" ]] && $PY -c "import scipy" 2>/dev/null; then
    echo "final gate $(date -Is)"
    $PY "$T/synth_gate.py" --tables "$OUT/tables/$NAME" --features "$FEATURES" \
        --priors "$COVPRIORS" --out "$OUT/gate.json" --workers "$W" --views "$GATE_VIEWS" \
        "${XARG[@]}"
fi
# the Average over the synthetic training tracks (synthetic-only training); it reads counts_path,
# so it is skipped when COUNTS_ROOT points to another cluster
if [[ "$AVERAGE" == 1 && -z "$COUNTS_ROOT" ]]; then
    $PY "$T/synthgen.py" average --tables "$OUT/tables/$NAME" --out "$OUT/aux/${NAME}_average.h5"
fi
(cd "$OUT" && find measurements tables synthgen -type f ! -name 'features.h5' -print0 | sort -z \
    | xargs -0 sha256sum > SHA256SUMS)
$PY "$T/synthgen.py" content-sums --root "$OUT" --out "$OUT/CONTENT_SHA256.tsv"
(cd "$OUT/tables/$NAME" && sha256sum measurements.tsv pairs.tsv withheld.tsv covariates.json \
    > "$OUT/TABLES_SHA256")
du -sh "$OUT/measurements" "$OUT" || true
echo "done $(date -Is)"
