# Sourced by every pilot job: point HOME and every cache at the pilot root on /localscratch.
R=/localscratch/mfa76/epi4d_pilot
export HOME="$R/home"
export XDG_CACHE_HOME="$R/cache/xdg" XDG_CONFIG_HOME="$R/cache/config" XDG_DATA_HOME="$R/cache/data"
export CONDA_PKGS_DIRS="$R/cache/conda_pkgs" CONDA_ENVS_PATH="$R/env/miniforge/envs"
export PIP_CACHE_DIR="$R/cache/pip" PYTHONNOUSERSITE=1 PYTHONUNBUFFERED=1
export SINGULARITY_CACHEDIR="$R/cache/singularity" SINGULARITY_TMPDIR="$R/cache/singularity_tmp"
export APPTAINER_CACHEDIR="$SINGULARITY_CACHEDIR" APPTAINER_TMPDIR="$SINGULARITY_TMPDIR"
export TMPDIR="$R/tmp" MPLCONFIGDIR="$R/cache/mpl" R_LIBS_USER="$R/cache/R"
mkdir -p "$HOME" "$XDG_CACHE_HOME" "$XDG_CONFIG_HOME" "$XDG_DATA_HOME" "$CONDA_PKGS_DIRS" \
  "$PIP_CACHE_DIR" "$SINGULARITY_CACHEDIR" "$SINGULARITY_TMPDIR" "$TMPDIR" "$MPLCONFIGDIR" "$R_LIBS_USER"
SIF="$R/images/chip-seq-pipeline_v2.2.2.sif"
# the pipeline image: no host HOME, only the pilot root bound
sx() { singularity exec --cleanenv --no-home -B "$R" --pwd "$PWD" "$SIF" "$@"; }
