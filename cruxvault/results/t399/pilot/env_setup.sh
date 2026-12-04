#!/bin/bash
# Epi4D pilot: environment on cs-venus-03, all under /localscratch/mfa76/epi4d_pilot.
#   (1) miniforge + env `epi4d` (macs2 2.2.4, samtools, bedtools, phantompeakqualtools, pyBigWig,
#       numpy, pandas, h5py, scipy, ucsc tools)
#   (2) the chip-seq-pipeline2 v2.2.2 image (encodedcc/chip-seq-pipeline:v2.2.2) as a SIF; its
#       task scripts (encode_task_filter.py, bam2ta, xcor, spr, macs2_signal_track_*) run the
#       ENCODE steps byte for byte
#   (3) GRCh38_EBV chrom sizes from the ENCODE portal (the pipeline's hg38 chrsz)
# Every cache and HOME points into the pilot root; nothing is written under /home or /project.
set -euo pipefail
R=/localscratch/mfa76/epi4d_pilot
source "$R/code/pilot/pilot_env.sh"
mkdir -p "$R/env" "$R/images" "$R/dl/ref"
echo "== env_setup $(date -u) host=$(hostname) job=${SLURM_JOB_ID:-none}"

MF_VER=24.11.3-0
if [ ! -x "$R/env/miniforge/bin/conda" ]; then
  cd "$R/env"
  curl -fsSL -o miniforge.sh \
    "https://github.com/conda-forge/miniforge/releases/download/${MF_VER}/Miniforge3-${MF_VER}-Linux-x86_64.sh"
  sha256sum miniforge.sh
  rm -rf "$R/env/miniforge"; bash miniforge.sh -b -p "$R/env/miniforge"
  rm -f miniforge.sh
fi
source "$R/env/miniforge/etc/profile.d/conda.sh"
if [ ! -d "$R/env/miniforge/envs/epi4d" ]; then
  conda create -y -n epi4d -c conda-forge -c bioconda --strict-channel-priority \
    python=3.7 macs2=2.2.4 samtools bedtools phantompeakqualtools pybigwig numpy pandas h5py \
    scipy ucsc-bedgraphtobigwig ucsc-bedclip pigz \
  || conda create -y -n epi4d -c conda-forge -c bioconda \
    python=3.7 macs2=2.2.4 samtools bedtools phantompeakqualtools pybigwig numpy pandas h5py \
    scipy ucsc-bedgraphtobigwig ucsc-bedclip pigz
fi
conda activate epi4d
conda list --export > "$R/env/epi4d.conda_list.txt"
{ echo "python $(python --version 2>&1)"; echo "macs2 $(macs2 --version 2>&1)";
  echo "samtools $(samtools --version | head -1)"; echo "bedtools $(bedtools --version)";
  echo "run_spp.R $(ls "$CONDA_PREFIX"/bin/run_spp.R 2>/dev/null)";
  python -c "import numpy,pandas,h5py,pyBigWig,scipy;print('numpy',numpy.__version__,'pandas',pandas.__version__,'h5py',h5py.__version__,'pyBigWig',pyBigWig.__version__ if hasattr(pyBigWig,'__version__') else 'n/a','scipy',scipy.__version__)"; } \
  | tee "$R/env/versions.txt"

SIF="$R/images/chip-seq-pipeline_v2.2.2.sif"
if [ ! -s "$SIF" ]; then
  singularity pull "$SIF" docker://encodedcc/chip-seq-pipeline:v2.2.2
fi
{ echo "sif $SIF sha256 $(sha256sum "$SIF" | cut -d' ' -f1)";
  singularity exec --cleanenv "$SIF" bash -c 'echo macs2 $(macs2 --version 2>&1); samtools --version | head -1; bedtools --version; java -jar $(which picard.jar) MarkDuplicates --version 2>&1 | tail -1; which encode_task_filter.py run_spp.R'; } \
  | tee -a "$R/env/versions.txt"

cd "$R/dl/ref"
if [ ! -s GRCh38_EBV.chrom.sizes.tsv ]; then
  curl -fsSL -o GRCh38_EBV.chrom.sizes.tsv \
    "https://www.encodeproject.org/files/GRCh38_EBV.chrom.sizes/@@download/GRCh38_EBV.chrom.sizes.tsv"
fi
echo "c95303fb77cc3e11d50e3c3a4b93b3fb  GRCh38_EBV.chrom.sizes.tsv" | md5sum -c - | tee -a "$R/env/versions.txt"
wc -l GRCh38_EBV.chrom.sizes.tsv
echo "== env_setup done $(date -u)"
