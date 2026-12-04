# Epi4D cluster setup (t405, chunk C4)

This folder records how the Epi4D build environment was set up on Nibi and on Solar (node cs-venus-03).
Fir refused SSH sessions on 2026-12-04 and has no setup here.

## Files

- `slurm/epi4d/env_setup.sh <root> [<pilot_root>]`: the port of the pilot's `env_setup.sh` and
  `pilot_env.sh` (`cruxvault/results/t399/pilot/`). It takes the root as an argument. It writes
  `<root>/env/epi4d_env.sh`, which every build job sources (HOME, caches, runtime, image, paths, and the
  `sx` function that runs a command in the image). It writes `<root>/env/versions.txt` (item, value) and
  `<root>/env/task_script_hashes.tsv` (script, sha256 of every `encode_task_*.py` in the image).
- `slurm/epi4d/probe.sh net|env <root> <cluster>`: the compute-node probes.
- `configs/epi4d/nibi.json`, `configs/epi4d/solar.json`: one config per cluster, with the pinned keys.
- `jobs.tsv`: the setup and probe jobs.
- `collect_setup.sh`: run later (chunk C11) from the worktree root. It reads each cluster once and writes
  `runtime.tsv`, `task_script_hashes.tsv`, `versions_nibi.txt`, `versions_solar.txt` and
  `download_rate_nibi.tsv`. It fills `runtime`, `runtime_version` and `sif_sha256` in the 2 configs.

## Solar (cs-venus-03), measured on 2026-12-04 by `srun` on the node

- Container runtime: `/usr/bin/singularity`, `singularity-ce version 4.1.2-focal`. The node has no `apptainer`.
- Pilot image: `/localscratch/mfa76/epi4d_pilot/images/chip-seq-pipeline_v2.2.2.sif`, 908,996,608 bytes,
  sha256 `74f1e9c494b3830eafb7a90da2a159ec0ccc97b38d48727a11751259632ccf04` (from the pilot's
  `env/versions.txt`; this equals the value that `PILOT.md` abbreviates). The pilot pulled it by the tag
  `docker://encodedcc/chip-seq-pipeline:v2.2.2`.
- Pilot environments (from `conda list --export`): `epi4d` has python 3.7.12, macs2 2.2.4, samtools 1.6,
  bedtools 2.31.1, phantompeakqualtools 1.2.2, r-base 4.2.3, pybigwig 0.3.22, numpy 1.21.6, pandas 1.3.5,
  h5py 3.7.0, scipy 1.7.3, ucsc-bedgraphtobigwig 472, ucsc-bedclip 469, pigz 2.8. `epi4d_py` has python
  3.11.18, numpy 2.4.6, pandas 3.1.2, h5py 3.16.0, pybigwig 0.3.30, scipy 1.17.1.
- The Solar config points `sif`, `chrsz`, `conda_sh`, `env_macs` and `env_counts` at the pilot folder,
  read-only. The new root `/localscratch/mfa76/epi4d` holds the Umap tracks, the build tree and the logs.
  `/localscratch` had 5.8 TB free of 7.1 TB.

## Nibi

- `env_setup.sh` installs miniforge 24.11.3-0 and creates the 2 environments with the versions above
  pinned. The solver can still pick different builds of the dependencies; `runtime.tsv` compares the
  pinned packages, and `versions_*.txt` keep the full record.
- The image is pulled by digest. The registry digest of `encodedcc/chip-seq-pipeline:v2.2.2` was
  `sha256:acc1cdbeba69a87da2158862c8ca4696ecf24099dfdcbf89d9a3e9d1a0b42982` on 2026-12-04 (read from
  registry-1.docker.io); the env job reads it again and records it as `image_ref`.
- Runtime choice: the runtime whose version equals Solar's (`singularity-ce 4.1.2`), as a native command
  or a module. Else apptainer, native first, then a module. The probe prints `apptainer --version`,
  `singularity --version` and the modules offered.
- `runtime`, `runtime_version` and `sif_sha256` stay `PENDING` in `nibi.json` until `collect_setup.sh` runs.

## What must agree, and what need not

- The ENCODE task scripts must agree: `task_script_hashes.tsv` compares the sha256 of every
  `encode_task_*.py` in the 2 images.
- The SIF files need not agree byte for byte. A SIF built from the same digest by 2 runtimes, or at 2
  times, has different bytes. Each config therefore holds its own `sif_sha256`, and the build records it
  per output (`image_sha256`).
- If the runtimes differ, `collect_setup.sh` appends a `runtime difference:` line here with both versions
  and the reason (foreman ruling 17). The smoke check `nibi_equals_solar` then decides whether it matters.

## Umap tracks

`https://bismap.hoffmanlab.org/raw/hg38/k36.umap.bed.gz` (18,933,698 bytes) and `.../k50.umap.bed.gz`
(7,969,055 bytes), sizes from the server headers on 2026-12-04. The sha256 of each copy is in
`versions_*.txt`.

runtime difference: nibi apptainer apptainer version 1.4.5, solar singularity singularity-ce version 4.1.2-focal; reason: no runtime version is offered on both compute nodes (nibi offers apptainer = /scratch/mforooz/epi4d/code/setup/probe.sh: line 30: apptainer: command not found, singularity = /scratch/mforooz/epi4d/code/setup/probe.sh: line 31: singularity: command not found, modules apptainer/1(@apptainer/1.2.4) apptainer/1-1.2.4(@apptainer/1.2.4) apptainer/1.2.4 apptainer/1.3.4 apptainer/1.3.5 apptainer/1.4.5 ; solar offers apptainer = /localscratch/mfa76/epi4d/code/setup/probe.sh: line 30: apptainer: command not found, singularity = singularity-ce version 4.1.2-focal). The smoke check nibi_equals_solar decides whether the difference matters.
