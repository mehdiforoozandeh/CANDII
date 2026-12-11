# Plan v6: a generator that passes a covariate-aware realism QC, then sizing, then training

Planner: 2026-12-10, on `exp/t412-synthetic-data` at 166cc462; amended once after the plan
review on 2026-12-10. This plan follows `.orchestrate/plan.md` (chunks C0 to C12). Chunk ids
start at C13. Branches are `chunk/t412cfx-C<n>`. Worktrees are under
`/Users/mforooz/Desktop/research/libbrechteam@sfu/CANDII/.claude/worktrees/.orchestrate-wt/jolly-agnesi-85fd07/C<n>`,
cut from `exp/t412-synthetic-data`.

## Goal

Priority order, from the ledger (`.longrun/GOALS.md`) and the decisions in force
(`.longrun/DECISIONS.md`, D1 to D23).

1. **P0 (G1, G6, G7, G9, G10, G11, G12; D3, D11, D13 to D18).** A generator, version 6, whose
   synthetic tracks pass a rebuilt realism QC ("QC v2") on every high-weight assay. QC v2
   compares each synthetic track with real tracks at the same covariates. The noise model and
   the covariate effects are fitted on EIC data, and each has a measured justification.
2. **P1 (G13; D19).** A gap table of train against blind covariate cells, and an allocation of
   synthetic tracks over those cells.
3. **P1 (D23).** The covariate-response test on paired real views, run on the existing
   label-only control arm (see C19 for what that arm contains).
4. **P1, only after the gate passes (G14; D3, D17, D20, D21, D22).** The training sweep on the
   Solar fast loop.

The horizon is open-ended (D10). The first measured result is the QC v2 calibration and the
QC v2 scores of the existing sets `v4_small` and `v5_small` (chunk C13b, wave 2, within one
day).

### Terms

- **High-weight assay**: an assay with 10 or more training cells, counted as unique `cell`
  values among uniform-layer, pooled, `in_eic = train` base rows outside the fold. There are
  8: chipseq-control, H3K4me3, H3K27ac, DNase-seq, H3K36me3, H3K4me1, H3K9me3, H3K27me3.
  ATAC-seq is not one. `realism2.py` computes this list and each run asserts it has 8 entries.
- **Real support**: a synthetic track is inside the real support when the uniform-layer
  training rows of its assay class outside the fold (base rows and knob views) hold (1) at
  least 3 rows with its run type, (2) a read-length range [min, max] that contains its read
  length, and (3) a log2-depth range that contains its depth. Lab and platform are not part
  of the support; their spread is in the residual of the reference intervals.
- **Gated track**: a synthetic track inside the real support. A track outside it is
  "extrapolated": it is scored and reported apart, and it does not enter the gate.
- **Knob view**: a row with `arm_knob` set (depth 0.50/0.25/0.125, nodedup, mapq 0, crop, se),
  made from the reads of its parent row.
- **Setup pair**: two base views of one synthetic library that differ only in read length or
  only in run type (`realism.syn_pairs`).
- **Round set**: the synthetic set `$T/synth/v6_r<k>` of round k.
- `N_EXTRA`: the generator's `--n-extra`, the number of extra assays per synthetic cell beyond
  the core assays.

### Changes against the foreman's request, with the reason

1. **The noise fit uses replicate pairs, with pseudoreplicates as the control.** The request
   named pseudoreplicates `pr1`/`pr2` as a source for the NB dispersion. `pr1` and `pr2` are
   random halves of the reads of one library (`synthgen.py:31`, `pr1 + pr2 = counts`). Given
   the total, each half is Binomial(n, 1/2). The difference `pr1 - pr2` therefore carries no
   dispersion above Poisson. C14 fits the dispersion on replicate pairs (`unit` = `br1`, `br2`
   of one experiment; 162 experiments have both). C14 runs the same estimator on `pr1`/`pr2`
   as a negative control: the control must return a dispersion near 0.
2. **Depth references use real read-level depth views first.** Thinning a count track per bin
   keeps the per-bin marginal distribution, but it breaks the dependence across bins: a
   fragment spans several bins and is kept or dropped as one unit
   (`tools/t412/covfx/depth.py`, docstring). So the autocorrelation and correlation statistics
   take their depth reference from the real depth views (720 training views at 0.50, 0.25,
   0.125). Per-bin thinning serves only the marginal statistics (Wasserstein-1, KS, quantiles,
   zero fraction).
3. **QC v2 is three modules, not one.** `realism2.py` (C13a) holds validity, matched
   marginals, correlation, diversity, the calibration and the gate. `noisefit.py` (C14) holds
   the count-model check, because it shares its estimator with the noise fit.
   `qc2_effects.py` (C15) holds covariate-effect reproduction. The gate reads the three
   outputs through the schemas pinned below.
4. **C21 replaces C10.** C10 (the old-QC ablation) is being closed. C21 scores the five
   existing ablation sets under QC v2 and writes the verdict that round 1 reads. No chunk uses
   the set `v5_seed1` or its jobs.
5. **Fitted models live in their own modules.** `noisefit.py`, `libvar.py`, `nuisance.py` and
   `gaptable.py` each export the function that the generator calls. C20 wires four calls
   behind priors keys. `synthgen.py` has one owner per wave.
6. **`tests/test_results_folders.py` is not in any Test command.** It fails 4 tests on this
   branch before any change (see Ground truth). Each chunk checks its own folder with the
   command form F below.

### Agent decisions (reversible by the PI; the foreman logs each in `.longrun/DECISIONS.md` at kickoff)

- A1. QC v2 intervals are 90 % intervals. The calibration band for held-out real tracks is an
  assay-level pass rate of 0.80 to 0.97 (nominal 0.90). The same band holds for the
  count-model and the effects calibration.
- A2. The gate needs at least 16 gated synthetic tracks per high-weight assay (QC sets are
  chr21 only, so tracks are cheap).
- A3. In every allocation cell inside the real support, at least 80 % of the generated tracks
  must be gated. A cell outside the real support is an "extrapolation cell"; each `QC2.md`
  reports the ungated share and lists those cells.
- A4. D20 "validation split matched to blind covariates" = the paired-end hold-out fold (14
  targets; the PI's second selector, repo `DECISIONS.md` 2026-12-08). Sparse validation (43
  targets) confirms the choice (`FAST_LOOP.md`, decision rule).
- A5. An assay with fewer than 10 training cells takes its fitted noise and variation
  parameters from its assay class (`source` = `class`).
- A6. Every fit and every real reference uses uniform-layer rows only.
- A7. The foreman records each merged result in the crux tree and taskhub (task t412; q103,
  q104; h110 to h112) at the merge, not at the end.

### Ground truth (verified by the planner on 2026-12-10)

- Local: `source ~/miniforge3/etc/profile.d/conda.sh && conda activate candii && PYTHONPATH=$PWD/src:$PWD/tools pytest -q tests/test_t412_realism.py tests/test_t412_synthgen.py tests/test_t412_covfx_common.py`
  -> 55 passed in 33 s. `tests/test_docs.py` -> 2 passed.
- Local defect, pre-existing: `pytest -q tests/test_results_folders.py` -> 4 failed, 2 passed.
  Causes: `cruxvault/results/t412/` is tracked without `runall.sh` and `MANIFEST.tsv`;
  `results/t371/compare/_x` is missing; a finding cites an untracked `results/t370` file. No
  chunk of this plan fixes them. Folder form F (below) passed on `cruxvault/results/t412_figs`.
- Solar is up (`ssh -o BatchMode=yes solar` exit 0). Python
  `/project/compbio-lab/mfa76/envs/t412/bin/python`: numpy 1.26.4, h5py 3.12.1, torch
  2.6.0+cu124, and scipy 1.15.1 (the covfx modules already use scipy). No matplotlib.
- Solar root `T=/project/compbio-lab/mfa76/t412`. Present: `code`, `code_v5`, `code_v5_c10`,
  `code_v5_c11`, `code_c12` (never modify any of them; `code` has no `VERSION` file);
  `synth/{v4_small, v5_small, v5_small_ls, v4avg, v5avg, v3_*}`;
  `covfx_work/ablation/{v5_no_dedup, v5_no_depth, v5_no_enrich, v5_no_mapq, v5_no_readlen}`
  (each has `tables/synth/measurements.tsv`);
  `fastloop/runs/{original_aug, v3_anchored_labelonly__real_aug_syn_f0.1}` with `seed0` to
  `seed5`, each with `run/ckpt.pt`; `data/eval/fastloop/{evalset_holdout.json,
  evalset_c3.json, typical_setup.json, holdout.tsv}`.
- Real table `$T/data/tables/eic_v1_3_2_c3/measurements.tsv`, 41 columns, including
  `depth_reads`, `run_type`, `read_length`, `platform`, `lab`, `dedup`, `mapq_threshold`,
  `unit`, `layer`, `arm_knob`, `arm_value`, `parent_measurement_id`, `has_pseudoreps`,
  `frag_len`, `counts_path` (prefix `h5:`). Each measurement directory holds `counts.h5`,
  `pr1.h5`, `pr2.h5`, `provenance.json`. Uniform-layer rows by `in_eic | unit | arm_knob`
  (fold included): train pooled base 240, train `br1` 163, `br2` 163, `br3` 6, train depth
  views 720, mapq 236, nodedup 240, crop 31, se 25; val pooled base 50, val `br1` 39, `br2`
  38, depth 150, mapq 50, nodedup 50, crop 38, se 16. 162 experiments have both `br1` and
  `br2`.
- The blind covariate design is in the vault, as metadata only:
  `cruxvault/results/t406/covshift/covshift_targets.tsv` (tracked; rows `set` = `blind`,
  `role` = `target`; 51 targets; columns `<covariate>.raw` for the 11 covariates) and
  `COVSHIFT.md`. The generator's blind setup is `synthgen.py:126-128`: 100 bp paired-end,
  Snyder, platform OBI:0002049; DNase-seq 76 bp paired-end, UW. 48 of 51 blind targets are
  from the Snyder lab; all 51 are paired-end. The broad-histone training maximum read length
  is 83 bp, so the broad-histone blind setup is outside the real support. No chunk opens a
  blind signal file.
- Generator: `synthgen.py generate` has `--arms` (`depth0.50, depth0.25, depth0.125, mapq0,
  nodedup`), `--biology average`, `--features`, `--priors`, `--n-extra`. `synthgen_job.sh`
  reads `SET`, `OUT`, `N_CELLS`, `N_EXTRA`, `ARMS`, `PRIORS`, `ANCHOR`, `FEATURES`,
  `COVPRIORS`. An 8-cell set of three chromosomes with no arms took 29 to 98 min on 12 cores
  (jobs 513167 to 513175). `nb_draw(rng, mu, size)` draws the units; the NB size is one
  constant per assay (`nb_size.<assay>`). The sets `v4_small`, `v5_small` and the five
  ablation sets have no arm views.
- Old realism numbers (old QC): `v4_small` 8 of 27 assays pass checks 1 to 3, `v5_small` 3 of
  27 (`cruxvault/results/t412_covfx/realism/REALISM.md`).

## Acceptance criteria

All from the repo root, after
`source ~/miniforge3/etc/profile.d/conda.sh && conda activate candii`.

1. `PYTHONPATH=$PWD/src:$PWD/tools pytest -q tests/test_t412_synthgen.py tests/test_t412_realism.py tests/test_t412_realism2.py tests/test_t412_noisefit.py tests/test_t412_qc2_effects.py tests/test_t412_libvar.py tests/test_t412_nuisance.py tests/test_t412_gaptable.py tests/test_t412_relabel_response.py tests/test_t412_synthgen_v6.py`
   -> 0 failed. This includes `test_v4_priors_output_is_bit_exact` and the version-5 digest
   test that C20 adds.
2. `grep -E '^Calibration: calibrated' cruxvault/results/t412_qc2_baseline/CALIBRATION.md` ->
   one line (QC v2 passes held-out real tracks at the nominal rate).
3. `PYTHONPATH=$PWD/tools python -c "import json; [json.load(open(f'tools/t412/fits/{n}.json'))['schema'] for n in ('noise_params','libvar_params','nuisance_bounds','allocation','qc2_calibration','countmodel_ref','effects_ref')]"`
   -> exit 0.
4. `grep -l -E '^Gate: pass$' cruxvault/results/t412_v6_r*/QC2.md` -> at least one file (G12).
   Until this holds, the foreman repeats the round chunk (C24) and starts no training chunk.
5. `grep -E '^Blind cells with zero training rows: [0-9]+' cruxvault/results/t412_gap/GAP.md`
   -> one line (D19).
6. `grep -E '^Verdict: (responds|does not respond|mixed)' cruxvault/results/t412_relabel_response/RESULT.md`
   -> one line (D23).
7. After criterion 4 only: `grep -E '^Best share: ' cruxvault/results/t412_v6_sweep/SWEEP.md`
   -> one line (D20), and
   `grep -E '^Verdict: ' cruxvault/results/t412_v6_finalists/RESULT.md` -> one line (D6, D21).
8. Existing Solar code directories are unchanged. At kickoff the foreman writes the baseline;
   at the end the same command gives the same output (`diff` -> empty):
   `ssh -o BatchMode=yes solar "cd /project/compbio-lab/mfa76/t412 && for d in code code_v5 code_v5_c10 code_v5_c11 code_c12; do echo \$d \$(find \$d -type f -not -name '*.pyc' | sort | xargs ls -l --time-style=+%s | sha256sum | cut -d' ' -f1); done" > .orchestrate/solar_code_baseline.txt`
   (a listing hash: path, size and modification time of every file; no file content is read).
9. `git status --short` -> empty; `git log origin/exp/t412-synthetic-data -1` shows the last
   merged chunk.

## Chunks

### Pinned for every chunk

**Hard rules (D7, D8, D9, G18).** EIC data only. The 15 paired-end fold experiments
(`tools/t412/pefold_exclude.txt`) are excluded from every fit, reference and score; every
output JSON carries `"n_excluded_experiments": 15`. Fits and real references use
uniform-layer rows only (A6). No blind signal file is opened; the blind board is never
scored. No new dependency. No matplotlib: figures are numpy JSON on Solar and
standard-library SVG locally (`tools/t412/realism_figs.py`, `realism_figs_svg.py`). Never
merge to main. Files in `cruxvault/INSTRUCTIONS/synthetic_data/pi/` and `.longrun/` are not
edited by any chunk. Each chunk commits and pushes its chunk branch.

**Solar use.** Compute only through Slurm: `sbatch -A compbio-lab` (CPU, or
`--gres=gpu:2080_ti:1` where the chunk says so); `-p default-debug --requeue` is allowed. No
compute and no h5 read on the head node (`ls`, `cat` of a text file and `sacct` are fine).
Check a job once per step; do not poll in a loop. ssh exit 69 or 255 means the tunnel is down:
stop and report it. Each chunk syncs its worktree to its own new code directory and uses only
that directory in `PYTHONPATH`. The directory name is `code_v6_C<n>`; a round chunk uses
`code_v6_C24r<k>`, one per round.

```bash
CODE=/project/compbio-lab/mfa76/t412/code_v6_C<n>          # new; never an existing code dir
WORK=/project/compbio-lab/mfa76/t412/v6_work/C<n>
rsync -a --exclude .git --exclude cruxvault/raw -e 'ssh -o BatchMode=yes' ./ solar:$CODE/
ssh -o BatchMode=yes solar "echo <git sha> > $CODE/VERSION"
# in every job: export PYTHONPATH=$CODE/src:$CODE/tools
PY=/project/compbio-lab/mfa76/envs/t412/bin/python
D=/project/compbio-lab/mfa76/t412/data
REAL=$D/tables/eic_v1_3_2_c3; FEAT=$D/aux/t412_covstudy_features_xpe.h5
AVG=$D/aux/eic_v1_3_1_c3_xpe_average.h5; XFOLD=tools/t412/pefold_exclude.txt
```

Pull back only small outputs (JSON, TSV, MD under 1 MB). Datasets stay on Solar. For rsync,
ssh options go in `-e 'ssh -o BatchMode=yes'`.

**Local tests.** `conda activate candii` and `PYTHONPATH=$PWD/src:$PWD/tools` from the chunk's
own worktree (without it, pytest tests the main checkout). Laptop tests use small arrays made
in the test; they read no cluster file.

**Test command forms.**

- Form T (tests): `source ~/miniforge3/etc/profile.d/conda.sh && conda activate candii && PYTHONPATH=$PWD/src:$PWD/tools pytest -q <test files>` -> 0 failed.
- Form F (results folder `X=cruxvault/results/<folder>`; AGENTS.md section 4.11):
  `bash $X/runall.sh && test -z "$(find $X -type f -size +1024k)" && git ls-files --error-unmatch $X/runall.sh $X/MANIFEST.tsv`
  -> exit 0. `runall.sh` takes no arguments, skips each step whose output exists, writes
  `MANIFEST.tsv` (`path`, `bytes`, `sha256`, `where`) and re-hashes every row; copy
  `cruxvault/results/t412_figs/runall.sh`. Files over 1 MB stay on Solar as manifest rows. A
  chunk adds its folder with `git add -f`. `.gitignore` belongs to C13b alone.

**Reused code (read, do not edit, unless the chunk owns the file).** `tools/t412/realism.py`:
`read_tsv`, `excluded`, `counts_path`, `real_tracks`, `knob_pairs`, `syn_pairs`,
`contrast_key`, `load_features`, `load_counts`, `track_stats`, `ks_ecdf`, `_acf`, `_slope`.
`tools/t412/covfx/common.py`: `load_rows`, `knob_pairs`, `replicate_pairs`, `load_track`,
`load_ctx`, `_exclude_ids`, `_blocks`, `_top1_share`, and the depth-matched null (the parent
thinned to the view's read count). Any log-ratio statistic with a CPM pseudocount needs the
depth-matched null (`cruxvault/results/t412_covfx/SUMMARY.md`, "Systemic finding").

**Covariate names (one mapping; every file and command uses these spellings).**

| component name (`Unwire:` line, `priors_v6.py --unwire`, gate) | priors keys it controls | `effects.json` keys | gate rule |
|---|---|---|---|
| `depth` | `depth.thin_after_dedup` | `depth0.50`, `depth0.25`, `depth0.125` | passes only if all three levels pass |
| `dedup` | `dedup.positions_per_bin`, `dedup.pe_position_mult`, `dup.<class>.rate` | `nodedup` | that key passes |
| `mapq` | `map.mapq_param_set`, `map.base_log_cal.*`, `map.q0_local*`, `map.q0_uniform*` | `mapq0` | that key passes |
| `readlen` | `map.se_beta.*`, `map.pe_beta.*` and their `_sd` | `readlen` | that key passes |
| `enrich` | `library.enrich_logsd.<class>` | none | not a covariate; no effect test |
| not wired: run type | none | `runtype` | reported, never gated |

**Interface 1: fitted-parameter and reference files** (`tools/t412/fits/<name>.json`,
committed, under 1 MB). Every file starts with the header keys `"schema"`, `"git_sha"`,
`"slurm_job_ids"` (non-empty list), `"table": "eic_v1_3_2_c3"`, `"layer": "uniform"`,
`"n_excluded_experiments": 15`, `"chroms"`.

```text
noise_params.json      "schema": "t412.noise.v1"                                   (C14)
  "mu_grid": [K floats]                 mean raw count per 25 bp bin, log-spaced
  "assays": {<assay>: {"source": "assay"|"class", "n_pairs": int,
      "phi": [K], "phi_lo": [K], "phi_hi": [K],     dispersion: var = mu + phi mu^2
      "phi_pr_control": [K],                        same estimator on pr1/pr2
      "a0": float, "a1": float,                     trend phi(mu) = a0 + a1 / mu
      "zero_test": {"obs": [K], "exp_nb": [K], "max_abs_diff": float, "verdict": "nb"|"zinb"},
      "zi": float}}                                 zero-inflation share; 0.0 unless "zinb"
  "classes": {<assay_class>: the same fields}

countmodel_ref.json    "schema": "t412.countmodel_ref.v1"                          (C14)
  "assays": {<assay>: {"mu_grid": [K], "fano_lo": [K], "fano_hi": [K],
                       "zero_lo": [K], "zero_hi": [K], "n_real": int}}
  "calibration": {"n_heldout_real", "heldout_real_pass_rate", "band": [0.80, 0.97],
                  "status": "calibrated"|"too strict"|"too lax"}

effects_ref.json       "schema": "t412.effects_ref.v1"                             (C15)
  "covariates": {<effects key>: {"classes": {<assay_class>: {"n_real_pairs",
      "stats": {<stat>: {"real_lo", "real_hi", "median", "median_lo", "median_hi"}}}}}}
  "calibration": {"n_heldout_pairs", "heldout_real_pass_rate", "band": [0.80, 0.97],
                  "status": "calibrated"|"too strict"|"too lax"}

qc2_calibration.json   "schema": "t412.qc2cal.v1"                                  (C13b)
  "interval": {...}                     the frozen interval-construction parameters
  "regression": {<stat>: {<assay_class>: {"coef": {...}, "resid_q05", "resid_q95"}}}
  "tuning_cv": {"folds": 5, "assay_pass_rate", "per_stat_coverage": {<stat>: float}}
  "calibration": {"n_heldout_real", "assay_pass_rate", "per_stat_coverage": {<stat>: float},
                  "band": [0.80, 0.97], "status": "calibrated"|"too strict"|"too lax"}

libvar_params.json     "schema": "t412.libvar.v1"                                  (C16)
  "assays": {<assay>: {"source": "assay"|"class", "n_cells": int,
      "peak_logsd": float, "peak_scale_bp": float,     peak-height spread around the Average
      "field_logsd": float, "field_scale_bp": float,   domain field, scale in [1e4, 1e5]
      "noise_floor_logsd": float,
      "field_acf": {"lags_bp": [..], "real": [..], "fit": [..]}}}
  "classes": {<assay_class>: the same fields}

nuisance_bounds.json   "schema": "t412.nuisance.v1"                                (C17)
  "params": {<param>: {"scale": "log"|"add", "center": float, "sd": float,
                       "lo": float, "hi": float, "n_groups": int, "n_tracks": int}}
  <param> in: "lab.snr", "lab.gc_lin", "lab.frag_shift_bp", "platform.gc_lin",
              "platform.nb_size_mult"

allocation.json        "schema": "t412.allocation.v1"                              (C18)
  "cells": [{"assay", "assay_class", "run_type", "read_length", "lab", "platform",
             "depth_log2": [lo, hi], "n_blind_targets", "n_train_rows", "weight",
             "in_real_support": bool}]
  "assay_mix": {<assay>: fraction}           the real training assay proportions
  "randomized": {<covariate>: [values or lo, hi]}   real EIC range of the other covariates
```

**Interface 2: module functions the generator calls** (pure numpy; each module also has
`to_priors(fit: dict) -> dict`, which returns flat priors keys):

```python
# tools/t412/noisefit.py (C14)
def phi_trend(mu, a0, a1) -> np.ndarray              # a0 + a1 / max(mu, 1e-6)
def units_size(lam_units, cover_bins, a0, a1) -> np.ndarray
    # NB size per bin for unit draws, so that coverage counts (a unit covers `cover_bins`
    # bins) have dispersion phi_trend(cover_bins * lam_units): size = 1 / (cover_bins * phi)
# tools/t412/libvar.py (C16)
def draw(rng, eta, valid, peak_logsd, peak_scale_bp, field_logsd, field_scale_bp, res=25) -> np.ndarray
    # multiplier m(i) > 0 with mean 1 over valid bins; library signal = eta * m, renormalized
# tools/t412/nuisance.py (C17)
def bound(value: float, param: str, P: dict) -> float   # clip to P["nuisance.<param>.lo"/".hi"]; no key -> value
# tools/t412/gaptable.py (C18)
def draw_setup(alloc: dict, assay: str, rng) -> dict
    # {"lab", "platform", "read_length", "run_type", "depth_log2", "kind": "alloc"}
```

Priors keys (absent or `""` = version-5 behavior, bit for bit): `noise.model` (`""` |
`"trend"`), `noise.a0.<assay>`, `noise.a1.<assay>`, `noise.zi.<assay>`; `library.var_model`
(`""` | `"fitted"`), `library.peak_logsd.<assay>`, `library.peak_scale_bp.<assay>`,
`library.field_logsd.<assay>`, `library.field_scale_bp.<assay>`; `nuisance.<param>.lo`,
`nuisance.<param>.hi`, and the measured SDs under the existing keys `lab.snr_sd`,
`lab.gc_lin_sd`, `lab.frag_sd_bp`, `platform.gc_lin_sd`, `platform.nb_size_mult_sd`.

**Interface 3: QC v2 outputs, one set of files per evaluated synthetic set.**

```text
qc2.json  "schema": "t412.qc2.v1"   (realism2.py run; under 1 MB; per-track rows go to qc2_tracks.tsv)
  header: "git_sha", "real", "synthetic", "exclude", "n_excluded_experiments", "chroms",
          "seed", "nominal": 0.9, "calibration_file", "calibration_sha256"
  "high_weight": [8 assays]
  "assays": {<assay>: {"n_syn", "n_syn_gated", "n_syn_extrapolated", "n_real",
      "n_real_cells_train", "high_weight": bool,
      "layers": {
        "validity":    {"status"},
        "marginals":   {"status", "stats": {<stat>: {"n", "k_in", "need", "median_z", "ref":
                        "thinned"|"adjusted"|"depth_view", "status"}}},
        "correlation": {"status", "n", "k_in", "need", "value", "lo", "hi"},
        "diversity":   {"status": "report", "syn_logsd_peak", "real_logsd_peak",
                        "syn_logsd_bg", "real_logsd_bg"},
        "count_model": {"status"}},            "not run" when no countmodel.json was given
      "pass": bool}}
  "cells": [{<allocation cell keys>, "n_syn", "n_gated", "in_real_support", "gated_share"}]
  "ungated_share": float
  "effects": {<effects key>: "pass"|"fail"|"not testable"|"not run"}
  "calibration": {"qc2", "count_model", "effects"}     each "calibrated"|"too strict"|"too lax"|"not run"
  "gate": {"status": "pass"|"fail"|"incomplete"|"uncalibrated", "failing_assays": [..],
           "missing_high_weight": [..], "short_cells": [..], "failed_components": [..],
           "untested_components": [..]}
  status values of a layer: "pass" | "fail" | "report" | "not run"

countmodel.json  "schema": "t412.countmodel.v1"   (noisefit.py check --reference countmodel_ref.json)
  "assays": {<assay>: {"status": "pass"|"fail", "mu_grid": [K],
      "fano": {"syn_median": [K], "real_lo": [K], "real_hi": [K]},
      "zero": {"syn_median": [K], "real_lo": [K], "real_hi": [K]},
      "frac_grid_in": float}}
  "calibration": copied from countmodel_ref.json

effects.json  "schema": "t412.effects.v1"   (qc2_effects.py score --reference effects_ref.json)
  "covariates": {<effects key>: {"status": "pass"|"fail"|"not testable", "n_real_pairs",
      "n_syn_pairs", "classes": {<assay_class>: {"stats": {<stat>: {"syn_median", "real_lo",
      "real_hi", "status"}}}}}}
  "calibration": copied from effects_ref.json
```

**Statistic rule (exact).** For an assay with n gated synthetic tracks and m gate statistics
(the marginal statistics plus the correlation), statistic j passes when the number of gated
tracks inside its 90 % real interval, k_j, is at least `need(n, m)` = the largest integer c
with P(Binomial(n, 0.9) >= c) >= 1 - 0.10 / m. An assay passes the marginals and correlation
layers when every such statistic passes. Tracks of one synthetic cell are not independent, so
the realized real pass rate is measured by the calibration, not assumed.

**Gate rule (D11, D15), computed by `realism2.py gate`.**

- `uncalibrated` when any of the three calibrations (`qc2`, `count_model`, `effects`) is not
  `calibrated`.
- else `incomplete` when a needed input is `not run`, or a high-weight assay has fewer than
  16 gated synthetic tracks (`missing_high_weight`), or an allocation cell inside the real
  support has a gated share below 0.80 (`short_cells`).
- else `pass` when (1) every high-weight assay passes validity, marginals, correlation and
  count_model, and (2) no wired component (`depth`, `dedup`, `mapq`, `readlen`; the table
  above) has status `fail`. A wired component whose effect is `not testable` is listed in
  `untested_components` and does not fail the gate.
- else `fail`.

**Outcome of each gate status.** `pass`: the generator gate is met. `fail`: the round chunk
writes its diagnosis and the next round runs; a wired component whose effect failed is
unwired in the next round and keeps its bounded nuisance draw (D18). `incomplete`: the same
chunk reruns the missing step (more cells, the missing input) until the status is `pass` or
`fail`; a chunk does not end on `incomplete`. `uncalibrated`: the chunk stops and reports; the
foreman runs C13r before any generator work.

**`QC2.md`: one file per evaluated set.** Its last four lines are exactly:
`Ungated share: <x> (<n> extrapolation cells)`,
`Calibration: <calibrated|too strict|too lax> (qc2 <x>, count model <x|not run>, effects <x|not run>)`,
`Assays passing: <n> of 8 high-weight; <n> of <m> all`,
`Gate: <pass|fail|incomplete|uncalibrated>`.

### C13a qc2-core   wave 1   (about 4 h; laptop only)

- Goal: build `tools/t412/realism2.py` and its tests. No Solar run. Subcommands: `calibrate`
  (writes `qc2_calibration.json` and `CALIBRATION.md`), `run` (reads the calibration file;
  writes `qc2.json`, `qc2_tracks.tsv`, `QC2.md` for one synthetic set), `gate` (recomputes
  the gate of a `qc2.json` with `--count-model countmodel.json --effects effects.json`;
  rewrites the last three lines of `QC2.md`; exit 0 only on `pass`).
  1. Validity: integer non-negative counts, no NaN, chromosome lengths, covariates in the
     vocabulary range.
  2. Real support and the high-weight list, as defined under Terms.
  3. Structure statistics (D13): the five `acf_*`, `gc_slope`, `map_slope`, `top1_share` of
     `realism.track_stats`. Reference = a 90 % prediction interval at the track's covariates,
     from a least-squares regression over real uniform-layer training rows (base rows and
     their knob views, which include the read-level depth views) on assay (fixed effect),
     log2 depth, 1 / read length, run type, dedup, MAPQ 0. The interval comes from
     leave-one-experiment-out residual quantiles per assay class. `ref` = `adjusted`.
  4. Marginal statistics (D13, D14): Wasserstein-1 distance of log1p CPM at 25 bp and at
     1 kb (gate), KS, quantiles and zero fraction (report). Reference = real base tracks of
     the assay thinned per bin to the synthetic depth d (Binomial(count, d / D), only D >= d),
     on a grid of at most 6 log2-depth levels per assay class; the nearest level within 0.25
     log2 is used. The real-against-real distances at the same level give the range.
     `ref` = `thinned`. Thinned tracks are never used for a structure statistic or for the
     correlation.
  5. Correlation (G10): Pearson of log1p CPM at 1 kb between a synthetic track and real
     tracks of other cells at the nearest real depth level (the base row or its 0.50, 0.25,
     0.125 depth view, within 0.5 log2). Range = the same statistic between real cells at
     that level. `ref` = `depth_view`. A track with no level within 0.5 log2 is extrapolated.
  6. Diversity (report): SD across tracks of log peak height (1 kb bins in the top 5 % of the
     Average) and of background, synthetic against real cells at the nearest depth level.
  7. The statistic rule and the gate rule above.
  8. `calibrate`: tuning uses 5 folds over the cells of the training rows (held-out fold
     scored as if synthetic against the other folds) and may change only the interval
     construction. The reported calibration is one pass over the `in_eic = val` uniform
     pooled base tracks outside the fold (50 before the fold is removed), scored against the
     training reference; no tuning step may read them. `status` follows band A1.
- Owns: `tools/t412/realism2.py`, `tests/test_t412_realism2.py`.
- Interfaces: produces Interface 3 (`qc2.json`, statistic rule, gate rule, `QC2.md` lines)
  and the `qc2_calibration.json` schema; consumes `realism.py` functions and the schemas of
  `countmodel.json` and `effects.json`.
- Tests (small arrays): a real-like track thinned to a low depth passes the Wasserstein check
  and fails the old pooled KS check; a shuffled track fails the acf statistics; a copy of the
  Average fails correlation as "above the range"; `need(n, m)` against hand-computed values;
  the calibration on simulated real tracks returns a pass rate inside the band, and the val
  tracks are not read during tuning (a spy on the loader); `gate` returns each of the four
  statuses on stub inputs, lists a `not testable` wired component in `untested_components`,
  and fails `depth` when one of its three levels fails; Wasserstein-1 against a hand case.
- Depends on: none.
- Serves: G9, G10, G11, G12; D11, D13, D14, D15.
- Test: form T with `tests/test_t412_realism2.py tests/test_t412_realism.py`.

### C13b qc2-run   wave 2   (about 3 h; Solar CPU jobs about 1 h)

- Goal: the first measured result. (1) Run `realism2.py calibrate` on Solar (chr21, seed 0);
  commit `tools/t412/fits/qc2_calibration.json`; write
  `cruxvault/results/t412_qc2_baseline/CALIBRATION.md` with the tuning result, the val
  result per statistic, and the last line
  `Calibration: <calibrated|too strict|too lax> (held-out real assay pass rate <x>, n <n>)`.
  (2) Run `realism2.py run` on `$T/synth/v4_small/tables/synth` and
  `$T/synth/v5_small/tables/synth`; write `v4_small/QC2.md` and `v5_small/QC2.md` (one file
  per set) and `SUMMARY.md` (both sets side by side, with the old-QC counts 8 of 27 and 3 of
  27). If C14 and C15 are merged, pass their outputs to `gate`; else the gate of these sets is
  `incomplete`, which is accepted for this chunk only. (3) Rewrite
  `cruxvault/INSTRUCTIONS/synthetic_data/QUALITY.md` as the QC v2 specification (layers,
  references, rules, calibration), at most 120 lines. (4) Add to `.gitignore` the lines
  `!cruxvault/results/t412_qc2_*/`, `!cruxvault/results/t412_noise/`,
  `!cruxvault/results/t412_libvar/`, `!cruxvault/results/t412_nuisance/`,
  `!cruxvault/results/t412_gap/`, `!cruxvault/results/t412_relabel_response/`,
  `!cruxvault/results/t412_v6_*/`, `!cruxvault/results/t412_figs_v6/`,
  `!cruxvault/results/t412_covfx_ablation/`.
- Owns: `tools/t412/realism2_job.sh`, `tools/t412/fits/qc2_calibration.json`,
  `cruxvault/INSTRUCTIONS/synthetic_data/QUALITY.md`, `.gitignore`,
  `cruxvault/results/t412_qc2_baseline/**`.
- Interfaces: produces `qc2_calibration.json`, which every later `realism2.py run` reads.
- Depends on: C13a.
- Serves: G9, G10, G11, G17; D11, D13, D14, D15.
- Test: form F with `X=cruxvault/results/t412_qc2_baseline`, then
  `grep -E -q '^Calibration: (calibrated|too strict|too lax)' cruxvault/results/t412_qc2_baseline/CALIBRATION.md && grep -E -q '^Gate: ' cruxvault/results/t412_qc2_baseline/v4_small/QC2.md && grep -E -q '^Gate: ' cruxvault/results/t412_qc2_baseline/v5_small/QC2.md`.
  A `too strict` or `too lax` verdict, honestly reported, completes the chunk and triggers
  C13r.

### C13r qc2-repair   conditional, before wave 3   (about 3 h)

- Goal: runs only if `CALIBRATION.md`, `countmodel_ref.json` or `effects_ref.json` reports a
  status other than `calibrated`. Repair the interval construction of the failing module
  (C13r may edit `realism2.py`; for the other two modules it edits only the reference-building
  code path), using the training folds only; then rerun the reported calibration on the val
  rows once and rewrite the calibration file and `CALIBRATION_R.md`. If the second verdict is
  still not `calibrated`, the foreman reports to the PI with the per-statistic coverage.
- Owns: `tools/t412/realism2.py`, `tests/test_t412_realism2.py`,
  `tools/t412/fits/qc2_calibration.json`, `cruxvault/results/t412_qc2_repair/**`; and, only
  when their calibration failed, `tools/t412/noisefit.py` with `countmodel_ref.json`, or
  `tools/t412/qc2_effects.py` with `effects_ref.json`.
- Depends on: C13b, C14, C15.
- Serves: G11; D13, D15.
- Test: form T with `tests/test_t412_realism2.py tests/test_t412_noisefit.py tests/test_t412_qc2_effects.py`,
  then form F with `X=cruxvault/results/t412_qc2_repair`, then
  `grep -E -q '^Calibration: (calibrated|too strict|too lax)' cruxvault/results/t412_qc2_repair/CALIBRATION_R.md`.

### C14 noisefit   wave 1   (about 5 h; Solar CPU jobs about 1 h)

- Goal: build `tools/t412/noisefit.py` with `fit`, `reference` and `check`.
  1. `fit` (D16): for each replicate pair (`common.replicate_pairs`, uniform layer: `br` base
     units of one training experiment that differ in neither antibody, donor, read length nor
     run type), at 25 bp on chr1 and chr8, scale the two tracks to a common depth, stratify
     bins by a mean proxy that is independent of the noise of the pair (the assay Average
     scaled to the pair's depth, K log-spaced strata), and estimate `phi` per stratum by
     moments: the excess of var(x1 - c x2) over its Poisson value, divided by the squared
     mean. Fit `phi(mu) = a0 + a1 / mu` per assay (per class when an assay has fewer than 5
     pairs). Bootstrap over experiments for `phi_lo`, `phi_hi`.
  2. Negative control: the same estimator on `pr1.h5` against `pr2.h5` of the same rows
     (`phi_pr_control`). It must be near 0; report it.
  3. Library-difference control: report how much of `phi` remains after a smooth enrichment
     difference between the two replicates is removed (fit `x1 ~ b + k (x2 - b)` at 1 kb
     first). The generator's NB holds the bin-level part only; the smooth part belongs to C16.
  4. Zero test (D16): per stratum, the observed zero fraction against the fraction expected
     from the fitted NB. `verdict` = `zinb` only if the largest absolute gap is above 0.02 on
     held-out (val) pairs; then fit `zi`.
  5. `reference` and `check`: a single-track count-model statistic that needs no replicate,
     computed the same way on real and synthetic tracks: stratify bins by the local mean
     (mean of the 1 kb neighborhood, the center +/- 200 bp left out), then the
     variance-to-mean ratio and the zero fraction per stratum. The statistic is a function of
     the local mean count, so depth needs no separate reference. `reference` writes
     `countmodel_ref.json`: the 5th to 95th percentile over real training base tracks per
     assay, and the calibration (the val base tracks scored against it; pass rate against
     band A1). `check` scores a synthetic set: an assay passes when at least 80 % of the grid
     points with data lie inside. Run `check` on `v4_small` and `v5_small`.
  6. Functions `phi_trend`, `units_size`, `to_priors` (Interface 2).
  7. `cruxvault/results/t412_noise/NOISE.md`: method, the per-assay table (a0, a1, n pairs,
     control, zero verdict), one SVG of phi against mu for 4 assays (standard-library SVG),
     the count-model verdict of the two old sets, and the last two lines
     `Count-model calibration: <status> (<rate>)` and `Noise model: <nb|zinb for: list>`.
- Owns: `tools/t412/noisefit.py`, `tools/t412/noisefit_job.sh`, `tests/test_t412_noisefit.py`,
  `tools/t412/fits/noise_params.json`, `tools/t412/fits/countmodel_ref.json`,
  `cruxvault/results/t412_noise/**`.
- Interfaces: produces `noise_params.json`, `countmodel_ref.json`, `countmodel.json`,
  Interface 2 (noisefit).
- Tests: on simulated NB pairs with known phi the estimator recovers a0 within 20 %; on
  simulated binomial halves it returns |phi| < 0.01; `units_size` gives coverage counts whose
  estimated dispersion is within 20 % of the target on a flat rate; the zero test flags a
  simulated zero-inflated sample and passes a plain NB sample.
- Depends on: none.
- Serves: G7, G6; D16, D15 (count-model layer).
- Test: form T with `tests/test_t412_noisefit.py`, then form F with
  `X=cruxvault/results/t412_noise`, then
  `PYTHONPATH=$PWD/tools python -c "import json; d=json.load(open('tools/t412/fits/noise_params.json')); assert d['schema']=='t412.noise.v1' and d['slurm_job_ids'] and d['n_excluded_experiments']==15 and d['layer']=='uniform' and len(d['assays'])>=8; c=json.load(open('tools/t412/fits/countmodel_ref.json'))['calibration']; assert c['status'] in ('calibrated','too strict','too lax')"`.

### C15 qc2-effects   wave 1   (about 4 h; Solar CPU jobs about 1 h)

- Goal: build `tools/t412/qc2_effects.py`, the covariate-effect reproduction layer, with
  `reference` and `score`. For each effects key (table "Covariate names") and per assay
  class: the change, from parent to view, of each scalar statistic of `realism.track_stats`,
  of the zero fraction, and of the log ratio per mappability stratum and per signal stratum.
  Log-ratio statistics are taken against the depth-matched null. `reference` uses the real
  knob-view pairs of training experiments (uniform layer, fold excluded) and writes
  `effects_ref.json`: the 5th to 95th percentile of the per-pair values and a bootstrap
  interval of the median. Its calibration scores the real pairs of val experiments as if
  synthetic (pass rate against band A1). `score` takes a synthetic set: pairs come from
  `realism.syn_pairs` (arm views and setup pairs); a key passes in a class when the synthetic
  median lies inside the real range for every gate statistic; a key passes when it passes in
  every class that is testable. A key with fewer than 3 real pairs or fewer than 3 synthetic
  pairs in a class is `not testable` there. Solar run: `reference` only (the existing sets
  have no arm views). Write `EFFECTS.md` with one table per key and the last line
  `Effects calibration: <status> (<rate>)`.
- Owns: `tools/t412/qc2_effects.py`, `tools/t412/qc2_effects_job.sh`,
  `tests/test_t412_qc2_effects.py`, `tools/t412/fits/effects_ref.json`,
  `cruxvault/results/t412_qc2_effects/**`.
- Interfaces: produces `effects_ref.json`, `effects.json`; consumes `realism.py` and
  `covfx/common.py` functions.
- Tests: a synthetic pair made by fragment-level thinning passes `depth0.50`; an identity
  pair fails it; a pair with reads removed at random fails `mapq0` on the mappability log
  ratio once the depth-matched null is applied; a class with 2 real pairs returns
  `not testable`.
- Depends on: none.
- Serves: G6, G8, G11; D4, D13, D15.
- Test: form T with `tests/test_t412_qc2_effects.py`, then form F with
  `X=cruxvault/results/t412_qc2_effects`, then
  `grep -E -q '^Effects calibration: (calibrated|too strict|too lax) \(0\.[0-9]+\)' cruxvault/results/t412_qc2_effects/EFFECTS.md`.

### C16 libvar   wave 1   (about 5 h; Solar CPU jobs about 1 h)

- Goal: build `tools/t412/libvar.py` (D17 default arm): fit the real between-cell variation
  around the Average per assay, and export the draw. Nothing in it is tied to a cell type:
  the parameters are per assay, and each library gets an independent random draw (G3).
  0. First check: the fold-free training base rows of `eic_v1_3_1_c3` (the table behind the
     Average file) and of `eic_v1_3_2_c3` are identical (compare `measurement_id` and
     `sha256` of the two `measurements.tsv`; text files, no h5 read). If they differ, build
     the Average from the `eic_v1_3_2_c3` rows in `$WORK` with `synthgen.py average`, use
     that, and say so in `LIBVAR.md`.
  1. `fit`: for each training base track (uniform, pooled) of an assay, form the
     leave-one-out Average (remove the track's own share; verify the weighting in
     `minicandi.dataset.build_average_h5` first), remove the track's global enrichment (fit
     `x ~ b + k (A - b)` at 1 kb), and take the residual log ratio. (a) Peak-height spread:
     SD across cells of the residual at peak bins (1 kb bins in the top 5 % of the Average),
     and its correlation length. (b) Domain field: the residual at 10 kb; its SD and its
     autocorrelation at lags 10 kb to 1 Mb; fit `field_logsd` and `field_scale_bp` in
     [1e4, 1e5]. Subtract the sampling-noise floor, measured as the same statistic between
     `pr1` and `pr2` of the track.
  2. `draw` (Interface 2): a multiplier with the fitted peak spread and domain field, mean 1.
  3. Validation on Solar, held-out (val) cells, three arms: the Average alone; Average x
     `draw` with the fitted parameters; and a null, Average x a random field with the same
     log SD and an unfitted scale (2 kb, the version-4 value). Statistics against real val
     tracks: `acf_10kb`, `acf_100kb`, and the Pearson of log1p CPM at 1 kb with real tracks.
     Report, per arm, the number of assays inside the real 10th to 90th percentile range.
  4. `LIBVAR.md`: method, the per-assay table, the validation table, and the last line
     `Library variation: fitted <n> of <m> assays inside the real range (Average alone <n>, null field <n>)`.
- Owns: `tools/t412/libvar.py`, `tools/t412/libvar_job.sh`, `tests/test_t412_libvar.py`,
  `tools/t412/fits/libvar_params.json`, `cruxvault/results/t412_libvar/**`.
- Interfaces: produces `libvar_params.json`, Interface 2 (libvar).
- Tests: `draw` has mean 1 and the requested log SD and correlation length within 15 % on a
  long array; zero SDs return all ones; `fit` on simulated tracks (Average x known field,
  Poisson noise) recovers `field_logsd` within 20 % after the noise floor is removed;
  determinism under a seed.
- Depends on: none.
- Serves: G3, G6, G10; D1, D17.
- Test: form T with `tests/test_t412_libvar.py`, then form F with
  `X=cruxvault/results/t412_libvar`, then
  `PYTHONPATH=$PWD/tools python -c "import json; d=json.load(open('tools/t412/fits/libvar_params.json')); assert d['schema']=='t412.libvar.v1' and d['slurm_job_ids'] and d['layer']=='uniform' and all(1e4<=v['field_scale_bp']<=1e5 for v in d['assays'].values())" && grep -E -q '^Library variation: fitted [0-9]+ of [0-9]+' cruxvault/results/t412_libvar/LIBVAR.md`.

### C17 nuisance   wave 1   (about 3 h; Solar CPU job about 30 min)

- Goal: build `tools/t412/nuisance.py` (D18): measure, on fold-free uniform-layer training
  base rows, the real between-lab and between-platform spread of the effects that the
  generator draws at random: GC slope (`lab.gc_lin`, `platform.gc_lin`), signal-to-noise as
  log top-1 % share (`lab.snr`), fragment shift from the `ext_extsize` file attribute
  (`lab.frag_shift_bp`), and the count-noise multiplier (`platform.nb_size_mult`; if no
  estimate is possible, `n_groups` = 0 and the bound is the version-4 SD). Use a model with
  assay fixed effects and group effects; shrink the group effects for their sampling error;
  `sd` is the SD of the shrunken effects, `lo` and `hi` their 5th and 95th percentiles.
  `tools/t412/covstudy.py` holds earlier forms of these statistics; its committed
  `priors.json` is not fold-free, so measure again. Export `bound` and `to_priors`
  (Interface 2). `NUISANCE.md`: the table (param, version-4 SD, measured SD, lo, hi, n
  groups) and the last line `Nuisance bounds: <n> of 5 parameters measured`.
- Owns: `tools/t412/nuisance.py`, `tools/t412/nuisance_job.sh`,
  `tests/test_t412_nuisance.py`, `tools/t412/fits/nuisance_bounds.json`,
  `cruxvault/results/t412_nuisance/**`.
- Interfaces: produces `nuisance_bounds.json`, Interface 2 (nuisance).
- Tests: `bound` clips and is the identity with no key; the shrunken-effect SD on simulated
  groups with known SD is within 25 %; `to_priors` returns floats under the pinned keys.
- Depends on: none.
- Serves: G5, G6; D18.
- Test: form T with `tests/test_t412_nuisance.py`, then form F with
  `X=cruxvault/results/t412_nuisance`, then
  `grep -E -q '^Nuisance bounds: [0-5] of 5 parameters measured' cruxvault/results/t412_nuisance/NUISANCE.md`.

### C18 gaptable   wave 1   (about 3 h; one small Solar CPU job)

- Goal: build `tools/t412/gaptable.py` (D19, G13). Inputs: the real table (metadata only) on
  Solar, and the blind design `cruxvault/results/t406/covshift/covshift_targets.tsv` (rows
  `set` = `blind`, `role` = `target`; the `.raw` columns). No signal file is read. A covariate
  cell is (assay, run type, read length, lab, platform, log2-depth band of width 1).
  1. `GAP.md` and `gap_cells.tsv`: for each cell that holds a blind target, the number of
     blind targets, of training base rows, and of training knob views, and whether the cell
     is inside the real support (Terms); the same on the three axes the PI named (cell type,
     assay, measurement): training cells per assay, assays per cell, and measurements per
     (assay, setup). Include the marginal tables per covariate (blind against train) and the
     line `Blind cells with zero training rows: <n> of <m>`.
  2. `allocation.json` (Interface 1): `weight` uniform over the blind-relevant cells within
     an assay; `assay_mix` = the real training assay proportions; `randomized` = the real EIC
     range of every other covariate (dedup, MAPQ threshold, antibody, donor, pipeline).
     Synthetic depth bands bracket the blind values.
  3. `draw_setup` (Interface 2) and `plan(alloc, n_tracks, seed)`, which returns the count of
     synthetic tracks per cell for a requested total; `GAP.md` shows the plan for 6, 12, 24
     and 36 synthetic cells.
- Owns: `tools/t412/gaptable.py`, `tests/test_t412_gaptable.py`,
  `tools/t412/fits/allocation.json`, `cruxvault/results/t412_gap/**`.
- Interfaces: produces `allocation.json`, Interface 2 (gaptable).
- Tests: on a toy table and a toy blind design: weights sum to 1 per assay; a blind cell with
  no training row is counted; `in_real_support` follows the three conditions; `plan` totals
  the request and follows `assay_mix`; `draw_setup` returns only values present in the
  allocation; fold experiments and non-uniform rows are dropped.
- Depends on: none.
- Serves: G13; D19.
- Test: form T with `tests/test_t412_gaptable.py`, then form F with
  `X=cruxvault/results/t412_gap`, then
  `grep -E -q '^Blind cells with zero training rows: [0-9]+ of [0-9]+' cruxvault/results/t412_gap/GAP.md`.

### C19 relabel-response   wave 1   (about 5 h; Solar jobs about 2 h)

- Goal: the covariate-response test of D23, on the arm that exists. What the arm contains
  (state this in every output): the checkpoints
  `fastloop/runs/v3_anchored_labelonly__real_aug_syn_f0.1/seed{0..5}/run/ckpt.pt` were
  trained on the real training rows and their augmented views plus version-3 anchored
  synthetic tracks generated with label-only priors, at a synthetic window share of 0.1. In
  those synthetic tracks the views of one track differ only in their covariate labels and in
  the mappability those labels imply (`tools/t412/SYNTHGEN.md`, "Shape variation and the
  label-only control"). The arm is not real tracks with synthetic labels. Whether this arm is
  the "relabelling" of D23 is an open wording question that the foreman raises with the PI;
  this chunk does not settle it and names the arm "label-only control arm (v3, share 0.1)".
  Baseline: `fastloop/runs/original_aug/seed{0..5}/run/ckpt.pt`.
  Build `tools/t412/relabel_response.py`. Pairs: real (parent, view) pairs of validation
  experiments outside the fold: read length (crop 36: 6, crop 50: 5), and as positive
  controls depth (42 per level), nodedup (42) and MAPQ 0 (42). For each pair and model,
  predict the target twice with the same inputs: once with the parent's covariate labels and
  once with the view's labels (reuse `fastloop/fast_score.py`: model loading,
  `apply_override`). Predicted response = the log ratio of the two predicted means per
  mappability stratum and per signal stratum, on chr21. Real response = the same log ratio
  between the two real tracks, against the depth-matched null. Score per pair: the Pearson
  correlation of predicted and real response over strata, and the error against a model with
  no response. Compare the two arms per pair, seed averaged (6 seeds each), with a 95 %
  bootstrap interval over experiments. Run through Slurm on CPU (`--gres=gpu:2080_ti:1` is
  allowed if the CPU run would pass 2 h). `RESULT.md`: the arm description, the table per
  covariate, and the last line `Verdict: <responds|does not respond|mixed>` for the
  read-length response of the label-only control arm against the baseline. Write
  `cruxvault/INSTRUCTIONS/synthetic_data/AUGMENTATIONS.md`: a register of training-set
  additions that are not synthetic data under D23, with one row for this arm: what it
  contains (as above), its table path, its result, and the note "naming against D23: open
  with the PI".
- Owns: `tools/t412/relabel_response.py`, `tools/t412/relabel_response_job.sh`,
  `tests/test_t412_relabel_response.py`,
  `cruxvault/INSTRUCTIONS/synthetic_data/AUGMENTATIONS.md`,
  `cruxvault/results/t412_relabel_response/**`.
- Interfaces: consumes `fastloop/fast_score.py` (read only) and the checkpoints above;
  produces the `relabel_response.py` command that C27 reuses on other checkpoints.
- Tests: with a stub model whose output follows a known function of the read-length label,
  the score is near 1; with a stub that ignores labels, the predicted response is 0 and the
  verdict is `does not respond`; the pair builder drops fold experiments.
- Depends on: none.
- Serves: G14; D6, D23.
- Test: form T with `tests/test_t412_relabel_response.py`, then form F with
  `X=cruxvault/results/t412_relabel_response`, then
  `grep -E -q '^Verdict: (responds|does not respond|mixed)' cruxvault/results/t412_relabel_response/RESULT.md && grep -q 'label-only control arm' cruxvault/INSTRUCTIONS/synthetic_data/AUGMENTATIONS.md`.

### C20 v6-wire   wave 2   (about 6 h; laptop, one small Solar smoke job)

- Goal: wire the wave-1 modules into `tools/t412/synthgen.py`, all behind the priors keys of
  Interface 2. With those keys absent, the version-4 and version-5 outputs are unchanged bit
  for bit.
  1. Before any edit: save decoded-array digests of a small version-5 run (average mode,
     `priors_covfx_v5.json`, with arms) into the new test file, as
     `test_v4_priors_output_is_bit_exact` does for version 4.
  2. Noise (D16): with `noise.model` = `"trend"`, the unit draw uses
     `noisefit.units_size(lam, cover_bins, a0, a1)` per bin in place of the constant
     `nb_size.<assay>`; `noise.zi.<assay>` > 0 adds zero inflation. The fragment-length-class
     path keeps its sum property.
  3. Library variation (D17): with `library.var_model` = `"fitted"`, `_gen_cell_average`
     multiplies `eta` by `libvar.draw(...)` in place of the version-4 jitter field.
  4. Bounded nuisance (D18): `view_effects` passes each drawn lab and platform effect through
     `nuisance.bound`.
  5. Allocation (D19): `generate --allocation <json>`: views after view 0 come from
     `gaptable.draw_setup`. Without the flag, `draw_views` is unchanged.
  6. Speed (G15): `generate --chroms chr21` generates the listed chromosomes only, for QC
     rounds. State in `SYNTHGEN.md` that a chr21-only set is for QC and is not a slice of a
     full set.
  7. `tools/t412/priors_v6.py build --base tools/t412/priors_covfx_v5.json --noise ... --libvar ... --nuisance ... [--unwire <list>] --out <json>`:
     writes a version-6 priors file with a `_v6` provenance block (input sha256 values, the
     unwired components). `--unwire` accepts the component names of the table "Covariate
     names" and restores that component's version-4 keys.
  8. `synthgen_job.sh`: `SET=v6` defaults (fold-free Average and features), and pass-through
     of `ALLOCATION` and `CHROMS`. Add a section "Version 6" to `tools/t412/SYNTHGEN.md` and
     update `cruxvault/INSTRUCTIONS/synthetic_data/GENERATOR.md` sections 2 to 4.
- Owns: `tools/t412/synthgen.py`, `tools/t412/synthgen_job.sh`, `tools/t412/priors_v6.py`,
  `tests/test_t412_synthgen_v6.py`, `tools/t412/SYNTHGEN.md`,
  `cruxvault/INSTRUCTIONS/synthetic_data/GENERATOR.md`.
- Interfaces: consumes Interfaces 1 and 2; produces the `generate` flags `--allocation`,
  `--chroms` and the `priors_v6.py build` command.
- Tests: version-4 and version-5 digests unchanged; with `noise.model` = `"trend"` the
  coverage dispersion of a flat-rate view, estimated with `noisefit`, is within 25 % of the
  target; with `library.var_model` = `"fitted"` two libraries of one assay differ by the
  requested log SD at 10 kb and the library mean stays 1; a bounded draw never leaves
  [lo, hi]; with `--allocation` every view after view 0 is an allocation cell; `--chroms`
  writes only the listed chromosomes; `priors_v6.py build --unwire mapq` restores the
  version-4 MAPQ keys.
- Depends on: C14, C16, C17, C18.
- Serves: G2, G3, G4, G5, G6, G7, G15, G17; D1, D5, D16, D17, D18, D19.
- Test: form T with `tests/test_t412_synthgen_v6.py tests/test_t412_synthgen.py`.

### C21 qc2-ablation   wave 3   (about 3 h; Solar CPU jobs about 1 h)

- Start condition: `Calibration: calibrated` in `CALIBRATION.md` (or in `CALIBRATION_R.md`
  after C13r), and `calibrated` in `countmodel_ref.json`.
- Goal: find, under QC v2, which version-5 component costs realism. This replaces C10. Run
  `realism2.py run` and `noisefit.py check` on the five ablation sets under
  `$T/covfx_work/ablation/` (`v5_no_dedup`, `v5_no_depth`, `v5_no_enrich`, `v5_no_mapq`,
  `v5_no_readlen`) and on `v4_small` and `v5_small` (seven sets, chr21, the same seed and
  calibration file). These sets have no arm views, so `qc2_effects.py` is not run on them and
  their gate is `incomplete`; this chunk reads the layers, not the gate. Write one `QC2.md`
  per set in `<set>/` and `ABLATION_QC2.md`: per set, the number of high-weight assays
  passing each layer and the failing statistics (with direction); per component, the change
  against `v5_small`. A component is named in `Unwire:` only if reverting it raises the
  number of high-weight assays that pass the marginals layer by 2 or more, or removes a
  failing statistic in 3 or more high-weight assays. The last two lines are exactly
  `Unwire: <comma list of component names, or none>` and
  `Repair: <one sentence per named component: the measured defect>`.
- Owns: `cruxvault/results/t412_qc2_ablation/**`.
- Interfaces: consumes the C13a and C14 commands and `qc2_calibration.json`; produces the
  `Unwire:` line that C22 reads.
- Depends on: C13b (and C13r if it ran), C14.
- Serves: G6, G12; D5.
- Test: form F with `X=cruxvault/results/t412_qc2_ablation`, then
  `grep -E -q '^Unwire: ' cruxvault/results/t412_qc2_ablation/ABLATION_QC2.md && grep -E -q '^Repair: ' cruxvault/results/t412_qc2_ablation/ABLATION_QC2.md`.

### C22 v6-round1   wave 4   (about 4 h; Solar CPU jobs about 1.5 h; no GPU)

- Start condition: all three calibrations are `calibrated`.
- Goal: the first version-6 set, with covariate arms, scored by the full QC v2.
  1. Build `tools/t412/priors_v6_r1.json` with `priors_v6.py build` from the three fit files
     and the `Unwire:` line of C21.
  2. Generate the round set `$T/synth/v6_r1` on Solar: `--biology average`, fold-free Average
     and features, `--chroms chr21`, arms `depth0.50,depth0.25,depth0.125,mapq0,nodedup`,
     `--allocation tools/t412/fits/allocation.json`, seed 0. Choose `N_CELLS` and `N_EXTRA`
     so that every high-weight assay has at least 16 gated base tracks and every allocation
     cell inside the real support has at least 5 tracks (`--dry-run` shows the plan).
  3. Run `noisefit.py check`, `qc2_effects.py score`, `realism2.py run` and
     `realism2.py gate`. On `incomplete`, fix the cause and rerun (see "Outcome of each gate
     status"). On `uncalibrated`, stop and report.
  4. Write `cruxvault/results/t412_v6_r1/QC2.md` (one set, the four final lines): the gate
     table per assay and layer, the effects table, the per-cell gated share and the
     extrapolation cells, the comparison with `v4_small` and `v5_small` under QC v2 (from
     C13b), and, when the gate is `fail`, a section "Diagnosis" with one row per failing
     (assay, statistic): direction, size, and the generator term that most likely causes it.
     A `fail` gate, honestly reported, completes the chunk.
- Owns: `tools/t412/priors_v6_r1.json`, `cruxvault/results/t412_v6_r1/**`.
- Interfaces: consumes C20 commands, the fit and reference files, Interface 3.
- Depends on: C13b (and C13r if it ran), C14, C15, C20, C21.
- Serves: G1, G12, G16 (arm views exist from here on); D3, D11, D15.
- Test: form F with `X=cruxvault/results/t412_v6_r1`, then
  `grep -E -q '^Gate: (pass|fail)$' cruxvault/results/t412_v6_r1/QC2.md && PYTHONPATH=$PWD/tools python -c "import json; d=json.load(open('cruxvault/results/t412_v6_r1/qc2.json')); g=d['gate']; assert g['status'] in ('pass','fail') and not g['missing_high_weight'] and not g['short_cells'] and len(d['high_weight'])==8"`.

### C23 v6-figs   wave 5   (about 3 h; one small Solar CPU job)

- Goal: the visual inspection figures the PI asked for, on a version-6 set (G16). Extend
  `tools/t412/realism_figs.py` and `realism_figs_svg.py`: figure 1 shows, on one region and
  for one sharp and one broad mark, the Average, one real track, and the version-6 views
  typical, blind setup, lowest depth arm, dedup off, MAPQ 0, and a second library of the same
  assay (library variation); figure 2 shows the QC v2 layers for the same tracks (the value,
  the matched real interval, and the reference type). Output
  `cruxvault/results/t412_figs_v6/{fig1_tracks.svg, fig2_qc2.svg, figs.json, FIGS.md}`. Use
  the round set of the newest finished round when the chunk starts; name it in `FIGS.md`.
- Owns: `tools/t412/realism_figs.py`, `tools/t412/realism_figs_svg.py`,
  `cruxvault/results/t412_figs_v6/**`.
- Interfaces: consumes `qc2_tracks.tsv` and the round set on Solar.
- Depends on: C22.
- Serves: G16; D9.
- Test: form F with `X=cruxvault/results/t412_figs_v6`, then
  `python3 -c "import xml.dom.minidom as m; [m.parse(f'cruxvault/results/t412_figs_v6/{n}') for n in ('fig1_tracks.svg','fig2_qc2.svg')]" && grep -q 'nodedup' cruxvault/results/t412_figs_v6/FIGS.md`.

### C24 v6-round<k>   waves 5, 6, ... (one chunk per round, k = 2, 3, ...; repeated until `Gate: pass`)

- Cost per round: about 3 to 4 h of one builder; Solar CPU about 1 to 1.5 h (chr21-only
  generation of the round set with arms on 12 cores, about 20 to 60 min, estimated from the
  three-chromosome 8-cell time; QC v2 about 15 min); no GPU. The first round measures the
  real time and states it in `QC2.md`.
- Goal: one repair round (G12, D3). Skipped if round k-1 ended with `Gate: pass`. Read the
  "Diagnosis" section of `cruxvault/results/t412_v6_r<k-1>/QC2.md`. Choose at most two
  repairs, each aimed at a named failing statistic. A repair is a priors change, a refit, an
  unwiring (the covariate then keeps its bounded nuisance draw, D18), or a change of a
  generator term in `synthgen.py` behind a new priors key (old priors stay bit-exact; the
  digest tests must pass). A repair must keep a measured basis in EIC data (G6, G7): a
  parameter moves only to a value inside its fitted interval, or the fit is redone and the
  fit file gets a new version. Tuning a parameter against the QC result alone is not allowed.
  The QC itself (`realism2.py`, the calibration and reference files) is not edited in a
  round. Then repeat steps 1 to 4 of C22 for `priors_v6_r<k>.json`, the round set
  `$T/synth/v6_r<k>`, the code directory `code_v6_C24r<k>`, and
  `cruxvault/results/t412_v6_r<k>/QC2.md`, and add a table "Round k against round k-1"
  (high-weight assays passing per layer). Record each repair and its reason in `QC2.md`.
- Owns: `tools/t412/priors_v6_r<k>.json`, `cruxvault/results/t412_v6_r<k>/**`,
  `tools/t412/synthgen.py`, `tests/test_t412_synthgen_v6.py`; one of `noise_params.json`,
  `libvar_params.json`, `nuisance_bounds.json` together with the module that fits it, only
  when the round refits it.
- Interfaces: as C22. A new priors key is added to the "Version 6" section of `SYNTHGEN.md`
  by the foreman at merge.
- Depends on: C22 (k = 2) or round k-1.
- Serves: G1, G6, G7, G12; D3, D10, D11, D15, D18.
- Test: form T with `tests/test_t412_synthgen_v6.py tests/test_t412_synthgen.py`, then form F
  with `X=cruxvault/results/t412_v6_r<k>`, then
  `grep -E -q '^Gate: (pass|fail)$' cruxvault/results/t412_v6_r<k>/QC2.md`.
- Foreman rule: if two rounds in a row do not raise the number of high-weight assays that
  pass, the foreman reports the remaining failures and the options to the PI in the next
  status report, and continues (D10).

### C25 v6-tables   wave T1 (only after a round ends with `Gate: pass`)   (about 5 h; Solar CPU about 3 h)

- Goal: the training tables. (1) Generate the full set `$T/synth/v6_full` (chr1, chr8, chr21;
  the passing priors; `--allocation`; arms on) with the number of cells that the 30 % share
  needs under `gaptable.plan`. Run the full QC v2 on it once (chr21) and write `QC2.md`. If
  the gate is `fail`, the chunk ends there with a "Diagnosis" section, builds no table, and
  the run goes back to C24 with that diagnosis. (2) Build `tools/t412/xreal.py`: the
  comparison arm of D17, i.e. the wired, validated transforms (`covfx` depth, read length,
  MAPQ, dedup `apply`) applied to real EIC training tracks at the allocation cells. Add its
  row to `AUGMENTATIONS.md` as "transformed real": an augmentation, not synthetic data (D23).
  (3) With `synthgen.py merge`, build the tables for shares 0.05, 0.10, 0.20, 0.30 of
  training windows (`--mix real_aug_syn --syn-frac`) and the transformed-real table at 0.10.
  No label-only table is built here; C26 builds the one it trains. Write `TABLES.md` with the
  realized window share of each table.
- Owns: `tools/t412/xreal.py`, `tests/test_t412_xreal.py`,
  `cruxvault/INSTRUCTIONS/synthetic_data/AUGMENTATIONS.md`,
  `cruxvault/results/t412_v6_tables/**`.
- Depends on: the passing round, C18, C19.
- Serves: G13, G14; D3, D17, D19, D20, D23.
- Test: form T with `tests/test_t412_xreal.py`, then form F with
  `X=cruxvault/results/t412_v6_tables`, then
  `grep -E -q '^Gate: (pass|fail)$' cruxvault/results/t412_v6_tables/QC2.md && { grep -q '^Gate: fail$' cruxvault/results/t412_v6_tables/QC2.md || { test -s cruxvault/results/t412_v6_tables/TABLES.md && grep -q 'transformed real' cruxvault/INSTRUCTIONS/synthetic_data/AUGMENTATIONS.md; }; }`.

### C26 v6-sweep   wave T2 (only if C25 ended with `Gate: pass`)   (about 6 h; about 10 GPU-h)

- Goal: the share sweep (D20). Runs: version-6 synthetic at shares 0.05, 0.10, 0.20, 0.30,
  seeds 0 to 2 (12 runs), fixed 160,000 windows, `--skip-headline`, one job per GPU
  (`--gres=gpu:2080_ti:1`, at most 4 at a time; about 37 min per run).
  Baselines must share the real tables and the training code: compare the sha256 of
  `src/`, `tools/minicandi/` and `tools/t412/fastloop/` in this chunk's code directory with
  the directory recorded in the baseline's `run.json`. If equal, reuse `original_aug` (6
  seeds) and the label-only control arm v3 at share 0.1 (6 seeds). If not equal, retrain
  `original_aug` with seeds 0 to 2 from this chunk's code directory and say so.
  Selection: the share with the best paired per-target change on the paired-end hold-out fold
  (`tools/t412/fastloop/paired.py`), confirmed on sparse validation (interval includes 0 or is
  above it, at most 0.01 loss). Then build the version-6 label-only control table at that
  share (`priors_map.py --label-only` on the passing priors, the same cells) and train it
  with seeds 0 to 2 (3 runs), so that the `FAST_LOOP.md` decision rule can run in full.
  `SWEEP.md`: one row per share (hold-out and validation change against `original_aug`, 95 %
  interval), the best share against its label-only control, a paragraph on the
  winner's-curse risk (the best of four shares is chosen on 14 targets and 3 seeds, so its
  hold-out gain is biased upward; C27 measures it again on new seeds), and the last line
  `Best share: <value or none> (<rule result>)`. The blind board is not scored.
- Owns: `cruxvault/results/t412_v6_sweep/**`.
- Depends on: C25.
- Serves: G14; D6, D20.
- Test: form F with `X=cruxvault/results/t412_v6_sweep`, then
  `grep -E -q '^Best share: ' cruxvault/results/t412_v6_sweep/SWEEP.md && grep -q -i "winner's curse" cruxvault/results/t412_v6_sweep/SWEEP.md`.

### C27 v6-finalists   wave T3   (about 6 h; about 10 GPU-h, or about 1 GPU-h if `Best share: none`)

- Goal: the finalists.
  If `Best share: none`: run only (a) the monitor of D22 on the share-0.10 sweep checkpoints
  and (b) `relabel_response.py` on the same checkpoints; write `RESULT.md` with the last line
  `Verdict: synthetic does not beat the label-only control`.
  Else, at the best share: (1) version 6 with seeds 3 to 5 (new seeds; 6 in total with the
  sweep) and its label-only control with seeds 3 to 5 (6 in total); the transformed-real arm
  with seeds 0 to 2; (2) the schedule arm of D21 with seeds 0 to 2: the same mix, with the
  last 15 % of the 160,000 windows on real rows only (add the option to
  `tools/t412/fastloop/run.py`; the total number of windows is fixed; the default path is
  unchanged); (3) the monitor of D22 (`tools/t412/latent_probe.py`): a logistic classifier,
  real against synthetic, on the model's latent vectors of held-out windows (numpy only;
  report the accuracy against 0.5); (4) `relabel_response.py` on the version-6 checkpoints.
  All arms use the tables of C25 and C26 and one code directory; baselines follow the rule of
  C26. `RESULT.md`: the table (the gain on seeds 3 to 5 alone beside the 6-seed gain) and the
  last line
  `Verdict: <synthetic beats the label-only control|synthetic does not beat the label-only control|mixed>`
  under the two-selector rule (D6). Headline scores only for arms that pass.
- Owns: `tools/t412/fastloop/run.py`, `tests/test_t412_fastloop_run.py`,
  `tools/t412/latent_probe.py`, `tests/test_t412_latent_probe.py`,
  `cruxvault/results/t412_v6_finalists/**`.
- Tests: `tests/test_t412_fastloop_run.py`: with the new option absent, the resolved
  training configuration and the command sequence of `run.py` equal those saved from the
  unedited file; with the option, the window total stays 160,000. `latent_probe.py` returns
  about 0.5 on identical distributions and above 0.9 on separated ones.
- Depends on: C26.
- Serves: G14; D6, D15, D17, D21, D22, D23.
- Test: form T with `tests/test_t412_latent_probe.py tests/test_t412_fastloop_run.py`, then
  form F with `X=cruxvault/results/t412_v6_finalists`, then
  `grep -E -q '^Verdict: ' cruxvault/results/t412_v6_finalists/RESULT.md`.

### Wave table

| wave | chunks | note |
|---|---|---|
| 1 | C13a, C14, C15, C16, C17, C18, C19 | file sets disjoint; all start now |
| 2 | C13b, C20 | C13b is the first measured result; C20 after C14, C16, C17, C18 |
| (conditional) | C13r | only if a calibration is not `calibrated`; blocks waves 3 and later |
| 3 | C21 | needs `Calibration: calibrated` |
| 4 | C22 | first version-6 gate result |
| 5, 6, ... | C23 (once), C24 round k | C23 owns the figure tools; C24 owns `synthgen.py` |
| T1, T2, T3 | C25, C26, C27 | start only after `Gate: pass` (D3) |

## Decisions needed

None for this plan. D13 to D23 settle every PI-level choice. The agent decisions A1 to A7
are in the Goal section; the PI can reverse any of them in the decisions log.

Held by the foreman, outside this plan: the wording of D23 against what the label-only
control arm contains (C19). The plan does not settle it.

### C13f gate bar with an effect-size floor (D36)   wave QC
Goal: implement the PI's gate bar D36 in the set-level realism check: a synthetic set passes when at most 2 of the 8 high-weight assays fail, and an assay fails only on a statistic that is significant (adjusted p <= alpha, unchanged) AND whose effect size exceeds a per-statistic floor. Effect size = set distance (W1 between per-track value sets) divided by a real-only scale (agent's choice, e.g. the real tracks' per-statistic spread); the floor per statistic = a high quantile (agent's choice, e.g. 95%) of that effect size over held-out real-vs-real calibration sets. Calibrate on real tracks only (no synthetic set may influence the floor); write the floor to the calibration json and COMMIT it before any synthetic set is scored (commit order is the proof). Report the full gate's real pass rate on held-out real 8-assay sets (target >= 0.90) and its power (wrong-assay real sets and v5_small must still fail). Then rescore, QC only, the merged rounds 4, 5 and 6 synthetic sets (all seeds) under the new bar.
Owns: tools/t412/realism2.py, tests/test_t412_realism2.py, cruxvault/results/t412_qc2_floor/**
Interfaces: `realism2.py gate` keeps its CLI; new verdict fields per assay: effect, floor, fail_sig_only (significant but under floor); set-level fields: n_hw_fail, gate_rule "<=2 of 8 + floor".
Depends on: C13s, C24r6
Serves: G11, G12, G1 (D36, D30)
Test: PYTHONPATH=$PWD/src:$PWD/tools pytest -q tests/test_t412_realism2.py && grep -E "^Calibration: |^Gate rounds: " cruxvault/results/t412_qc2_floor/FLOOR.md

### C13g floor recalibrated to the 90% target (D37)   wave QC2
Goal: choose the floor quantile by a real-only rule: on the floor batch (or a separate tuning batch of real draws), the quantile at which real 8-assay sets pass closest to 0.90; confirm on the held-out gate-test batch; report per-assay power against wrong-assay real sets beside the q0.95 values. Commit the new floor before rescoring. Then rescore once, QC only, all 9 sets of rounds 4-6 (and v4/v5_small). Every report states the bar changed after one scoring (q0.95 first, D36 -> D37).
Owns: tools/t412/realism2.py, tests/test_t412_realism2.py, cruxvault/results/t412_qc2_floor2/**
Serves: G11, G12 (D37)
Test: PYTHONPATH=$PWD/src:$PWD/tools pytest -q tests/test_t412_realism2.py && grep -E "^Calibration: |^Gate rounds: " cruxvault/results/t412_qc2_floor2/FLOOR.md

### C25 exploratory chr21 training test (D38)   wave T1
Goal: does synthetic data help CANDI training on the pilot chromosome? Synthetic source round-5 priors (D39); allocation per D19 (gap table results/t412_gap); arms: synthetic share 0 (baseline), 0.10, 0.30, plus the relabelling bar (D6, results/t412_share01_control); 3 seeds each; chr21 only (D32). Metrics: imputation, correction (denoising), calibration on held-out real chr21 data, each with seed spread; never the blind board. Labelled exploratory everywhere (overrides D3 for this test only).
Owns: tools/t412/fastloop/**, tools/t412/mix_job.sh, cruxvault/results/t412_mix_chr21/**
Serves: G14, G13 (D38, D20, D6)
Test: grep -E "^Verdict: " cruxvault/results/t412_mix_chr21/RESULT.md

### C24r7 v6 round 7: repair the covariate effects   wave R7
Goal: default = round 6 without the DNase field, keeping the H3K4me1 field. Repair the failing covariate-effect components of the v1 effects check (depth, dedup, MAPQ, read length) in the generator; dedup is unwired (C21): rewire it in a form that keeps the count model passing, or show why it cannot be. Do not change any QC scorer. chr21, 3 seeds; score with the committed checks; the foreman rescores under the D37 floor.
Owns: tools/t412/synthgen.py, tests/test_t412_synthgen_v6.py, tools/t412/priors_v6_r7.json, cruxvault/results/t412_v6_r7/**
Serves: G4, G6, G12 (D38, D33)
Test: PYTHONPATH=$PWD/src:$PWD/tools pytest -q tests/test_t412_synthgen_v6.py && grep -E "^Gate: " cruxvault/results/t412_v6_r7/QC2.md

### C24r8 v6 round 8: remaining effects, DNase enrichment, held-out effect fits   wave R8
Goal: start from priors_v6_r7.json. (1) Make the effect fits honest: fit the round-7 effect keys (dedup mix and copies, MAPQ-0 GC weights) on real pairs disjoint from those the v1 effects check scores, or show the check's pairs leave none, and report round-7 fits vs held-out fits. (2) Repair what still fails: control paired-end depth (reference gap like histone? then same arm rule), ATAC and control dedup, DNase and control MAPQ-0, DNase top1_share (too low without the field; a weaker DNase field or enrichment term, judged against acf and 1 kb Pearson). Do not change any QC scorer. chr21, 3 seeds (1, 6, 11), D40 gate.
Owns: tools/t412/synthgen.py, tests/test_t412_synthgen_v6.py, tools/t412/priors_v6_r8.json, cruxvault/results/t412_v6_r8/**
Serves: G4, G6, G7, G12 (D33, D38, D40)
Test: PYTHONPATH=$PWD/src:$PWD/tools pytest -q tests/test_t412_synthgen_v6.py && grep -E "^Gate: " cruxvault/results/t412_v6_r8/QC2.md

## Log
- 2026-12-10 plan review (cold, opus): amend; 13 must-fix items applied by planner. C10 closed, Solar 513178 cancelled. PI D25: label-only arm = planted-biology synthetic, own category, bar to beat.
- 2026-12-10 wave 1 spawned from exp/t412-synthetic-data: C13a C14 C15 C16 C17 C18 C19.
- 2026-12-10 C18 done (a54331b0): 7 of 8 blind cells have zero training rows; 35 allocation cells (33 extrapolation). Diff 4191 lines (code 497): held for a wave-1 batch review before merge.
- 2026-12-10 C15 done (72d4bd49): Effects calibration: calibrated (0.917), 11/12 val cells; control/DNase/runtype untested (<3 val pairs). Held for batch review.
- 2026-12-10 C13a done (74d7a1c6): realism2 code, 25 tests; fixture CV assay pass 0.917. Risk: val calibration has ~50 tracks, 'too lax' likely (C13b/C13r). Held for batch review.
- 2026-12-10 C17 done (8f1cc3ef): 5/5 nuisance params measured; lab SDs below v4 (snr .167, gc 1.69, frag 17.9 bp), platform gc 1.10 (2.75x v4); nb_size_mult not above null. Only 3-4 labs. Held for batch review.
- 2026-12-10 C14 done (a645c5e0): NB with dispersion trend fitted (158 pairs); Count-model calibration: too strict (0.750, 36 held-out tracks, SE 0.072) -> C13r must repair the count-model check; chipseq-control pr control 0.08 unexplained. Held for batch review.
- 2026-12-10 C16 done (24dee9bc): fitted 16/23 inside range vs Average alone 18, null 7 (seed noise ~1). Bound binds; retry 1 with [1e4,1e6] (D26).
- 2026-12-10 C19 done (c6848891): Verdict mixed; label-only arm responds to read length like original_aug (r .751 vs .752, diff -0.001 [-0.155,+0.169]); gain within base-arm seed noise; no arm diff on depth/nodedup/MAPQ0. 3.27 GPU-h. Held for batch review.
- 2026-12-10 C16 retry 1 done (e1c54085): 13/23 vs Average 18, null 7; acf_10kb/100kb too high; hypothesis: Poisson-only noise. Wave 1 complete; code review next.
- 2026-12-10 review (opus, read-only): 108 tests pass on merged tree; merged C13a C15 C16 C17 C18 C19. C16 note: real acf range built from train+val (plan says val); fit reads no val; accepted. C17 bounds near min/max of 3-6 groups: C20 clipping is expected.
- 2026-12-10 C14 send back (retry 1): calibration scored per track, gate scores per-assay median curve; "too strict (0.750)" void until recomputed.
- 2026-12-10 C14 retry 1 accepted (e8cd62b5): Count-model calibration: calibrated (0.967, resampled 2-track subsets; exact events 3/3; SE ~0.057, weak). Merged.
- 2026-12-10 wave 2 spawned from ada4b13e: C13b, C20.
- 2026-12-10 C13b accepted (30f59e7c), merged: Calibration too strict (n/a: no val assay has >=3 gated tracks; correlation coverage 0.704); v4_small 5/27, v5_small 3/27; ungated share 0.489; D27 not implemented. C13r spawned.
- 2026-12-10 C13r spawned from 4fbdab1f (calibration unit, correlation interval 0.704, D27 nearest settings).
- 2026-12-10 C20 done (8aed2883): v6 wired, v4/v5 digests bit-exact, smoke 513344 ok; Failed: PE ChIP 5-13x over-dispersed at mean<1 (mate overlap). Sent back (retry 1) to count PE like real tracks. Code review (685 lines) after retry.
- 2026-12-10 C20 retry 1 done (e89a1175): real PE tracks count both mates (EXT_RULE); generator now adds the doubling once, phi from SE fits; dispersion within 25% of phi at mean 0.18-0.45; PE/SE ratio 1.65 synthetic vs ~2.3 real (n=2). Code review spawned.
- 2026-12-10 C20 accepted after review, merged 777243a8. Foreman fix (<20 lines, D29): clip measured per-lab values to nuisance bounds in v6 mode.
- 2026-12-10 C13r accepted (06df9e7d), merged: still too strict (event pass 0.603, size 16); corr cov 0.758, acf_25bp 0.697; ungated 0.045; cause: band width depends on reference cell count, val assays have few. Stop rule: ask PI.
- 2026-12-10 PI (D30): keep working until real passes 90%; per-measurement distribution comparison, synthetic vs real not meaningfully different. Chunk C13s (third QC repair, set-level two-sample gate) spawned from 827f0000; owns realism2.py, tests, qc2_calibration.json, results/t412_qc2_sets/**.
- 2026-12-10 C13s done (f21e09c6): set-level permutation W1, min-p, alpha 0.10; Calibration: calibrated (0.892, SE 0.022, 204 held-out sets); power 0.923; v4_small 3/8, v5_small 0/8. Review spawned before merge.
- 2026-12-10 C13s accepted after review, merged. Caveats: 200/204 calibration sets were also tuning sets (val 4/4 testable); power hole: H3K27me3/H3K36me3/H3K27ac sets pass as H3K4me1 (fail rate 0), H3K27me3 vs H3K9me3 0.67; value-distribution stat cannot see v5 sparsity at matched depth. Gate needs >= 16 gated tracks per assay. Wave 3 C21 and wave 4 C22 spawned in parallel (disjoint files).
- 2026-12-10 C21 accepted, merged (64715039): Unwire: dedup (removing dedup cap: HW 0 -> 3 [seed1 4]; dedup raises acf_25bp in 8/8 HW assays, count model fails 6/8); check-seed floor +-1; v5_no_depth byte-identical to v5_small (depth untested). Implication for C24: dedup cap is the first suspect if v6 fails acf_25bp.
- 2026-12-10 C22 accepted, merged (2846b589): Gate fail all 3 sets, 0/8 HW. ChIP count model fails 7/7 (too many zeros, Fano too high); acf_25bp too high 7-8/8; nodedup fails 135-138/170; Average alone 30-32 failing pairs vs library variation 39 (seed noise 2); libvar Pearson 1kb too low 8/8. Bug: plan_cells draws H3F3A (no Average) -> KeyError at seed 0. 23 CPU-h. D28 trigger: ask PI.
- 2026-12-11 PI D31: default arm = Average alone. C24 round 2 spawned (worktree C24r2, branch chunk/t412cfx-C24r2): fix plan_cells H3F3A crash; repairs = unwire dedup (C21) + ChIP excess zeros/Fano; two Average-alone seeds.
- 2026-12-11 C24r2 accepted, merged: Gate fail; HW passing 1/0 vs 0/0 (seed floor 1); count model 7/8 HW (was 1/8), in-band 0.92 (was 0.64, floor 0.02); failing pairs 31->21 (floor 2); acf_25bp fails 1-2 (was 7). Repair A (unwire dedup) fixed B too: _dedup redraw raised Fano. Left: DNase acf all scales + gc_slope; control long-range acf/pearson too low; gc_slope, map_slope; effects depth/mapq/readlen. Dedup effect failing is honest (not simulated), no QC change. 10.8 CPU-h. C24r3 spawned.
- 2026-12-11 C24r3 accepted, merged: Gate fail; HW passing 3/3 (was 1/0; floor 0); failing pairs 14/10 (was 20/22; floor 2-4); count model 0.92. Repair: gc_resid (Average already carries GC slope; DNase 4.32+2.90 double count). DNase acf passes all scales. Left: map_slope PE100 vs SE-only real reference (~0.22); control long-range acf (needs libvar); covariate effects depth/mapq/readlen fail. 10.8 CPU-h, jobs 513468-70. D33: round 4 repairs covariate effects + control-only libvar test arm. C24r4 spawned.
- 2026-12-11 C24r4 accepted, merged: Gate fail; HW 4/2 (r3 3/3; floor 2); failing pairs 9/17 (floor 8); readlen fixed by crop arms (fails 4-5/68 from 30-51); depth fails only on PE views (real depth ref SE-only); control libvar test arm fixes control acf. 18.1 CPU-h, jobs 513472,513474-76,513487. D34 (control libvar default, 3 seeds), D35 (untestable PE effects). Next: C24r5 + C13t parallel.
- 2026-12-11 C13t accepted, merged: effects scored only in strata with >= 15 real pairs (D35); Calibration calibrated (1.000, 11/11 strata; per-pair 0.889); round-4 rescored: depth passes all 3 sets, nodedup fails 32-37, mapq0 2-4, readlen 1-3; coverage 171/384; DNase strata not testable (13<15). Job 513514, 6.0 CPU-h. Foreman copied v2 effects_ref.json to tools/t412/fits (<20 lines rule).
- 2026-12-11 C24r5 accepted, merged: Gate fail 3 seeds; HW 3/2/4 (r4 4/2/3, spread 2); pairs 11/12/8 (mean 10.3 vs 12.7, spread 4). ATAC fragment pairing fixed (depth fails 25->5-12 of 34); view.snr_sd 1.0->0.213 measured fixed DNase w1_1kb, DNase top1_share now too low. 16.8 CPU-h, jobs 513510-13,513515. STOP RULE HIT: rounds 4 and 5 did not raise HW passing -> report to PI (via foreman overnight). Found: gate = all 8 HW pass, calibration is per assay 0.892 -> real set passes all 8 only ~0.40 (0.892^8); several remaining fails are tiny (0.02-0.03 real widths) but significant with 36 syn vs ~13 real tracks. C24r6 spawned (control libvar size, DNase enrichment).
- 2026-12-11 C24r6 blocked: gate uncalibrated because merged effects_ref v2 (C13t) stores 'too lax' (1.0 > band 0.97); foreman error at C13t review (accepted on D30 target, missed band A1). Foreman reverted qc2_effects.py, its test and fits/effects_ref.json to 669d4844 (v1, calibrated 0.917); D35 suspended; C13t results kept as evidence. Round-6 builder resumed to rescore v6_r6* with v1 and finish.
- 2026-12-11 C24r6 accepted, merged: Gate fail 3 seeds; HW 3/2/3 (r5 3/2/4); pairs 17/18/14 (r5 11/12/8; spread 4). H3K4me1 fitted field fixed pearson+top1 3/3 seeds; DNase fitted field fixed top1 but broke acf and 1 kb pearson (+7-8 pairs); DNase enrichment k 1.065 measured, not raised; control fit already per assay. 19.5 CPU-h, jobs 513526-29, 513533-35. Proposed round-7 default (not started, HOLD): drop the DNase field, keep the H3K4me1 field. HOLD until PI rules on gate bar.
- 2026-12-11 PI D36 (via foreman): gate = at most 2 of 8 HW fail + real-vs-real effect floor fixed before scoring; then training test on pilot chromosomes. C13f spawned.
- 2026-12-11 C13f accepted (594a7f36, 89cef86b, c855e11e; job 513583): q0.95 floor; real 8-assay 0.990; power 0.625; r4-6 assay bar 9/9, gate fail 9/9 on effects. Hook = session-isolation guard; builders work in the session worktree. PI D37, D38; agent D39. Spawned C13g, C25, C24r7 in parallel (disjoint files, same worktree, commit by path).
- 2026-12-11 C13g accepted (q 0.00, D40). C24r7 accepted (30b18394): HW fail 4/6/3, pairs 9/13/6 (r6 17/18/14). C24r8 spawned.
