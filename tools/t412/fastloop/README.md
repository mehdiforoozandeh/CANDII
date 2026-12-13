# t412 fast loop (Solar, one RTX 2080 Ti)

One command takes a tables directory and returns the validation scores of a miniCANDI trained on
it, on chr1, chr8 and chr21 only. The tables may mix original, augmented and synthetic rows.

## The command

```bash
sbatch /project/compbio-lab/mfa76/t412/code/tools/t412/fastloop_job.sh <tables dir> <arm name> <seed>
# per-arm mean and seed range (max - min) over seeds:
/project/compbio-lab/mfa76/envs/t412/bin/python /project/compbio-lab/mfa76/t412/code/tools/t412/fastloop/run.py table
```

Outputs: `/project/compbio-lab/mfa76/t412/fastloop/runs/<arm>/seed<k>/` (`run/` checkpoint,
`headline/scores.json`, `score.json`) and one row per run in `.../fastloop/runs.tsv`.
Four jobs fill the node (one GPU, 10 CPUs, 48 GB each).

One-time setup, after the data is on Solar (a CPU job is enough):

```bash
R=/project/compbio-lab/mfa76/t412/data
python tools/t412/fastloop/prep.py eval --tables $R/tables/eic_v1_3_2_c3 \
    --evalset $R/eval/eic_v1_3_1_c3/evalset_sparse.json --out $R/eval/fastloop \
    --holdout-file tools/t412/pefold_holdout.txt
```

The holdout is the PI paired-end hold-out fold (2026-12-08; 15 experiments, tools/t412/pefold_holdout.txt);
eic_v1_3_2_c3 is eic_v1_3_1_c3 with the fold rows set to in_eic = val. It writes the holdout, the arm F covariates, the 3-chromosome evalset for the
project scorer, the oracle floor of that evalset, and the Average of the real training rows.

## What one run does (`run.py`)

1. **Filter.** The tables lose the shifted-setup holdout experiments and the dropped control
   experiments (`prep.py filter_tables`). Every arm of the ablation loses the same experiments.
2. **Average.** The per-position Average of the filtered tables on the 3 chromosomes
   (`minicandi/dataset.py build_average_h5`), cached by tables sha256.
3. **Train.** `minicandi/train.py train()` on CUDA with `base_config.json` plus `chroms`,
   `windows_seen`, `average_h5` and `genome_dir`. `chroms` is an existing dataset config key
   (`minicandi/dataset.py`, `OnionDataset.__init__`), so no `tools/minicandi` change is needed.
4. **Headline scores** (the project scorer, unchanged code), see below.
5. **Fast scores** (`fast_score.py`): count-level r_mu_obs under arms F, A and B, on the sparse
   validation set and on the shifted-setup holdout.
6. **Row** in `runs.tsv`.

Vocabulary rule. A categorical covariate id is its index in the tables' `covariates.json`
vocabulary. The scorers encode the eval rows with the eval tables' file. So a training tables
directory must keep every eval vocabulary value at its index and append new values at the end.
`run.py` refuses a tables directory that breaks this rule.

## Metrics

### Headline terms (the project's own, one per CANDI axis)

The project scorer `onion_eval/score.py` runs on `evalset_c3.json`: the t406 sparse validation set
(43 targets) with its regions and fit regions cut to the 3 chromosomes. The terms are read with
`onion_eval/select_rule.py seed_from_scores` (select_rule.py:287), composite version 3 (the
default, select_rule.py:241), with the oracle floor of `prep.py eval`. These are the
`imputation_raw`, `correction_v3_raw` and `uncertainty_raw` columns of `select_rule.py arm-summary`
(select_rule.py:859), the headline columns of the t392 and t370 reports.

| axis | runs.tsv column | computed by |
|---|---|---|
| imputation | `imputation` | specific variance recovered above noise, counts_log1p, macro over scorable assays: `score.py:3385` (`selection.imputation_gap_closed`), `metrics.py:292` `specific_variance_recovered` |
| correction | `correction` | correction gap closed vs depth-only scaling, oracle floor, pairs with no duplicate-keeping side: `oracle_floor.py:485` `seed_terms`, `oracle_floor.py:427` `gap_closed_block`; pair CRPS from `score.py:1151` `_correction_metrics_of` |
| calibration | `calibration` | uncertainty gap closed vs the marginal NB, pooled PIT deviation: `score.py:3660` `_uncertainty`, `metrics.py:475` `uncertainty_gap_closed` |
| composite | `composite_v3` | 0.5 imputation + 0.25 correction + 0.25 calibration, terms clipped to [0, 1]: `select_rule.py:270` |

Departures from a standard scoring (each logged in DECISIONS below):

- Regions: the sparse set's regions and fit regions on chr1, chr8, chr21 only.
- The scorer's tables check compares the run's tables sha256 with the eval tables. Fast-loop runs
  train on filtered or synthetic tables, so `run.py` passes the eval set's sha256. Training mode
  of `OnionDataset` reads only `in_eic = train` rows, so no validation row enters training. The
  run's own sha256 stays in `run.json` and `runs.tsv`.
- The model input Average at scoring is the Average of the real filtered training rows
  (`core_average.h5`), the same for every arm.
- PIT strata (a diagnostic outside the three terms) are dropped, because their mask file is on Fir.

### Fast-loop count metrics (`fast_score.py`)

The fast loop's own metric is count-level **r_mu_obs** = Pearson(predicted NB mean, observed
target counts), per target, over the evalset regions on the 3 chromosomes minus the ENCODE
blacklist (the rule of `eic_score.load_blacklist_bins`). The fair p-value conversion (predicted
control, class-median fragment length) and gwcorr are out of the fast loop's scope.

Arms change only the target's output covariates `c_out[:, t]`; inputs never change.

| arm | target covariates |
|---|---|
| F (fair, primary) | the class's training-typical setup (`typical_setup.json`): median of run_type_pe, read_length, dedup_on, mapq_threshold and mode of pipeline, pipeline_version, lab, platform over the pooled base training rows of the class; log2 depth = log2(50e6); antibody = mode over training rows of the same assay; donor = mode over training rows of the same cell |
| A (diagnostic) | the target's own covariates |
| B (diagnostic) | the blind setup of the class (BLIND_SETUP copied from t406 `cf_predict.py`) |

Eval sets: `val` = the sparse validation targets; `holdout` = the shifted-setup holdout (below).
Per eval set: median r_mu_obs per arm with a bootstrap 95 % interval over targets (10,000
resamples, seed 0), paired medians A - B, F - B and F - A, median NB NLL, and the per-position
Average baseline r (`r_avg_obs`).

Reference (`prior_ref.py`, Fir): r_mu_obs of the full genome-wide baseline (t401
rcp_combo_w2x_unet_ext seed 0, eic_v1_3 tables, its t406 S1 sparse prediction, arm A) on the same
bins.

## Shifted-setup holdout and controls (`prep.py`)

Holdout rule: narrow_histone training base rows that are paired-ended 100 bp or from lab
"Michael Snyder, Stanford". The holdout is the set of their experiments; all rows of those
experiments (units and augmented views) leave every training tables directory. On eic_v1_3_1
(Fir measurements.tsv, read 2026-12-08) the rule finds one experiment, ENCSR987PNT (C38 H3K27ac,
Snyder lab, PE 100 bp; base units br1, br2, pooled). The scored holdout target is its pooled base
row. All 4 ATAC-seq training experiments are Snyder-lab too; they stay in training (a first rule
that took every Snyder row removed ATAC-seq entirely). The C38 Snyder control also stays.

The holdout is a single-experiment check, not a distribution. Its interval is a bin-block
bootstrap: the 35 evalset regions resampled with replacement, 10,000 times
(`fast_score.block_boot_r`), reported as `r_mu_obs_<arm>_block_ci` and as `holdout_r_F_lo`,
`holdout_r_F_hi` in `runs.tsv`.

Controls: a control experiment stays only when a non-control row cites it and all its rows have a
cell (PI, 2026-12-08). The data subset already applies this rule; `prep.py` applies it again.

## Measured so far

- Environment: `/project/compbio-lab/mfa76/envs/t412` (Miniforge, Python 3.11, torch 2.6.0+cu124,
  numpy 1.26.4, h5py 3.12.1, scipy 1.15.1, einops 0.8.1, einx 0.3.0, loguru 0.7.3, pandas 2.2.3,
  x-transformers 2.11.23 as in the Fir requirements). CUDA works on the 2080 Ti (driver 580.95.05).
- GPU smoke on synthetic tables (Solar job 512248, `cruxvault/results/t412/fastloop/`):
  8,000 windows trained in 67 s (about 120 windows/s; peak GPU memory 448 MB), headline scorer
  56 s, fast scorer 4 s, whole run 140 s. The synthetic tables have 5 assays, so data loading is
  lighter than on the real tables; the real-data rate is not measured yet.
- Reference (`prior_ref.tsv`): the full genome-wide baseline's median r_mu_obs on the fast-loop
  bins is 0.6726 [0.6420, 0.7344] over 43 targets (Fir job 9297074).

## Decisions (for DECISIONS.md)

| decision | options | reason |
|---|---|---|
| Windows budget: default 160,000 (the baseline's budget), to be cut after the first real run if train exceeds about 30 min | 160k; a cut budget chosen now | the real-data throughput cannot be measured before the data is on Solar; GPU compute alone ran at about 120 windows/s, and Fir data loading ran at about 99 windows/s with 8 workers (train.py docstring: 0.081 s per batch of 8), so 160k windows should take about 25-30 min |
| No `heldout_loss` in the fast-loop config | keep it; drop it | it is a diagnostic; without it the stream needs no dense evalset |
| Headline terms from the project scorer with the eval set's tables sha256 standing in for the run's | refuse every non-original arm; bypass with a record | synthetic and filtered tables always differ from the eval tables; train mode of `OnionDataset` never reads `in_eic = val` rows, which is what the check protects |
| Only the headline correction pairs (never trained, not a subset pair) and no replicate pairs in `evalset_c3.json` | all 1,480 pairs; the 102 headline pairs | only the headline pairs enter the correction term; cost |
| Scoring Average input = the Average of the real filtered training rows, for every arm | each run's own Average; one fixed Average | a synthetic run's own Average has synthetic cells; one fixed real input keeps arms comparable |
| Arm F antibody = mode of the same assay; donor = mode of the same cell | the class mode | a class mode gives an H3K4me3 target an H3K27ac antibody; an entrant knew the cell and the assay |
| Arm F typical setup from the pooled base training rows of the class | all base units; pooled only | one row per experiment, so replicates do not weigh twice |
| PIT strata dropped from the 3-chromosome eval set | stage the mask file; drop | strata are diagnostics outside the three terms; the mask file is on Fir |
| Holdout interval = bin-block bootstrap over the 35 regions | none; block bootstrap | the holdout is one experiment |
| Fast-loop bins = the sparse evalset's 35 regions on chr1, chr8, chr21 (573,440 bins), tiled with stride 512 | whole chromosomes (about 17 M bins); the regions | whole chromosomes cost about 30 times more window builds; the regions are the evaluation regions the scorer already uses |

No change to `tools/minicandi` was needed: `chroms` and `genome_dir` are existing dataset config
keys, and `train.py` already runs on CUDA.
