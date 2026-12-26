# Evalkit: one ruler for miniCANDI pilot models on the EIC validation set (Solar)

Home on Solar: `/project/compbio-lab/mfa76/explore/evalkit` (call it `$KIT`). Source in the repo: `tools/t434/evalkit/`, branch `exp/t434-evalkit`.
Every number of this kit is a pilot number. It is not a board number. Exploration only. No blind file is read.

## 1. What the ranking is

- **In the repo**, "EIC ranking on the validation set" is the validation board of `tools/eic_entry/score_entry.py` (`--board validation`): the predicted counts go through the count-to-signal route, the signal is scored genome-wide against the organizers' 45 validation bigWigs with the challenge's measures, and the entry is placed among the 10 round-1 entries of the paper's Additional file 6 (MOESM6) over 10 bootstrap chromosome groups. `msevar` is reported and not ranked there.
- **On Solar** that board cannot be rebuilt. MOESM6 is not on Solar, and no entrant prediction for a validation track is on Solar (the entrant folders in `/project/compbio-lab/EIC` are blind predictions, and this kit never opens them). `benchmark.csv` there holds blind-track scores; the kit does not use it.
- **This kit** ranks a pilot run against (1) the references that can be computed on Solar and (2) the other runs you give it. The rank is on 200 fixed regions of chr21, so it is not a position on the challenge board.
- The rank rule is the challenge's (`eic_score.combined_ranks`): per target, each of the 8 measures ranks the entries; the combined rank is the rank of the sum of log(rank / (entries + 1)). The position is the order of the mean combined rank over targets. The challenge's squashed score, min(0.5, combined rank / (entries + 1)), is also printed; with fewer than about 10 entries it saturates, so the position does not use it.
- References on Solar: (a) "average of training (signal)", the round-1 Average baseline: per assay, the per-bin mean of the challenge's training bigWigs (`/project/compbio-lab/EIC/training_data`). (b) "observed counts through the transform", not ranked because it reads the target.

## 2. What is scored

- Targets: the 45 validation targets of the evaluation set of dataset version `eic_v1_7_acc34of34` (regime leave-one-assay-out). The target's own track reads as zeros while inputs are built.
- Bins: 200 regions of 2,048 bins (25 bp) of chr21, drawn once with seed 20261222 (the regions of `iter_pilot.py --region-bins 2048 --windows 200`), stored in `$KIT/cache/regions.json`. Masked: 8 bins at both ends of each region, and blacklisted bins. `--whole-chrom` scores every region of chr21 (4.6 times the bins).
- Conditions: `full` (the inputs of the evaluation set) and `thin3` (at most 3 of them: sorted input ids; if more than 3, a draw of 3 with `numpy.random.default_rng([20261225, crc32(target id)])`; the rule of `tools/t434/gaze3_arms_score.py`, copied exactly). The cross-cell average, DNA and covariates stay as the run's config says.
- Signal measures (the challenge's names, formulas of `tools/onion_eval/eic_score.py::score_reference`; checked equal to it to 1e-9 on synthetic data): `mse`, `gwcorr`, `gwspear`, `mseprom`, `msegene`, `mseenh`, `mse1obs`, `mse1imp`. Also `nmse` = mse / variance of the truth (not ranked). `msevar` is not computed.
- Signal transform: the dataset holds extension counts (a count is the MACS2 pileup of the bin). The predicted mean count goes through the validation board's own call (`tools/t399/score_ext.py::convert_ext`): `signal_from_counts.signal_track` on mean + 1e-6, mode `plug_in`, counting `extended`, DNase-seq by `macs2_no_control`, with the target's recorded depth, the extension sizes of `ext.tsv`, and the target's observed control. The output is -log10 p. The truth is the organizers' validation bigWig, binned to 25 bp by `eic_score.bin_bigwig`.
- Limits of the transform: (a) the truth comes from the 2019 processing and the counts from our reprocessing, so even the observed counts do not reach zero error; the reference "CEILING observed counts through the transform" measures that gap. (b) For ATAC-seq and DNase-seq targets (3 of 45) the 10 kb background window reads the predicted mean and is cut at region ends; for ChIP-seq the control is read 400 bins past each region end, so its windows are whole. (c) `plug_in` ignores the spread of the distribution (`--mode expectation` uses n). (d) "gw" measures are over the scored regions of chr21, not the genome. (e) The board's depth cap is not applied, and no rule is fitted on the scored experiments.
- Count measures: `nll` (negative-binomial negative log-likelihood per bin), `crps`, `crps_oracle_scaled`, `scale_error` = crps - crps_oracle_scaled, against the target's observed counts on all region bins. The oracle is the repo's (`candi.bench.distributional.oracle_scale`: one multiplicative factor on the mean per target, the same two grids); its search reads 5,000 seeded bins on the coarse grid and 20,000 on the fine steps (the repo reads 20,000 for both), both reported values read every bin, and no rescale is kept when the search does not beat it, so `scale_error` is never negative. Quote `crps` only with its split.

## 3. Commands

```bash
KIT=/project/compbio-lab/mfa76/explore/evalkit
# score one run (GPU job; rerun-safe; --requeue is set). On the shared preemptible partition:
sbatch -p cs-gpu-research -J ek_<name> -o $KIT/logs/%x-%j.out $KIT/score.sh <run dir> <out json> --name <name>
# on a lab GPU: add --gres=gpu:2080_ti:1 and drop -p.  Inside an allocation: bash $KIT/score.sh <run dir> <out json>
# a variant with its own code tree and model class:
sbatch -p cs-gpu-research -J ek_<name> -o $KIT/logs/%x-%j.out $KIT/score.sh <run dir> <out json> --code <code tree> --adapter <module>:<function>
# rank runs against each other and the references (login node; numpy and scipy only):
/project/compbio-lab/mfa76/envs/t412/bin/python $KIT/rank.py <a.json> <b.json> ... [--cond full|thin3|both] [--out table.md]
# resolution table from seeds of one model:
/project/compbio-lab/mfa76/envs/t412/bin/python $KIT/resolution.py --plain <s0.json> <s1.json> ...
```
Options of `score.sh`: `--code TREE` (default `$KIT/code`), `--name`, `--adapter`, `--conds full,thin3`, `--whole-chrom`, `--mode plug_in|expectation`, `--batch 32`, `--no-crps`, `--workers 7` (window builders), `--crps-workers 3`. The job asks 12 CPUs, 40 GB, 1 GPU of any type, 2 h. On a lab GPU (6 CPUs) add `--cpus-per-task=6` to sbatch and `--workers 3 --crps-workers 2` to the options.
Scores of the plain model and the references: `$KIT/out/`, `$KIT/refs/`, table in `$KIT/REFERENCE.md`.

## 4. The interface a variant must implement (10 lines)

1. Default: `<run dir>/ckpt.pt` holds `config` (dict) and `state_dict`, and `minicandi.registry.build_model(config)` in the code tree builds the model. Nothing else is needed.
2. Otherwise give `--adapter module:function`; the module is imported from the code tree (`--code`) or from `$KIT`.
3. `function(run_dir, device)` returns `(predict, config)`.
4. `config` is the dataset config (`context_bins`, `average_input`, `control_input`, `dna`, ...); `context_bins` must divide 2,048.
5. `predict(batch)` receives one minicandi contract batch on the device (`x_counts`, `x_avail`, `c_in`, `c_out`, `y_avail`, ...; the target track is requested through `y_avail` and `c_out`).
6. It returns a dict with `mu`: float tensor [B, L, A], the mean count per 25 bp bin of every assay at the requested output covariates (the kit reads the target's column).
7. Optional `n` [B, L, A]: the negative-binomial size. With `n` the kit writes `nll`, `crps`, `crps_oracle_scaled`, `scale_error`.
8. Optional `samples` [S, B, L, A]: count draws (diffusion). With `samples` and no `n` the kit writes the three crps keys from the draws and no `nll`; with no `mu` the mean of the draws is the mean.
9. With `mu` only (for example a JEPA variant with a mean head) the kit writes the 8 signal measures and the rank; the count measures are empty.
10. No calibration fitted on a scored experiment may be inside `predict`. Examples: `$KIT/adapters_example.py` (`mean_only`, `nb_samples`).

## 5. Files

`ek_lib.py` regions, masks, measures, thinning rule. `score.py`, `score.sh` the scorer. `prep.py`, `prep.sh` the cache and the references. `rank.py` the rank table. `resolution.py` the resolution table. `make_reference.sh` rebuilds `REFERENCE.md`. `adapters_example.py` two example adapters. `cache/` truth, averages, annotation, regions. `refs/` reference entries. `code/` a copy of `src/` and `tools/` of the branch.
A score file records the sha256 of `ek_lib.py`, `score.py` and `signal_from_counts.py`; `rank.py` warns when two files differ in them or in their bins.

## 6. Reading a difference

Compare an arm with the plain model by seed pairs, per target, and read the difference against the paired standard error over the 45 targets (`resolution.py`; `REFERENCE.md` section 2 holds the figures of the plain model). One checkpoint against one checkpoint resolves about 0.012 in `gwcorr`, 13% to 18% in the mse measures, 0.024 in `gwspear` and 0.054 in `nll`. The models must not have seen chr21 in training.

## 7. Decisions (2026-12-25)

| choice | options | reason |
|---|---|---|
| The ruler is 200 seeded regions of 2,048 bins of chr21; whole chr21 is an option. | whole chr21 by default | 3.5 to 6 minutes per run against an estimated 17 (4.6 times the bins; `--whole-chrom` was not run); the paired error comes from the targets, not from the bins (iteration line, R1). |
| Signal conversion = the validation board's call for extension counts (`convert_ext`), mode `plug_in`. | `signal_from_nb` with the overlap rule; mode `expectation` | The dataset holds extension counts; 33 of 45 targets have no fragment length for the overlap rule. `plug_in` needs only a mean, so a variant with no size is scored the same way. |
| `msevar` is not computed. | weights from the validation truth | The repo's board reports it and does not rank it. |
| Blacklisted bins are masked in place. | delete them and shift the annotation, as the challenge's code | 26 bins of chr21; region scoring cannot shift a genome-wide index. |
| Position by mean combined rank. | the challenge's squashed score | The squashed score saturates in a field of fewer than about 10 entries. |
| The oracle's search reads 5,000 and 20,000 seeded bins and keeps no rescale when it does not win. | the repo's `oracle_scale` unchanged | It was the slowest step (21 s of 33 s per target and condition). |
| Count measures run in 3 worker processes and windows are built in 7 loader workers; a job asks 12 CPUs. | 6 CPUs | Window building and CRPS were the two slowest steps. |
| The mse measures are read as ln per target in the resolution table. | raw means | Raw mse spans three orders of magnitude over targets. |
