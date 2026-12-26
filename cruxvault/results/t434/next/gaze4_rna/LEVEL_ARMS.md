# Pilot trainings for the enrichment-level covariate (conjecture 2 of the fourth data gaze)

Date: 2026-12-26. Branch `exp/t434-level-covariate`, cut from `origin/exp/t434-gaze3-arms`. Cluster: Solar. Folder `/project/compbio-lab/mfa76/explore/level`.
Every number in this file is a pilot number: a 1-million-parameter model trained on 64,000 windows of chr1, scored with the shared evalkit
(`/project/compbio-lab/mfa76/explore/evalkit`) on 200 fixed regions of chr21, 45 validation targets, dataset version `eic_v1_7_acc34of34`. No blind track is read.
The conjecture is in `cruxvault/results/t434/next/gaze4_rna/conjectures/2-promoter-enrichment-level-is-a-per-experiment-nuisance.md` on branch `exp/t434-gaze4-rna`.

## 1. Design (written and pushed before any arm of part B was read)

### 1.1 What the model already has

- `tools/minicandi/contract.py` lists 11 metadata columns that enter on the input side and on the output side: `log2_depth`, `run_type_pe`, `read_length`, `dedup_on`,
  `mapq_threshold`, and the categorical `pipeline_id`, `pipeline_version_id`, `lab_id`, `platform_id`, `antibody_id`, `donor_id`. None of them is a signal-to-noise measure.
- The code has 7 quality columns (`nsc`, `rsc`, `nrf`, `pbc1`, `pbc2`, `frip`, `frag_len`). They are an input-side option only (`qc_on_input`), never on the output side by design,
  and the option is off in the plain pilot (`qc_on_input: false` in `t434_iter/runs/c1_base/seed0/pilot_config.json`). In the tables, `frip` is empty for the row that was read; `nsc` and `rsc` are filled for ChIP-seq rows.
- Conclusion: no covariate of the plain pilot carries the enrichment level. The antibody and the donor may carry a part of it indirectly. The gaze found that the level correlates with sequencing depth at -0.20 only.

### 1.2 Definition of the level

Level of an experiment = the slope, over the 2,061 protein-coding promoters of chr1 (TSS +-1 kb; chr1 is the training chromosome), of the track's signal arcsinh(count / track mean)
on the cross-cell average of its assay over the training experiments, with the experiment itself left out. `lg` = log(max(slope, 0.05)); `z` = (lg - mean) / SD over the training experiments, clipped to +-3.
This is the definition of the gaze, moved to chr1. A simpler signal-to-noise statistic (for example the normalized strand cross-correlation) was not used: it is missing for accessibility experiments, and the gaze measured its correlation with the level at 0.37 to 0.40 only.
Code: `tools/t434/level_prep.py`. Output: `level.tsv` and `level_prep.json` in the Solar folder.
Measured on chr1: 256 training and 45 validation experiments have a level; mean lg -0.114, SD 0.366. Controls and blind experiments have none.

### 1.3 The fair prediction for a target that is imputed

The predicted level of a validation experiment is the mean lg of the training experiments of its cell type. It reads no data of the target.
On chr1 this prediction correlates with the true level of the 45 validation experiments at r = 0.569 (mean absolute error 0.233 in lg, against 0.281 for "the mean of all training experiments"; 0.64 SD units).
This check reads the validation tracks for analysis; it changes nothing in the prediction. A fitted rule with a second term (the assay's leave-one-out mean) was tried and dropped,
because a leave-one-out group mean is anti-correlated with the left-out value by construction (weight -0.73; r = 0.41 on validation).

### 1.4 Where the level enters

- The level rides in the fractional part of the raw `lab_id` value (id + 0.25 + 0.05 z; fraction 0 = unknown). Every reader of that column rounds, so the lab id is intact, and a model built without the new key reads nothing new.
  With the key `level_covariate`, the covariate embedding gets two more features (z and a "known" flag). This adds 256 parameters (2 inputs x 64 hidden units x 2 embeddings). The layout of 11 columns is not changed.
- Tables: three copies of the pilot's tables with a side file `level_z.tsv` (measurement id, z); `measurements.tsv` is unchanged, because its columns are pinned by the reader. Training rows hold the true z in all three. Validation rows hold the true z (`pt_oracle`), the predicted z (`pt_fair`), or nothing (`pt_unknown`).
- Training: every level arm trains on `pt_oracle` (validation rows are not training targets). Each target's level is hidden with probability 0.3 per window and track (`level_dropout`), so the model also learns the "unknown" state.

### 1.5 Arms and scoring settings

| arm | config change | tables in training |
|---|---|---|
| plain | none; the stored checkpoints `t434_iter/runs/c1_base/seed{0,1}` and `gaze3/arms/runs/plain/seed{2..5}`, kit scores in `evalkit/out/plain_s*.json` and `level/out/plain_s5.json` | the pilot's |
| level on the output side | `level_covariate: "output"`, `level_dropout: 0.3`; the input side reads no level | `pt_oracle` |
| level on both sides | `level_covariate: "both"`, `level_dropout: 0.3`; each input track also carries its own true level (an input track is observed, so its level is known at run time) | `pt_oracle` |

Each level checkpoint is scored three ways with the kit (`--tables`):
1. **oracle**: the target's true level. Analysis only. It reads the target, so it is not allowed for a scored entry. It is an upper bound.
2. **fair**: the level predicted from the cell type's training experiments. This is the setting of the bar.
3. **unknown**: no level for the target.
The input-side levels are the true ones in all three settings (inputs are training experiments).

### 1.6 Seeds, statistic and bar

- Screen: seeds 0 and 1 of each level arm, paired by seed with plain seeds 0 and 1. All trainings on the same GPU type as the plain arm (2080 Ti).
- Statistic, per arm, setting and input condition (full, thinned to 3 inputs): for each seed, the mean over the 45 targets of (arm minus plain); then the mean over seeds.
  Measures: `gwcorr`; ln of `mse`, `mseprom`, `msegene`, `mseenh`, `mse1obs`, `mse1imp`; `gwspear`; `nll`; and the combined rank of the challenge's rule in the field {plain, arm, average-of-training reference} (arm minus plain; negative is better).
- Resolution at 2 seeds per side = the kit's one-against-one resolution (`REFERENCE.md` section 2) divided by the square root of 2:
  `gwcorr` 0.0081 (full), 0.0103 (thinned); ln `mse` 0.089, 0.085; ln `mseprom` 0.113, 0.107. For the combined rank the reader computes the same figure from the pairs of plain seeds. The reader also prints twice the larger of the standard error over seeds and over targets.
- **Lead**: under the fair setting, the arm beats plain by more than the resolution on `gwcorr`, or on a measure of the mse family, or on the combined rank, under full or thinned inputs,
  with no loss beyond the resolution on `gwcorr`, ln `mse`, ln `mseprom` or the combined rank under either input condition. A gain in the mse family counts only if `gwcorr` does not fall (the mse measures reward a low amplitude).
- A lead gets 4 more seeds (6 in all), and the verdict is read again at 6 seeds with the resolution divided by the square root of 6.
- Also reported: oracle minus fair (the value of a better level prediction), fair minus unknown, and the promoter measure by itself because the conjecture is about promoters.
- The bar is not loosened after the read.

### 1.7 Decisions

| date | choice | options | reason |
|---|---|---|---|
| 2026-12-26 | level = slope on the cross-cell average at chr1 promoters | strand cross-correlation; fraction of reads in peaks | the gaze's definition; defined for every assay; training chromosome only |
| 2026-12-26 | a numeric feature carried in the fraction of the lab column | a twelfth column; 8 levels in place of the lab | the column layout is pinned at 11; replacing the lab confounds the arm with lab removal; a numeric feature keeps the order of the levels |
| 2026-12-26 | fair prediction = plain mean of the cell type's training experiments | fitted rule | the fitted rule had a leave-one-out artifact |
| 2026-12-26 | level dropout 0.3 | 0; 0.5 | the fair setting and the unknown setting both need a model that has seen missing levels; one value, not tuned |
| 2026-12-26 | plain arm = stored checkpoints | retrain plain with this code tree | the default path of the code is unchanged (a model without the key ignores the fraction; checked on the embedding) |

## 2. Part A and part B results

To be filled after the reads.
