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

## 2. Part A: the sister line's 36 checkpoints on the challenge measures (2026-12-26)

31 new kit scores plus the 5 plain scores of the kit; 6 arms x 6 seeds, paired by seed with plain. Numbers: `level/parta_numbers.json` (reader `tools/t434/level_read.py`). Score files: `solar:/project/compbio-lab/mfa76/explore/level/out/`.
Each cell: arm minus plain, mean over 6 seeds (twice the larger of the standard error over seeds and over targets). The mse measures are ln, so +0.07 is 7% worse. A star marks a difference beyond the kit's resolution at 6 seeds
(full: `gwcorr` 0.0045, ln `mse` 0.050, ln `mseprom` 0.062, combined rank 0.15; thinned: 0.0056, 0.048, 0.059, 0.15). Combined rank: field of plain, arm and the average-of-training reference; positive is worse.

| arm | inputs | gwcorr | ln mse | ln mseprom | combined rank |
|---|---|---|---|---|---|
| no DNA | full | +0.0007 (0.0076) | -0.019 (0.105) | +0.002 (0.134) | -0.11 (0.22) |
| no DNA | thinned | -0.0010 (0.0056) | -0.019 (0.094) | +0.003 (0.104) | -0.07 (0.21) |
| 4 sequence tracks | full | -0.0019 (0.0095) | +0.035 (0.095) | +0.038 (0.118) | +0.02 (0.18) |
| 4 sequence tracks | thinned | -0.0043 (0.0068) | +0.040 (0.070) | +0.057 (0.084) | +0.06 (0.15) |
| lab removed | full | -0.0004 (0.0039) | +0.068 (0.059)* | +0.086 (0.065)* | +0.14 (0.23) |
| lab removed | thinned | -0.0016 (0.0047) | +0.067 (0.057)* | +0.081 (0.056)* | +0.11 (0.20) |
| lab, platform and donor removed | full | -0.0088 (0.0074)* | +0.197 (0.099)* | +0.273 (0.114)* | +0.48 (0.21)* |
| lab, platform and donor removed | thinned | -0.0138 (0.0082)* | +0.164 (0.097)* | +0.206 (0.114)* | +0.51 (0.23)* |
| GC-response level in place of the lab | full | +0.0000 (0.0052) | +0.078 (0.044)* | +0.081 (0.052)* | +0.16 (0.17)* |
| GC-response level in place of the lab | thinned | -0.0007 (0.0056) | +0.072 (0.048)* | +0.075 (0.052)* | +0.13 (0.17) |

Reading:
1. **The DNA encoder is free on the challenge measures in this pilot.** Without it (747 k against 994 k parameters) `gwcorr`, the mse family and the combined rank are inside the resolution under both input conditions.
   The seeds spread widely (ln `mse` per seed from -0.16 to +0.21 under full inputs), so the observed error bar is about 10% in mse and 0.008 in `gwcorr`; a cost below that is not excluded. One measure is outside the kit's resolution: `gwspear` -0.012 (0.015) under full inputs.
2. Four sequence tracks do not beat "no DNA" (sequence tracks minus no DNA: ln `mse` +0.054 (0.108) full, +0.059 (0.084) thinned; `level/parta_seq_minus_nodna.json`).
3. **The lab covariate is worth 7% to 9% in the mse family**, with `gwcorr` unchanged. NLL could not show this. Removing lab, platform and donor costs 16% to 27% in mse and 0.009 to 0.014 in `gwcorr`. The GC-response level does not replace the lab (+7% to +8%, the same as removing the lab).

## 3. Part B: the enrichment-level covariate (one read at 2 seeds; 2026-12-26)

4 trainings (2 arms x seeds 0 and 1, 8,000 steps each, about 17 minutes on a 2080 Ti) and 12 kit scores. Numbers: `level/partb_numbers.json`; jobs: `level/JOBS.txt`.
Each cell: arm minus plain (stored plain seeds 0 and 1), mean over 2 seeds (twice the larger standard error). Resolution at 2 seeds, from the reader: full `gwcorr` 0.0079, ln `mse` 0.086, ln `mseprom` 0.107, combined rank 0.26; thinned 0.0097, 0.083, 0.102, 0.27. A star marks a difference beyond it.

| arm | level of the target | inputs | gwcorr | ln mse | ln mseprom | combined rank |
|---|---|---|---|---|---|---|
| output side | fair (the bar) | full | -0.0014 (0.0069) | +0.035 (0.062) | +0.076 (0.073) | -0.07 (0.26) |
| output side | fair (the bar) | thinned | -0.0005 (0.0072) | +0.011 (0.053) | +0.033 (0.066) | -0.05 (0.27) |
| output side | oracle (analysis only) | full | +0.0001 (0.0069) | +0.012 (0.064) | +0.047 (0.065) | -0.11 (0.25) |
| output side | oracle (analysis only) | thinned | +0.0020 (0.0072) | -0.009 (0.050) | +0.005 (0.061) | -0.09 (0.27) |
| output side | unknown | full | -0.0021 (0.0069) | +0.056 (0.074) | +0.107 (0.076)* | +0.02 (0.25) |
| output side | unknown | thinned | -0.0015 (0.0072) | +0.028 (0.052) | +0.053 (0.064) | +0.03 (0.26) |
| both sides | fair (the bar) | full | -0.0087 (0.0071)* | +0.061 (0.093) | +0.110 (0.097)* | +0.10 (0.26) |
| both sides | fair (the bar) | thinned | -0.0039 (0.0080) | +0.029 (0.129) | +0.039 (0.143) | +0.09 (0.37) |
| both sides | oracle (analysis only) | full | -0.0075 (0.0071) | +0.037 (0.109) | +0.077 (0.117) | -0.04 (0.27) |
| both sides | oracle (analysis only) | thinned | -0.0014 (0.0081) | +0.009 (0.139) | +0.011 (0.157) | -0.11 (0.23) |
| both sides | unknown | full | -0.0092 (0.0073)* | +0.081 (0.097) | +0.139 (0.093)* | +0.14 (0.25) |
| both sides | unknown | thinned | -0.0048 (0.0081) | +0.045 (0.135) | +0.057 (0.146) | +0.04 (0.26) |

Inside one checkpoint (the same weights, another level for the target; `level/partb_*_minus_*.json`), output-side arm, mean over 2 seeds (twice the standard error):

| comparison | inputs | gwcorr | ln mse | ln mseprom |
|---|---|---|---|---|
| oracle minus fair | full | +0.0015 (0.0010) | -0.023 (0.021) | -0.030 (0.025) |
| oracle minus fair | thinned | +0.0025 (0.0021) | -0.020 (0.020) | -0.027 (0.023) |
| fair minus unknown | full | +0.0008 (0.0010) | -0.021 (0.023) | -0.031 (0.027) |
| fair minus unknown | thinned | +0.0010 (0.0011) | -0.017 (0.023) | -0.020 (0.026) |

The both-sides arm gives the same within-checkpoint figures (oracle minus fair: ln `mseprom` -0.033 full, -0.028 thinned).

### Verdict

- **No lead.** Under the fair setting no arm beats plain beyond the resolution on any measure under either input condition. The output-side arm is inside the resolution everywhere, with a sign that is worse than plain in the mse family (+1% to +8%).
  The both-sides arm loses beyond the resolution under full inputs (`gwcorr` -0.0087, ln `mseprom` +0.110). No arm goes to 6 seeds.
- The model does read the level. Inside a checkpoint, the fair level is 2% to 3% better in the mse family than no level, and the oracle level is a further 2% to 3% better, with `gwcorr` slightly up. Both steps are at about twice their standard error.
- The value of a perfect level prediction over the fair one is therefore about 3% of promoter mse in this pilot. It is far below the 47% to 52% that the oracle rescale of the gaze suggested. The reason is not shown by this test.
  Two candidates: (a) the kit's promoter measure is on the -log10 p signal after the count-to-signal transform, and the gaze's measure was on arcsinh promoter means; (b) one scalar per experiment at the covariate embedding moves the output less than an explicit offset and slope would.
- Conjecture 2 of the gaze is not supported as a model change in this form. The level as an input-side covariate is harmful in this pilot.

### Cost and state

Solar folder `/project/compbio-lab/mfa76/explore/level`: 75 MB. 4 training jobs, 31 scoring tasks, 2 preparation jobs. No job of this line is still running.

### Not verified

- 2 seeds per arm; the bar was "beyond the resolution", so a gain below 8% in mse or 0.008 in `gwcorr` is not excluded.
- One dropout value (0.3), one encoding (a scalar and a flag into the covariate embedding), one level definition. A direct output offset and slope was not tried.
- The plain arm was not retrained with this code tree; the default path was checked on the embedding only (`golden.py` was not run, and the new keys have no unit test in `tests/`).
- Three of the four trainings ran through the shared partition but were placed on the nodes `cs-venus-03` and `cs-venus-02`; all four used a 2080 Ti, the GPU type of the plain arm.
- The within-checkpoint differences were not a written prediction.
- Part A reads the sister line's checkpoints; the no-DNA arm also has a quarter fewer parameters, and a no-DNA arm refit to 1 million parameters was not run.
