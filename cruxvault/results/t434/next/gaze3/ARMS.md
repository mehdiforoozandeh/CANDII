# Pilot trainings for conjectures 1 to 3 of the third data gaze

Date: 2026-12-25. Branch `exp/t434-gaze3-arms`, cut from `origin/exp/t434-iter-leads`. Cluster: Solar.
Every number in this file is a proxy number: a 1-million-parameter pilot trained on 64,000 windows of chr1, scored on 96 sampled windows of chr21,
45 validation targets, negative-binomial negative log-likelihood (NLL) per 25 bp bin, dataset version `eic_v1_7_acc34of34`. No blind track is read. Lower NLL is better.
The conjectures are in `cruxvault/results/t434/next/gaze3/GAZE3.md` on branch `exp/t434-gaze3`.

## 1. Design (written and pushed before any arm was read)

### 1.1 What was found before the design was fixed

- **The lab is already a covariate.** `tools/minicandi/contract.py` lists 11 metadata columns; `lab_id`, `platform_id`, `donor_id`, `antibody_id`,
  `pipeline_id` and `pipeline_version_id` are categorical, each with its own embedding (`covariates.py`), on the input side and on the output side.
  The tables on Solar give a lab to all 2,816 rows (6 labs), so every validation experiment has one. The plain pilot therefore already has the arm
  that the brief calls "lab covariate". The arm is reversed here: the lab is removed, with the existing switch `covariate_drop_fields`.
  A second removal arm also drops the platform and the donor, because the donor determines the lab and the platform overlaps with it.
- **The DNA encoder is a quarter of the pilot.** The plain model has 993,615 parameters at width 25. Without the DNA encoder and its tower it has 746,763 at the same width.
- Existing switches cover three arms with no code change: `dna: off`, `dna: precomputed` with `dna_embedding_h5`, and `covariate_drop_fields`.

### 1.2 Arms

| arm | change against plain | code |
|---|---|---|
| plain | none. Seeds 0 and 1 are the stored checkpoints `t434_iter/runs/c1_base/seed{0,1}`, scored again with this scorer; 4 more seeds are trained | none |
| no DNA | `dna: off` at the plain width: the DNA features are zeros in training and in scoring. This carries the same information as a sequence of N; it also removes the DNA encoder's parameters (747 k against 994 k) | config only |
| sequence tracks | the DNA encoder is replaced by 4 channels per 25 bp bin: GC fraction, CpG observed/expected over 200 bp, CpG-island flag, 36-mer mappability; a linear map feeds them where the DNA features went (991 k parameters) | `dna_embedding_norm: false` (new, default on): skips the LayerNorm across the 4 channels. 7 lines in `components.py` |
| lab removed | `covariate_drop_fields: ["lab_id"]` on both sides | config only |
| lab, platform and donor removed | `covariate_drop_fields: ["lab_id", "platform_id", "donor_id"]` | config only |
| GC-response level in place of the lab | the `lab` column of the tables holds the level of a GC-response scalar of the experiment's control; platform and donor stay | a copy of the tables; no model code |

Definition of the GC-response scalar. For each of the 54 training control experiments: the Pearson correlation, over the 10 kb blocks of chr1 (the training chromosome),
of GC content with arcsinh(control / track mean) minus the mean of that quantity over the other training controls. It is cut into 8 levels of width 0.25.
An experiment gets the level of its own control; a control gets its own level. It is available for a target that is being imputed, because it needs the
target's control and not the target. It is unknown (level 0 of the embedding) for 385 of 2,816 rows: experiments with no control (DNase-seq, ATAC-seq)
and experiments whose control is a validation or blind track. It is therefore used on both the input and the output side, like the lab.
The scalar from the experiment's own track was not built: it is not available for a target that is being imputed.
The dropout to an "unknown" level that the brief asks for was not added: the removal arms already measure the worth of the lab.

### 1.3 Scoring conditions, the same for every checkpoint (`tools/t434/gaze3_arms_score.py`)

1. **Full inputs**: the inputs of the evaluation set.
2. **Thinned inputs**: at most 3 of those inputs. Rule: sort the input ids; if there are more than 3, draw 3 without replacement with
   `numpy.random.default_rng([20261225, crc32(target id)])`. The control track is a candidate like any other input. The draw depends on the target only, so it is the same for every arm and seed.
3. **No same-cell inputs**.
The cross-cell average stays an input in every condition. Windows: the 96 windows of chr21 that `tools/t434/iter_pilot.py` draws (seed 20261222).

### 1.4 Seeds, statistic and bar

- 6 seeds per arm (0 to 5), paired by seed with the plain arm. Order of submission: seeds 0 to 3 of every arm, then seeds 4 and 5 of every arm (estimated 4 hours on 4 GPUs).
  The verdict is read once, at 6 seeds. Reads before that only check that jobs are healthy and that the plain arm reproduces the stored level (1.3647 for seed 0 on 96 windows).
- Statistic, per arm and condition: for each seed, the mean over the 45 targets of NLL(arm) minus NLL(plain); then the mean over seeds.
  Two standard errors are reported: over seeds (standard deviation of the 6 seed means divided by the square root of 6), and over targets
  (the standard error over the 45 targets of the seed-averaged difference). The bar uses the larger of the two.
- **Lead** (arms that add or replace: sequence tracks, GC-response level): the mean difference is below zero by more than twice its standard error
  under thinned inputs, with no loss above twice the standard error under full inputs.
- **Removal arms** (no DNA; lab removed; lab, platform and donor removed): the same statistic. A difference above zero by more than twice its standard error
  under thinned inputs says that the removed input is worth something in this pilot. A difference inside twice the standard error says that this pilot cannot show its worth.
- Sequence tracks are also compared with no DNA (the same statistic, paired by seed): this says if 4 tracks recover what the DNA encoder gives.
- The bar is not loosened after the read. The no-inputs condition is reported and is not part of the bar.

### 1.5 Mechanism check (conjecture 2 of the gaze)

GC tilt of a target = log(observed counts / predicted counts) on valid bins with 1 kb GC above 0.52, minus the same on bins with GC below 0.40.
Reported per arm and condition: the mean tilt of the Ren-lab targets minus the mean tilt of the Bernstein-lab targets (tilts averaged over seeds first),
with its standard error over targets. The gaze predicts a difference near zero for plain, and a positive difference without DNA when inputs are thin or absent.

### 1.6 Decisions

| date | choice | options | reason |
|---|---|---|---|
| 2026-12-25 | the lab arm is a removal arm | add a second lab embedding | the lab is already a covariate on both sides |
| 2026-12-25 | no DNA = `dna: off` at the plain width | N codes through the encoder; refit the width to 1 million parameters | same information as N; the width stays the plain one, so the trunk is the same |
| 2026-12-25 | the GC-response scalar comes from the control, in 8 levels, in the lab column | own-track scalar; a new numeric covariate column | available for an imputed target; the covariate layout is pinned at 11 columns, and a level in the lab column needs no model code |
| 2026-12-25 | the bar uses the larger of the two standard errors | seeds only; targets only | conservative; the sister line found the target error the larger one |
| 2026-12-25 | the control is a candidate in the thinning rule | always keep the control | no information here on which inputs a blind cell has; a neutral rule |

## 2. Results (one read, at 6 seeds per arm; 2026-12-25)

36 score files, 45 targets each. Every number is in `arms_numbers.json` (reader: `tools/t434/gaze3_arms_read.py`). All are proxy numbers.
The plain arm reproduced the stored level: 1.3647 for seed 0 with full inputs. Plain levels over 6 seeds: 1.338 to 1.400 (full), 1.355 to 1.456 (thinned), 1.402 to 1.440 (none).
Inputs per target: 3 to 26 with full inputs (every validation target has at least 3), exactly 3 when thinned, 0 with none.

### 2.1 NLL difference to plain (arm minus plain; negative = the arm is better)

| arm | full inputs: mean (se seeds, se targets) | thinned: mean (se seeds, se targets) | no inputs: mean (se seeds, se targets) | verdict by the bar |
|---|---|---|---|---|
| no DNA | -0.0015 (0.0092, 0.0072) | -0.0092 (0.0162, 0.0146) | +0.0040 (0.0084, 0.0060) | removal shows no cost: this pilot cannot show a worth of the DNA encoder in NLL |
| sequence tracks | +0.0100 (0.0169, 0.0154) | -0.0003 (0.0174, 0.0053) | +0.0139 (0.0125, 0.0137) | no lead |
| lab removed | +0.0013 (0.0100, 0.0066) | +0.0001 (0.0153, 0.0055) | +0.0138 (0.0051, 0.0057) | no cost under the bar's conditions; a cost of 2.4 standard errors with no inputs |
| lab, platform and donor removed | +0.0595 (0.0478, 0.0527) | +0.0154 (0.0188, 0.0089) | +0.0466 (0.0160, 0.0169) | no cost under the bar's conditions (one seed lost 0.29 with full inputs); a cost of 2.8 standard errors with no inputs |
| GC-response level in place of the lab | +0.0061 (0.0084, 0.0079) | +0.0044 (0.0144, 0.0071) | +0.0222 (0.0075, 0.0084) | no lead; worse than plain by 2.7 standard errors with no inputs |
| sequence tracks minus no DNA | +0.0115 (0.0157, 0.0204) | +0.0089 (0.0122, 0.0160) | +0.0099 (0.0127, 0.0163) | no difference |
| GC-response level minus lab removed | +0.0048 (0.0062, 0.0042) | +0.0043 (0.0051, 0.0042) | +0.0084 (0.0044, 0.0048) | no gain over removing the lab |

No arm is a lead. Under thinned inputs the standard error over seeds is 0.014 to 0.019, so 6 seeds resolve about 0.03 to 0.04, not 0.01. One plain seed (seed 2) is an outlier
under thinned inputs (1.4556 against 1.355 to 1.385), and it drives the seed error of every paired difference.

### 2.2 Mechanism check: lab difference in the GC tilt of the residual (Ren minus Bernstein; 23 and 12 targets)

| arm | full inputs | thinned | no inputs | minus plain, paired by seed: thinned | no inputs |
|---|---|---|---|---|---|
| plain | +0.010 | +0.068 | +0.206 | - | - |
| no DNA | +0.105 | +0.236 | +0.392 | +0.168 (0.043) | +0.185 (0.044) |
| sequence tracks | +0.094 | +0.181 | +0.361 | +0.113 (0.017) | +0.154 (0.026) |
| lab removed | +0.026 | +0.138 | +0.344 | +0.070 (0.035) | +0.137 (0.054) |
| lab, platform and donor removed | +0.108 | +0.325 | +0.707 | +0.257 (0.051) | +0.500 (0.061) |
| GC-response level in place of the lab | +0.030 | +0.191 | +0.394 | +0.123 (0.039) | +0.188 (0.046) |

The standard error over targets of each level is 0.16 to 0.18, so no level alone differs from zero. The paired differences to plain have standard errors over seeds of 0.02 to 0.06.
Reading:
1. Conjecture 2 of the gaze holds in direction on 6 trained seeds: a pilot trained with no DNA leaves a larger lab difference in the GC tilt (+0.17 thinned, +0.19 with no inputs; about 4 standard errors over seeds).
2. The lab-related covariates do more of this work than the DNA: without lab, platform and donor the difference is +0.26 and +0.50 above plain.
3. Four sequence-derived tracks do not replace the DNA encoder for this: their lab difference is close to that of no DNA.
4. The control-derived GC-response level does not replace the lab: its lab difference equals or exceeds that of the lab-removed arm.
5. None of this shows in NLL under the bar. The tilt moves counts between GC classes without a change of the total likelihood that this pilot can resolve.

### 2.3 Verdict per conjecture

- Conjecture 1 (give the decoder the lab): the decoder already has it. With no same-cell inputs, removing it costs 0.014 NLL (2.4 standard errors) and removing lab, platform and donor costs 0.047 (2.8). Not a lead under the bar; the design choice is already in the model.
- Conjecture 2 (DNA removes the lab-specific GC response): mechanism confirmed in direction; no NLL effect inside the resolution. The proposal to replace the DNA encoder by 4 tracks is not supported.
- Conjecture 3 (sequence is redundant with same-cell tracks): consistent. Without the DNA encoder (747 k parameters against 994 k) the pilot is not worse in any condition.

### 2.4 Cost

36 jobs on 4 GPUs, 4 h 04 min of wall time from first submission to last finish. One cycle (train 64,000 windows, score 3 conditions) took 23 to 45 minutes, median 25. Job list: `arms_jobs.txt`.
Disk: 0.44 GB under `/project/compbio-lab/mfa76/gaze3/arms`. No job of this line is still running.

### 2.5 Not verified

- The no-inputs condition is outside the bar; its results are 2.4 to 2.8 standard errors on one read, with 3 arms and 3 conditions looked at.
- No DNA also removes a quarter of the parameters; a no-DNA arm refit to 1 million parameters was not run.
- The thinning rule treats the control as an ordinary input; a blind cell's real input set was not checked.
- The new switch `dna_embedding_norm` has no unit test, and `golden.py` was not run. The default path is unchanged by construction.
- The sequence tracks enter at 25 bp only; smoothed scales were not tried.
- One pilot size, one training chromosome; nothing was scored on a board.
