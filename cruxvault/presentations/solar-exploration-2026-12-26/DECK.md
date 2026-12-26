# A day of parallel exploration on miniCANDI (markdown mirror of the deck)

This file is written by `build_deck.py` from `deck_src.html` and the record files; do not edit it by hand. The deck is `index.html` in this folder (26 slides). Open it from disk. It is not published as an artifact. Rebuild with `python build_deck.py`; check with `crux deck --verify index.html --strict` and `crux deck --lint index.html`. Every number is read from a record file in the results folder of the session; `numbers_trace.tsv` gives the file and line of each. All numbers are Solar exploration numbers on chr21 validation targets. They are not board positions. A bracket after a difference is one standard error. A value after ± is twice the larger standard error, as its record wrote it. ==All prose in this mirror and on the slides was drafted by the agent, not by the PI.==

## Decisions made while drafting

1. **Arc.** The paper arc was used: motivation, method, results, discussion. One results slide covers one line of work, or one test stage of it.
2. **Numbers.** No `deck_numbers.json` was written. The build reads each number from its record by a pattern that must match exactly once, or from a JSON key.
3. **Standard error shown.** Where a record gives two standard errors (over targets and over seeds), the deck shows the larger one.
4. **Scoreboard readings.** Each line of work has one of four readings: null, marginal, knowledge gained, or pilot lead that failed at the full recipe. The reading follows the verdict in the record of that line.
5. **Cost.** The cost slide shows only GPU-hours that a record states. The other lines recorded jobs or hours of wall time.
6. **Not published.** The deck is a local file. Publishing is the PI's decision.

## 1. miniCANDI · exploration on the Solar cluster · lab report

**A day of parallel exploration: 13 lines of work, and no change that beat the plain model at the full recipe**

This deck reports every line that the session tried, with its numbers, and says for each line whether it is a lead, a null result, or knowledge that changes a later decision.

Speaker notes: All numbers are exploration numbers on validation targets of one chromosome. They are not positions on a leaderboard. The build reads each number from the record file of its line of work.

## 2. Motivation: why the session ran

**The two main clusters were not reachable, so the Solar cluster ran cheap tests of open ideas**

- Changes to the objective: Self-conditioning and iterative imputation. A diffusion variant. A JEPA variant. Regularization of the latent. Terms in the loss. The masking protocol.

- Changes to the inputs: The DNA encoder. Reverse-complement augmentation. The lab covariate. A covariate for the enrichment level of an experiment.

- Looks at the data: Two gazes. A gaze is a fast statistical survey of a dataset that returns conjectures. One gaze used sequence and annotations. One gaze used RNA-seq.

miniCANDI is the small proxy of CANDI. It predicts read counts per 25 bp bin with a negative binomial distribution (a count distribution with its own variance parameter).

Speaker notes: Each card is one family of ideas. Every idea ran first on a small pilot model, because one pilot training takes minutes. The question for each idea was the same: does it beat the plain model by more than the measurement can resolve?

## 3. Motivation: the question

Which of these ideas is a lead? A lead beats the plain model by more than twice its standard error, at equal compute, and it still does so at the full training recipe.

- The yardstick is the plain model with twice the training windows. It gains +0.0140 in genome-wide Pearson correlation.

- The resolution of the scoring kit is 0.0115 for one training against one. Resolution is twice the paired standard error between two trainings that differ only by seed.

Speaker notes: The bar was written before each run. A gain smaller than the resolution is not a result. A gain on the pilot is a reason to test at the full recipe, and it is not yet a reason to change the recipe.

## 4. Method: two test stages

**Every idea ran on a fast pilot first; only a pilot lead went to the full recipe**

- Stage one: the pilot: A model of 993,615 parameters. Training on 64,000 windows of one chromosome (chr1). Scoring on 200 fixed regions of chr21, on 45 validation targets. A screen uses two seeds. A confirmation uses six seeds.

- Stage two: the full recipe: The same model with the recipe of the real training: 160,000 windows from every training chromosome. Scoring on the same regions and on the whole of chr21. One pair of six seeds costs 1.6 GPU-hours when the data is staged in node memory.

Fairness rules: training reads only the training data of the ENCODE Imputation Challenge and the reference sequence. RNA-seq is used for analysis only. No blind track is read.

Speaker notes: The pilot is a proxy. The session measured how well the proxy agrees with the full recipe, and that result is on the lesson slide near the end.

## 5. Method: the shared scoring kit

**One training per side resolves the yardstick only on correlation and squared error**

*Figure: Effect of twice the training windows, in units of the kit's resolution (one checkpoint against one).* size of the yardstick effect divided by the resolution; above the dashed line one seed per side can show it

| measure | effect | resolution | effect / resolution |
|---|---|---|---|
| genome-wide Pearson correlation | +0.0140 | 0.0115 | 1.22 |
| ln mean squared error | -0.1357 | 0.1259 | 1.08 |
| genome-wide Spearman correlation | +0.0066 | 0.0237 | 0.28 |
| negative log-likelihood | -0.0169 | 0.0535 | 0.32 |
| CRPS | -0.0262 | 0.0736 | 0.36 |
| CRPS, oracle-scaled part | -0.0217 | 0.0747 | 0.29 |
| CRPS, scale-error part | -0.0045 | 0.0118 | 0.38 |

- The other measures need 7 to 13 seeds per side to show the same effect, so every lead was confirmed with six seeds.

- CRPS (continuous ranked probability score: error of the whole predicted distribution) is always shown with its two parts: the oracle-scaled part, and the scale error.

Speaker notes: Every line of work used this one kit, so the numbers of different lines are comparable. The oracle-scaled part of CRPS is the score after a perfect rescale of the prediction. The scale error is the rest. On the plain pilot the mean CRPS is the sum of the two parts.

## 6. Results: overview

**No line beat the plain model at the full recipe; three pilot leads failed there**

| line of work | reading | in one sentence |
|---|---|---|
| Six held self-conditioning jobs | null | Second-pass change +0.0004 (0.0006); zero in all four checkpoints. |
| Self-conditioning and iterative imputation | null | Four families and two later probes; none beat the plain model at equal compute. |
| Gaze of sequence and annotations | knowledge gained | Five conjectures; labs differ in GC response (+0.31 against -0.29). |
| Arms derived from that gaze | knowledge gained | No lead; the lab covariate is worth +0.068 in ln mse when removed. |
| Diffusion variant, three forms | null | One pass ties on correlation; samplers change it by as much as -0.0831. |
| JEPA variant | marginal | Collapse repaired; auxiliary gain +0.0083 (0.0033) in correlation. |
| Latent regularization | null | A latent that reads only inputs collapses; one that reads the target breaks calibration. |
| CRPS term in the loss | pilot lead that failed at the full recipe | Pilot +0.0175 (0.0037); full recipe, whole chr21, equal compute +0.0044 (0.0036). |
| Whole-position mask | pilot lead that failed at the full recipe | Pilot +0.0132 (0.0039); full recipe -0.0032 (0.0029). |
| Gaze of EIC data with RNA-seq | knowledge gained | Five conjectures; expression adds +0.035 R2 only when no other track exists. |
| Enrichment-level covariate | null | Promoter ln mse +0.076 ± 0.073; no gain. |
| DNA encoder | knowledge gained | Neutral with the cross-cell average (-0.0022 ± 0.0038); +0.0459 without it. |
| Reverse-complement augmentation | pilot lead that failed at the full recipe | Pilot ln mse -0.087 ± 0.079; full recipe -0.006 ± 0.049. |

Speaker notes: A bracket after a difference is one standard error. A value after the plus-minus sign is twice the larger standard error, as its record wrote it. The next slides take the lines one at a time, in this order.

## 7. Results: (a) self-conditioning and iterative imputation

**A model that reads its own first draft did not beat the plain model at equal compute**

*Figure: Negative log-likelihood of each variant against the plain model at equal compute.* negative log-likelihood, variant minus plain at equal compute; lower is better

| row | value | standard error or interval |
|---|---|---|
| self-conditioning, seed 0 | +0.0006 | 0.0170 |
| self-conditioning, seed 1 | +0.0124 | 0.0152 |
| wide recycle, seed 0 | -0.0166 | 0.0230 |
| wide recycle, seed 1 | +0.0122 | 0.0154 |
| ordered imputation, seed 0 | +0.0277 | 0.0218 |
| ordered imputation, seed 1 | -0.0005 | 0.0172 |
| low-dimensional draft, seed 0 | +0.0019 | 0.0338 |
| low-dimensional draft, seed 1 | +0.0446 | 0.0154 |
| twice the context, seed 0 | +0.0103 | 0.0094 |
| twice the context, seed 1 | +0.0030 | 0.0074 |
| trained on denoising, seed 0 | +0.0057 | 0.0166 |
| trained on denoising, seed 1 | -0.0030 | 0.0089 |

- Self-conditioning (the model reads its own first prediction as an input) changed the likelihood at the second pass by +0.0004 (0.0006) and -0.0016 (0.0017) in the held jobs.

- The resolution here is 0.024 for one checkpoint against one. Only two rows clear it, and both are worse than the plain model.

Speaker notes: The figure shows four families of variants and two later probes, each with two seeds. The measure is the negative log-likelihood, so a point to the left of zero is better. A second pass helped denoising only for a model that was never trained on denoising. That gain went to zero after training on denoising.

## 8. Results: (b) gaze of sequence and annotations

**Conjectures: the two largest labs respond to GC content in opposite directions, and sequence adds little once same-cell tracks are known**

*Figure: (a) Correlation of a track with GC content, by lab.* cross-cell average removed first; line: twice the standard error over experiments

| row | value | standard error or interval |
|---|---|---|
| Ren | +0.31 | 0.03 |
| Bernstein | -0.29 | 0.03 |
| Stamatoyannopoulos | +0.03 | 0.04 |
| Costello | +0.04 | 0.04 |
| Snyder | +0.06 | 0.05 |

*Figure: (b) Variance that sequence explains, at 10 kb.* median R2 of a ridge regression on sequence features, over experiments

| row | value | standard error or interval |
|---|---|---|
| the track | 0.477 |  |
| minus cross-cell average | 0.176 |  |
| minus fitted average | 0.117 |  |
| also minus own control | 0.084 |  |
| minus same-cell tracks | 0.035 |  |

- GC content is the share of G and C bases in a bin. The lab difference is 0.66 over cell types, and the control tracks of each lab show the same sign.

- Sequence features explain 0.477 of a track, and 0.035 of the part that a linear model of same-cell tracks leaves.

Speaker notes: These are conjectures from a gaze, confirmed on two chromosomes that the discovery step did not read. The ridge regression in panel b is a linear regression with a penalty on large weights. The cross-cell average is the mean of the same assay over the other cell types.

## 9. Results: (c) gaze of sequence and annotations

**Conjectures: CpG islands are hard for every model, and the DNA input removes a GC error that differs by lab**

*Figure: (a) Excess error at equal signal level, against bins away from promoters.* ratio of excess squared error; line: 95% confidence interval over targets

| row | value | standard error or interval |
|---|---|---|
| CpG island, pilot model | 1.86 | 1.55 to 2.24 |
| CpG island, linear baseline | 1.89 | 1.62 to 2.20 |
| other promoter, pilot model | 1.34 | 1.18 to 1.53 |
| other promoter, linear baseline | 1.35 | 1.22 to 1.51 |

*Figure: (b) Lab difference in the GC tilt of the model's error.* Ren-lab targets minus Bernstein-lab targets; zero means no lab-specific GC error

| row | value | standard error or interval |
|---|---|---|
| all inputs, with DNA | -0.21 | 0.14 |
| no same-cell inputs, with DNA | -0.23 | 0.17 |
| no same-cell inputs, DNA removed | +0.85 | 0.18 |

- A CpG island is a CG-rich region, often at a promoter. The pilot model and a linear baseline carry the same excess error there, so an error map at promoters is not evidence against the decoder.

- The best mix of other tracks differs by place: a mix fitted per place lowers the error by 7.2% inside islands and by about 1% genome-wide.

Speaker notes: Panel a compares bins at equal signal level. A ratio of one would mean no excess error. Panel b shows the difference between the targets of the two largest labs in how the error of the model tilts with GC content. With the DNA input the tilt difference is near zero. Without it the difference appears.

## 10. Results: (d) arms derived from that gaze

**No arm from the gaze beat the plain model, and removing the lab covariate made it worse**

*Figure: Change of ln mean squared error when a covariate or the DNA is removed (6 seeds per arm).* arm minus plain; +0.07 is 7% worse; band: kit resolution at 6 seeds

| row | value | standard error or interval |
|---|---|---|
| no DNA encoder, full inputs | -0.019 | 0.053 |
| no DNA encoder, thinned inputs | -0.019 | 0.047 |
| 4 sequence tracks in place of DNA, full inputs | +0.035 | 0.047 |
| 4 sequence tracks in place of DNA, thinned inputs | +0.040 | 0.035 |
| lab removed, full inputs | +0.068 | 0.030 |
| lab removed, thinned inputs | +0.066 | 0.028 |
| lab, platform and donor removed, full inputs | +0.197 | 0.050 |
| lab, platform and donor removed, thinned inputs | +0.164 | 0.049 |
| GC-response level in place of lab, full inputs | +0.078 | 0.022 |
| GC-response level in place of lab, thinned inputs | +0.072 | 0.024 |

- The plain model already reads the lab as a covariate (a recorded property of the experiment). Without it, squared error at promoters rises by +0.086 (0.032) in log units.

- Without lab, platform and donor, promoter squared error rises by +0.273 (0.057). A GC-response level in place of the lab does not recover the loss.

Speaker notes: Each arm removes or replaces one input of the plain model. A point to the right of zero means that the arm is worse. The model without the DNA encoder is level with the plain model on this measure, which the DNA slides examine further. The gray band is the resolution of the kit at six seeds.

## 11. Results: (e) diffusion variant

**Three diffusion forms: one pass ties the plain model on correlation, and multi-pass sampling is worse**

*Figure: (a) Genome-wide correlation.* arm minus plain; higher is better

| row | value | standard error or interval |
|---|---|---|
| plain, twice the windows (yardstick) | +0.0182 | 0.0034 |
| count thinning, one pass | -0.0049 | 0.0039 |
| bin unmasking, one pass | -0.0004 | 0.0023 |
| Gaussian, one pass | +0.0045 | 0.0045 |
| bin unmasking, sampler | -0.0011 | 0.0022 |
| Gaussian, sampler | -0.0123 | 0.0059 |
| count thinning, sampler | -0.0330 | 0.0074 |
| count thinning, one sample | -0.0831 | 0.0102 |

*Figure: (b) ln mean squared error.* arm minus plain; lower is better

| row | value | standard error or interval |
|---|---|---|
| plain, twice the windows (yardstick) | -0.1364 | 0.0351 |
| count thinning, one pass | +0.0568 | 0.0288 |
| bin unmasking, one pass | +0.0691 | 0.0309 |
| Gaussian, one pass | +0.1008 | 0.0404 |
| bin unmasking, sampler | +0.0766 | 0.0316 |
| Gaussian, sampler | +0.3428 | 0.0754 |
| count thinning, sampler | +0.4434 | 0.0882 |
| count thinning, one sample | +0.6883 | 0.1031 |

- Diffusion training teaches a model to undo noise that was added in steps. The noise was count thinning, bin masking, or Gaussian noise.

- A sampler needs 16 to 36 model passes per prediction. The search stopped after about 4.5 hours.

Speaker notes: Each arm has two seeds against seven plain seeds. The gray band is the resolution of that comparison. The amber row is the yardstick: the plain model with twice the training windows. No diffusion row reaches it on either measure, and every row is worse on squared error.

## 12. Results: (f) JEPA variant

**The JEPA latent collapsed; one remedy repaired it, and the gain that remains is marginal**

*Figure: (a) Effective rank of the target latent, as a share of its channels (%).* JEPA-only phase, last three printed steps; dashed line: the bar written before the run

| row | value | standard error or interval |
|---|---|---|
| no remedy | 1.1 to 1.7 of 100 channels |  |
| variance and covariance, weak | 69.5 to 73.1 of 100 channels |  |
| the same, medium | 77.5 to 79.4 of 100 channels |  |
| the same, strong | 78.3 to 79.4 of 100 channels |  |
| 16-channel target | 1.1 to 2.7 of 16 channels |  |
| 32-channel target | 1.1 to 2.0 of 32 channels |  |
| coarse full-cell target | 1.9 to 2.3 of 100 channels |  |

*Figure: (b) Genome-wide correlation against the plain model.* full inputs; arm minus plain; higher is better; band: kit resolution

| row | value | standard error or interval |
|---|---|---|
| plain, twice the windows (yardstick) | +0.0190 | 0.0037 |
| auxiliary loss, full-cell target | +0.0083 | 0.0033 |
| auxiliary loss, hidden-assay target | +0.0050 | 0.0025 |
| pretraining, then fine-tuning | -0.0322 | 0.0047 |
| pretraining, frozen encoder | -0.0710 | 0.0171 |

- JEPA (joint-embedding predictive architecture) predicts a latent of the hidden data, not the counts. Effective rank is the number of latent directions that carry variance.

- As an auxiliary loss it gained +0.0050 (0.0025) to +0.0083 (0.0033) at 1.052 times the compute. As pretraining it lost 0.0322.

Speaker notes: In panel a, only the penalty on the variance and covariance of the latent kept the rank above the bar. Smaller targets and a coarser target did not. In panel b the gray band is the resolution of the kit. The auxiliary gain with the full-cell target clears it, and it is less than half of the yardstick.

## 13. Results: (g) latent regularization and the loss

**Regularizing the latent gave nothing; a CRPS term in the loss was the one clean pilot lead**

*Figure: (a) Genome-wide correlation.* arm minus plain; higher is better

| row | value | standard error or interval |
|---|---|---|
| CRPS term, weight 3 | +0.0175 | 0.0037 |
| CRPS term, weight 1 | +0.0105 | 0.0029 |
| one dispersion per track | +0.0132 | 0.0045 |
| input thinning | +0.0037 | 0.0016 |
| window scale latent | +0.0150 | 0.0068 |
| variational bottleneck | -0.0078 | 0.0030 |
| window-sum likelihood | -0.0299 | 0.0099 |
| weight decay, ten times | -0.0056 | 0.0023 |
| dropout before the head | -0.0005 | 0.0036 |

*Figure: (b) Negative log-likelihood.* arm minus plain; lower is better

| row | value | standard error or interval |
|---|---|---|
| CRPS term, weight 3 | +0.0068 | 0.0042 |
| CRPS term, weight 1 | +0.0036 | 0.0026 |
| one dispersion per track | +0.0443 | 0.0328 |
| input thinning | -0.0028 | 0.0030 |
| window scale latent | +0.139 | 0.025 |
| variational bottleneck | +0.0031 | 0.0050 |
| window-sum likelihood | +0.095 | 0.018 |
| weight decay, ten times | -0.0169 | 0.0086 |
| dropout before the head | -0.0037 | 0.0078 |

- The CRPS term at the larger weight gained +0.0175 (0.0037) in correlation with six seeds, for 21% more training time.

- A window scale latent raised correlation and broke calibration: its scale error rose by +0.330 (0.080).

Speaker notes: The upper four rows have six seeds, and the lower rows have two. The gray band is the resolution at six seeds. A variational bottleneck is a noisy narrow latent with a penalty on information. It had no active channel at the end of training. The red row reads the target through its latent, which is why the likelihood and the calibration fail.

## 14. Results: (h) the CRPS term, test by test

**The CRPS lead passed every pilot test, then shrank below its bar at the full recipe**

*Figure: Gain in genome-wide correlation from the CRPS term, test by test.* CRPS arm minus plain, full inputs; a line that crosses zero fails the bar

| row | value | standard error or interval |
|---|---|---|
| pilot, equal windows | +0.0175 | 0.0037 |
| pilot, equal compute | +0.0104 | 0.0032 |
| pilot, with pseudo-replicate halves | +0.0142 | 0.0044 |
| pilot, trained on chr8 | +0.0164 | 0.0036 |
| pilot, four times the windows | +0.0137 | 0.0050 |
| full recipe, 200 regions | +0.0118 | 0.0046 |
| full recipe, 200 regions, equal compute | +0.0081 | 0.0038 |
| full recipe, whole chr21 | +0.0076 | 0.0043 |
| full recipe, whole chr21, equal compute | +0.0044 | 0.0036 |

- Pilot: +0.0175 (0.0037). Full recipe on the whole of chr21 at equal compute: +0.0044 (0.0036), with 3 seeds per arm.

- Pseudo-replicate halves are the two tracks made by a random split of the reads of one experiment. The lead held with them in training, on a second chromosome, and with more data.

Speaker notes: Teal rows are pilot tests. Red rows are the full recipe. Each line is twice the standard error on each side. The last row is the fair one: the whole chromosome, and a plain model that got the same compute. Its line crosses zero.

## 15. Results: (i) the CRPS term at the full recipe

**At the full recipe the CRPS term made squared error, likelihood and CRPS itself worse**

*Figure: The CRPS term on the other measures: pilot against full recipe.* CRPS arm minus plain; upper row pilot, lower row full recipe; line: twice the standard error

| measure | pilot | full recipe |
|---|---|---|
| ln mean squared error | -0.082 (0.044) | +0.163 (0.061) |
| negative log-likelihood | +0.0068 (0.0042) | +0.0115 (0.0044) |
| CRPS | -0.0108 (0.0090) | +0.0295 (0.0094) |
| 50% coverage | +0.0005 (0.0017) | -0.0055 (0.0021) |

- The plain model at the full recipe has a CRPS of 0.951: 0.932 oracle-scaled, and 0.019 scale error.

- The CRPS term changed CRPS by +0.0295 (0.0094) and the scale error by -0.0017 (0.0044), so the loss is in the oracle-scaled part. The term was not adopted.

Speaker notes: In each panel the upper point is the pilot and the lower point is the full recipe. For the first three measures, lower is better. On the pilot the term was neutral or better on these measures. At the full recipe it is worse on all of them, by more than twice the standard error.

## 16. Results: (j) the masking protocol, measured

**The blind targets will see far fewer same-cell assays than the validation targets do**

*Figure: (a) What a training window asks for (% of entries).* measured on 20,000 draws of the training sampler

| row | value | standard error or interval |
|---|---|---|
| imputation: track hidden | 49.1 |  |
| correction: other view | 25.0 |  |
| same view, bins hidden | 25.8 |  |

*Figure: (b) Share of targets with at most 3 visible assays.* visible assays of the same cell, control excluded

| row | value | standard error or interval |
|---|---|---|
| training | 0.39 |  |
| validation | 0.13 |  |
| blind (metadata only) | 0.84 |  |

- The median number of visible assays per target is 5 in training, 11 in validation, and 1 for the blind targets.

- This is the reason why every arm is also scored with thinned inputs: only three same-cell assays stay visible.

Speaker notes: Panel a shows what the current masking asks of the model in training. Panel b shows the gap between validation and the blind set. The blind figure comes from the metadata of the challenge. No blind track was read.

## 17. Results: (k) whole-position mask, test by test

**Hiding whole positions gained on the pilot and lost at the full recipe**

*Figure: Gain in genome-wide correlation from the whole-position mask, test by test.* mask arm minus the plain model of the same condition; a line that crosses zero fails the bar

| row | value | standard error or interval |
|---|---|---|
| pilot, full inputs | +0.0132 | 0.0039 |
| pilot, thinned inputs | +0.0096 | 0.0031 |
| pilot, whole chr21, full inputs | +0.0130 | 0.0039 |
| pilot, whole chr21, thinned inputs | +0.0092 | 0.0032 |
| pilot, four times the windows, full inputs | +0.0123 | 0.0040 |
| pilot, four times the windows, thinned inputs | +0.0123 | 0.0053 |
| pilot, trained on chr8, full inputs | +0.0086 | 0.0032 |
| pilot, trained on chr8, thinned inputs | +0.0028 | 0.0029 |
| pilot, with pseudo-replicate halves, full inputs | +0.0052 | 0.0028 |
| pilot, with pseudo-replicate halves, thinned inputs | -0.0005 | 0.0029 |
| full recipe, full inputs | -0.0032 | 0.0029 |
| full recipe, thinned inputs | -0.0082 | 0.0035 |

- The mask hides every assay at spans of 1 kb, so the model must predict from the sequence and the cross-cell average. Pilot: +0.0132 (0.0039). Full recipe: -0.0032 (0.0029).

- The pseudo-replicate halves alone gained +0.0090, and with them the mask added only +0.0052 (0.0028).

Speaker notes: Teal rows are full inputs on the pilot. Amber rows are thinned inputs on the pilot. Red rows are the full recipe. The gain held on the whole chromosome, with four times the windows and on a second training chromosome. It did not hold once the halves were in training, and the full recipe has the halves.

## 18. Results: (l) gaze of the data with RNA-seq

**Conjectures: expression helps only where a cell type has no other track, and labs hide the link to expression**

*Figure: (a) What expression adds to a track at promoters (R2 gain).* line: 95% confidence interval over cell types

| row | value | standard error or interval |
|---|---|---|
| no other track, discovery | +0.043 | 0.011 to 0.076 |
| no other track, confirmation | +0.035 | 0.013 to 0.049 |
| 4 or more tracks, discovery | 0.000 |  |
| 4 or more tracks, confirmation | 0.000 |  |

*Figure: (b) Does track similarity follow expression similarity?.* Spearman correlation over pairs of cell types, median over assays

| row | value | standard error or interval |
|---|---|---|
| inside a lab, discovery | 0.343 |  |
| inside a lab, confirmation | 0.371 |  |
| between labs, discovery | 0.020 |  |
| between labs, confirmation | 0.008 |  |

- 40 of the 51 cell types have matched RNA-seq. RNA-seq stayed analysis-only, so no arm trained on it.

- A third conjecture: an oracle rescale (a rescale that uses the true track) of each promoter prediction removes 52% of its squared error.

Speaker notes: These are conjectures from a gaze, each confirmed on chromosomes that the discovery step did not read. Panel b uses the Spearman correlation, which is the correlation of ranks. The third conjecture led to the next slide: a covariate for the enrichment level of an experiment.

## 19. Results: (m) enrichment-level covariate

**A covariate for the enrichment level of an experiment gave no gain**

*Figure: Change of ln mean squared error at promoters with the enrichment-level covariate (2 seeds).* full inputs; arm minus plain; lower is better; band: kit resolution at 2 seeds

| row | value | standard error or interval |
|---|---|---|
| output side, level predicted from the cell type | +0.076 | ± 0.073 |
| output side, true level (analysis only) | +0.047 | ± 0.065 |
| output side, no level given | +0.107 | ± 0.076 |
| both sides, level predicted from the cell type | +0.110 | ± 0.097 |

- The fair level is predicted from the other experiments of the cell type, and it correlates with the true level at 0.569.

- Inside one trained model, the true level in place of the fair level changes promoter squared error by -0.030 ± 0.025. The gaze had suggested about half.

Speaker notes: Each row has two seeds. The value after the plus-minus sign is twice the larger standard error. Every row is to the right of zero, which is worse than the plain model, and every row is inside the gray band of the resolution or at its edge. The oracle row uses the true level and is for analysis only.

## 20. Results: (n) the DNA encoder: wiring and capacity

**The DNA path is wired correctly, and it reads sequence at a scale of about 100 bp**

*Figure: (a) Loss of correlation when the DNA is perturbed at inference.* plain pilot, no same-cell inputs; perturbed minus intact

| row | value | standard error or interval |
|---|---|---|
| shifted by 12 bases | -0.0002 |  |
| shifted by 25 bp | -0.0011 | 0.0002 |
| shifted by 100 bp | -0.0128 | 0.0025 |
| shifted by 1 kb | -0.0425 | 0.0075 |
| bins shuffled | -0.0346 | 0.0066 |
| DNA of another window | -0.0611 | 0.0104 |

*Figure: (b) The DNA path alone: R2 at 1 kb on the cross-cell average, chr21.* median over 36 tracks; no count input

| row | value | standard error or interval |
|---|---|---|
| GC content alone | 0.205 |  |
| k-mer ridge regression | 0.282 |  |
| the pilot's DNA path | 0.376 |  |
| staged encoder | 0.379 |  |
| larger DNA path, six chromosomes | 0.438 |  |

- The sequence and the bins align exactly: zero mismatches in 409,600 bases. A shift of a few bases changes nothing, and a shift of 1 kb costs 0.0425 in correlation.

- Trained alone, the DNA path beats a k-mer baseline (counts of short sequence words), and a larger path does better still.

Speaker notes: Panel a perturbs the DNA input of a trained pilot model when no same-cell input is visible. The loss grows with the size of the shift, which shows that the model uses the position of the sequence. Panel b trains the DNA path with no count input to predict the cross-cell average.

## 21. Results: (o) the DNA encoder at equal parameters

**The DNA input adds nothing while the cross-cell average is an input, and it helps when the average is absent**

*Figure: Genome-wide correlation with DNA minus without DNA, at equal parameters (thinned inputs).* line: twice the larger standard error; band: kit resolution at 6 seeds

| row | value | standard error or interval |
|---|---|---|
| pilot, 1 million parameters | +0.0024 | ± 0.0055 |
| pilot, six training chromosomes | +0.0039 | ± 0.0083 |
| pilot, 5.6 million parameters | +0.0023 | ± 0.0042 |
| full recipe, 1 million parameters | -0.0004 | ± 0.0051 |
| full recipe, 5.6 million parameters | +0.0008 | ± 0.0060 |
| pilot, no cross-cell average input | +0.0226 | ± 0.0230 |
| full recipe, no cross-cell average input | +0.0459 | ± 0.0243 |

- Full recipe, 12 seeds: -0.0004 ± 0.0051 with thinned inputs and -0.0022 ± 0.0038 with full inputs. The value after ± is twice the larger standard error.

- Without the average the DNA returns about 20% of the thinned loss. The DNA path stays in the recipe as insurance for a target with no average.

Speaker notes: Each row compares a model with the DNA path against a model without it that has the same number of parameters. Teal rows are the pilot. Red rows are the full recipe. Amber rows have no cross-cell average input. This agrees with the first gaze: sequence is redundant once other tracks are known.

## 22. Results: (p) reverse-complement augmentation

**Reverse-complement augmentation looked like a gain on the pilot and is zero at the full recipe**

*Figure: Change of ln mean squared error from reverse-complement augmentation (6 seeds).* augmented minus not augmented; lower is better; band: kit resolution at 6 seeds

| row | value | standard error or interval |
|---|---|---|
| pilot, no DNA, full inputs | -0.087 | ± 0.079 |
| pilot, no DNA, thinned inputs | -0.099 | ± 0.077 |
| full recipe, no DNA, full inputs | -0.006 | ± 0.049 |
| full recipe, no DNA, thinned inputs | -0.010 | ± 0.042 |
| full recipe, with DNA, full inputs | +0.011 | ± 0.054 |
| full recipe, with DNA, thinned inputs | +0.015 | ± 0.043 |

- The augmentation trains also on the opposite strand, with the order of the bins flipped. Pilot: -0.087 ± 0.079 in log squared error. Full recipe: -0.006 ± 0.049.

- At the full recipe CRPS did not move either. This was the fifth lead of the DNA line that did not survive a stronger test.

Speaker notes: The value after the plus-minus sign is twice the larger standard error. The pilot rows just clear their own bar. The full-recipe rows are centered on zero with a narrower line. The gray band is the resolution of the kit at six seeds.

## 23. Discussion: what the session taught about the method

**Every pilot lead fell below its own bar at the full recipe**

*Figure: Each pilot lead, as a multiple of its own bar (twice the standard error).* gain divided by twice its standard error; above the dashed line the gain clears its bar

| lead | pilot gain / bar | full-recipe gain / bar |
|---|---|---|
| CRPS term in the loss | 2.36 | 0.61 |
| whole-position mask | 1.69 | -0.55 |
| reverse-complement augmentation | 1.10 | 0.12 |

- A screen with two seeds over-reads as well: input thinning read -0.098 in log squared error with two seeds and +0.004 with six.

- A full-recipe pair of six seeds costs 1.6 GPU-hours with staged data, so the full recipe is now the confirmation step for every pilot lead.

Speaker notes: Each bar is a gain divided by twice its standard error. A bar above one clears its bar. All three leads cleared it on the pilot. None cleared it at the full recipe on the fair comparison. The likely reasons are the pseudo-replicate halves and the larger training set of the full recipe, which already give what these changes gave the pilot.

## 24. Discussion: what this rules in and out

**The plain recipe stands, and the session leaves knowledge and one marginal lead**

- Established: The lab covariate earns its place. The DNA path is correct and is redundant with the cross-cell average. Promoter error at CpG islands is not specific to the decoder. A pilot gain must be confirmed at the full recipe.

- Open: The JEPA auxiliary loss has a small pilot gain that no full-recipe run has tested. A mix of tracks that sequence gates is an untested conjecture. The value of DNA for a target with no cross-cell average needs a board that has such targets.

- Limitations: One validation chromosome. One small model size for most lines. Full-recipe runs had three to twelve seeds. Gaze outputs are conjectures. Nothing here was scored on the blind set.

Speaker notes: The discussion adds no number. Each card restates results from the earlier slides. No recipe change follows from this session, and that is itself a result: the cheap ideas were tested and the plain model held.

## 25. Discussion: what the session cost

**The stated cost is tens of GPU-hours, and staged data cut the cost of a full-recipe test**

*Figure: GPU-hours that the records state.* the other lines recorded jobs or hours of wall time, not GPU-hours

| row | value | standard error or interval |
|---|---|---|
| masking, second round | 25.4 |  |
| DNA encoder, whole line | 24.6 |  |
| CRPS term, full recipe, data not staged | 18.9 |  |
| one full-recipe pair, data staged | 1.6 |  |

- The two gazes used CPUs: 38.1 CPU-hours in 40 jobs, and 19.9 CPU-hours in 58 jobs.

- The arms from the first gaze ran as 36 jobs on 4 GPUs. The records of the other lines give no GPU-hours, so the deck gives no total.

Speaker notes: The last bar is the cost of one confirmation pair at the full recipe once the data is staged in node memory. The bar above it is the same kind of run before staging, for three arms of three seeds.

## 26. Records: where each line is written down

**Each line has one record file on its own pushed branch**

| line of work | branch | record, in the results folder of the session |
|---|---|---|
| shared scoring kit | `exp/t434-evalkit` | `evalkit/REFERENCE.md` |
| self-conditioning and iterative imputation | `exp/t434-iter-leads` | `iter/LEADS.md` |
| gaze of sequence and annotations | `exp/t434-gaze3` | `next/gaze3/GAZE3.md, numbers.json` |
| arms derived from that gaze | `exp/t434-gaze3-arms` | `next/gaze3/ARMS.md, arms_numbers.json` |
| diffusion variant | `exp/t434-diffusion` | `diffusion/EXPLORE.md, SUMMARY.tsv` |
| JEPA variant | `exp/t434-jepa` | `jepa/EXPLORE.md` |
| latent regularization and loss | `exp/t434-latent-loss` | `latent_loss/EXPLORE.md` |
| masking protocol | `exp/t434-masking` | `masking/EXPLORE.md, pairs_r2.tsv` |
| gaze of EIC data with RNA-seq | `exp/t434-gaze4-rna` | `next/gaze4_rna/GAZE4.md` |
| enrichment-level covariate | `exp/t434-level-covariate` | `next/gaze4_rna/LEVEL_ARMS.md, level/parta_numbers.json` |
| DNA encoder and reverse-complement augmentation | `exp/t434-dna-encoder` | `dna_encoder/INVESTIGATION.md` |
| this deck | `exp/t434-solar-report` | `presentations/solar-exploration-2026-12-26/` |

Speaker notes: This is the only slide that names branches. The file named numbers trace in the deck folder lists every number of this deck with its file and line.
