# Rendering lead: does the integer part of the predicted mean cost us rank correlation?

Scripts: `tools/t434/rendering.py` (renderings, pilot scoring, diagnostics), `slurm/t434/rendering_job.sh`,
`gather.py` and `analyze.py` in this folder. Tables in this folder. Decisions: `DECISIONS.md`. Jobs: `JOBS.tsv`.

## 1. Answer

The claim is true in the code. The conversion takes the integer part of the predicted mean before the Poisson tail (`tools/onion_eval/signal_from_counts.py` line 301, `obs = np.floor(mu * float(scale))`, the same line in the frozen copy on Fir at `/scratch/mforooz/t399/entry/code/tools/onion_eval/signal_from_counts.py`), and `tools/t434/recipe.py` lines 333 and 345 reach it for both routes. Restoring the order of background bins with a continuous Poisson tail does not raise rank correlation. It lowers rank correlation (mean change -0.044, interval -0.072 to -0.019, on all three pilot chromosomes), so the integer part is not the cause of our rank-correlation gap. The continuous tail gains slightly on linear correlation and on the error at the top 1% of true bins. Its projected board score is 0.0106 better for the model alone, which is about twice the chromosome-resampling noise but inside the experiment-bootstrap interval, and it is a tie (+0.0006) at the recipe's model share 0.25.

## 2. Comparison on the pilot board

Pilot board: chromosomes 1, 8 and 21, 43 model-predicted validation experiments, the frozen scorer's `score_reference`. Every rendering goes through the same recipe steps as the model-share sweep (no ceiling, the leave-one-cell-out shrinkage, nothing refitted). The baseline (integer) rendering reproduces the existing genome-wide scores bit for bit on two experiments: H3K4me3 in the first cell type and DNase-seq in the second (`/scratch/mforooz/t434/leads/rendering/gw_integer_check/scores` against `/scratch/mforooz/t434/capsweep/w_1.0/scores`, all nine measures identical to the last digit).

Terms. **Projected board score**: the organizers' board mean (combined rank over 8 measures, divided by 12, capped at 0.5; lower is better) after each genome-wide bootstrap value of our model at the same share is scaled by the pilot ratio to the integer rendering, ranked in the published field of 10 entries. The integer row is the true genome-wide score in this field. **Change**: mean over experiments of the log ratio to the integer rendering for an error measure (negative is better), and the mean difference for a correlation (positive is better). Brackets: 95% bootstrap interval over the 43 experiments. Noise of a board score from chromosome resampling: about 0.005.

| share | rendering | board (projected) | board change [interval] | experiments better / worse | nmse | mse | gwcorr | gwspear | mseprom | msegene | mseenh | mse1obs | mse1imp |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1.0 | integer (baseline) | 0.296 | 0 | | | | | | | | | | |
| 1.0 | continuous | 0.285 | -0.0106 [-0.027, +0.002] | 25 / 12 | -0.004 | -0.004 | **+0.005** | **-0.044** | +0.001 | -0.006 | -0.001 | **-0.031** | +0.005 |
| 1.0 | expected | 0.294 | -0.0016 [-0.023, +0.019] | 23 / 17 | **+0.098** | **+0.098** | **+0.008** | **-0.046** | **+0.121** | **+0.092** | **+0.120** | -0.016 | **+0.129** |
| 1.0 | median | 0.304 | +0.0081 [-0.023, +0.040] | 20 / 23 | **-0.084** | **-0.084** | **-0.009** | **-0.019** | **-0.115** | **-0.086** | **-0.123** | -0.064 | **-0.167** |
| 0.25 | integer (baseline) | 0.256 | 0 | | | | | | | | | | |
| 0.25 | continuous | 0.256 | +0.0006 [-0.015, +0.018] | 27 / 12 | **-0.013** | **-0.013** | **+0.005** | **-0.049** | -0.003 | **-0.013** | -0.007 | **-0.035** | +0.019 |
| 0.25 | expected | 0.272 | +0.0163 [-0.011, +0.044] | 28 / 13 | +0.038 | +0.038 | **+0.007** | **-0.053** | **+0.079** | +0.036 | +0.062 | -0.058 | **+0.105** |
| 0.25 | median | 0.251 | -0.0046 [-0.032, +0.019] | 17 / 26 | -0.021 | -0.021 | **-0.009** | **-0.018** | -0.047 | -0.023 | -0.032 | +0.006 | **-0.080** |

Bold: the interval excludes zero. Sources: `board.tsv`, `paired.tsv`. "Better / worse": experiments where the rendering wins more / fewer than 4 of the 8 ranked measures against the integer rendering. nmse is the squared error over the truth variance; msevar is not ranked on the board and is left out.

The renderings (`tools/t434/rendering.py`):
- **integer**: the frozen plug-in, -log10 P(Poisson(lambda) > floor(mu)), lambda the background rate.
- **continuous**: -log10 of the regularized lower incomplete gamma function P(mu + 1, lambda). It equals the frozen value at every integer mu (test `tests/test_t434_rendering.py`) and rises smoothly between integers.
- **expected**: the mean of the integer score over the predicted Negative Binomial (frozen `nb_expected_neglog10p`).
- **median**: the integer score of the predicted Negative Binomial's median.

What each rendering moves:
- **continuous**: rank correlation down, linear correlation up a little, error at the top 1% of true bins down 3%. The other error measures do not move at share 1.0 and move down about 1% at share 0.25. Rank correlation falls in 26 of 43 experiments (median change -0.0065); the mean is pulled down by a few large drops, for example H3K9ac in IMR-90 (+0.040 to -0.244). The two experiments with a negative rank correlation in the diagnosis (H3K4me2 in H9, H3K79me2 in K562) get worse too (-0.084 to -0.127, -0.078 to -0.099). A probable mechanism (my interpretation, not tested): the truth is also computed from integer pileups, so its background bins are tied; the integer rendering ties the same bins, and new order among them is order that the truth does not have.
- **expected**: all squared errors up 9% to 14% (the convex score raises peaks, Jensen's inequality), linear correlation up 0.008, rank correlation down. This repeats the earlier expected-p-value test on an older model (`cruxvault/results/t406/expectedp/REPORT.md`).
- **median**: all squared errors down 8% to 17% at share 1.0, linear and rank correlation down. The board gains on the error measures are cancelled by the correlation losses.

Second route for the headline: the sign of each change is the same on each of the three pilot chromosomes for every measure named above (`per_chrom.tsv`; rank correlation change of the continuous rendering -0.043, -0.030, -0.086).

## 3. By mark group

Projected board score, mean over the experiments of each group (`by_group.tsv`):

| group | n | integer 1.0 | continuous 1.0 | expected 1.0 | median 1.0 | integer 0.25 | continuous 0.25 | expected 0.25 | median 0.25 |
|---|---|---|---|---|---|---|---|---|---|
| all 43 | 43 | 0.288 | 0.277 | 0.286 | 0.296 | 0.246 | 0.246 | 0.263 | 0.241 |
| sharp active | 12 | 0.208 | 0.215 | 0.255 | 0.186 | 0.192 | 0.192 | 0.222 | 0.215 |
| broad active | 13 | 0.383 | 0.346 | 0.362 | 0.411 | 0.294 | 0.280 | 0.333 | 0.239 |
| repressive | 6 | 0.336 | 0.333 | 0.321 | 0.319 | 0.310 | 0.349 | 0.333 | 0.304 |
| other acetylation, H2A.Z | 11 | 0.245 | 0.239 | 0.220 | 0.278 | 0.217 | 0.216 | 0.192 | 0.242 |
| accessibility | 1 | 0.183 | 0.183 | 0.183 | 0.183 | 0.192 | 0.183 | 0.183 | 0.183 |

No rendering wins in every group. The continuous rendering's gain at share 1.0 comes from the broad active marks (0.383 to 0.346). The median rendering is best on the sharp active marks at share 1.0 and on the broad active marks at share 0.25. The per-experiment combined rank among the four renderings is in `per_experiment.tsv`.

## Side question: is the error on our own top 1% of bins created by the convexity of the p-value at low background?

No. Numbers: integer rendering, share 1.0, the top 1% of bins by our own prediction, medians over the 43 experiments (`diag_summary.tsv`, from `pilot_diag.tsv`). Lambda is our predicted background rate in pileup units.

| background lambda | share of these bins | share of their squared error | squared error | mean signed error (prediction - truth) | predicted count / count implied by the truth | score slope per count |
|---|---|---|---|---|---|---|
| 0 to 2 | 0.60 (16 experiments) | 0.48 | 28.6 | -1.68 | 1.11 | 0.77 |
| 2 to 4 | 0.32 (30) | 0.25 | 46.6 | -1.66 | 1.27 | 0.66 |
| 4 to 8 | 0.30 (40) | 0.26 | 169.4 | -0.55 | 1.44 | 0.57 |
| 8 to 16 | 0.005 (37) | 0.02 | 104.6 | -0.57 | 1.46 | 0.54 |

1. The low-background bins carry less than their share of the error and have the smallest squared error per bin; the error per bin rises with the background.
2. In these bins we under-predict on the scored scale (mean prediction 4.14 against truth 5.34). The shrinkage (rho below 1) pulls the top bins down. A convex score that amplifies a count excess would give over-prediction.
3. The count implied by the truth (the truth inverted through the continuous tail at our lambda) is close to our predicted count at low background (ratio 1.11). The score is steeper there (0.77 per count against 0.57), but the count error is small.
4. Convexity matters only through the spread of the predicted distribution: the expected rendering, which adds the Jensen gap, raises this error by 13%, and the median rendering lowers it by 17%. The frozen plug-in already avoids that gap.

Caveat: the truth was computed with the experiment's own background from its observed control; the inversion uses our predicted background, so the count ratio is approximate. The medians of each band are over the experiments that have bins in that band, so the shares do not sum to 1.

## 4. Proposal for the recipe

Keep the integer rendering in the frozen recipe. No rendering beats it by more than the noise at the recipe's share 0.25 (continuous +0.0006, median -0.0046, expected +0.0163). The continuous rendering at share 1.0 (-0.0106) is the only change above the chromosome-resampling noise, and its experiment-bootstrap interval includes zero. The hypothesis "the integer part costs us rank correlation" is refuted on the pilot board: more order among background bins lowers rank correlation. The rank-correlation gap against the best rival must come from the counts, the background rate, or the shrinkage, not from this step.

## 5. Next steps, ranked

1. Genome-wide score of the continuous rendering at share 1.0 for all 43 experiments, to confirm or reject the -0.0106. Cost: 43 tasks x 5 CPUs x 8 min = 28.7 CPU-h reserved (about 14 CPU-h used; the frozen scorer needs about 19 GB per task, measured). It did not fit in this lead's cap. It matters only if the recipe ever runs without the blend.
2. A rendering that keeps the truth's tie structure and adds the continuous tail only above the background (for example, integer below lambda, continuous above). Cost: one pilot pass, about 6 CPU-h reserved. Expected gain is small: the two halves moved different measures by 1% to 3%.
3. The rank-correlation gap: look at the background rate (predicted control) and at the bins where the truth is not tied. Cost: analysis only on existing pilot outputs.

## 6. What I could not determine

- The genome-wide board score of any non-integer rendering (cap). The 0.296 baseline in the table is the true genome-wide score in this field (the brief quotes 0.2926 for the model alone; the cross-cell-attention lead's field gives 0.2957 for the same entry; I did not trace the difference); the other rows are projections from the pilot chromosomes, whose agreement with the genome-wide board is not established.
- The mechanism of the rank-correlation loss (truth ties) is an interpretation; I did not count the tied truth bins.
- The shrinkage rho was fitted on the integer rendering and was not refitted for the others (refitting on validation experiments is not allowed). A rendering with a different spread is therefore at a disadvantage on the squared-error measures.

## Compute

Reserved 17.9 CPU-h (smoke 2.7, pilot 12.3, three genome-wide checks 0.8 + 0.8 + 1.3; two checks ran out of memory at 8 GB). Used 6.1 CPU-h (`sacct` ElapsedRaw x AllocCPUS over all five jobs). No job is still running.
