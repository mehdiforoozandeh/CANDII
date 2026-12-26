# Conjecture 4. At equal signal level, CpG islands carry twice the excess error, for the pilot model and the linear baseline alike

Status: conjecture. Both conditions of the attack plan held on the confirmation chromosomes.

## Claim

Excess squared error is the squared error minus the noise floor of the experiment. In bins of equal predicted signal level,
the excess squared error inside CpG islands is about twice that of bins away from promoters. The ratio is the same for the pilot model
and for the linear baseline. The excess is a property of the target at CpG islands, not a weakness of one predictor.

## Evidence (45 validation experiments; 700 random windows per chromosome; ratios are geometric means with 95% intervals)

| region against bins away from promoters | predictor | discovery | confirmation |
|---|---|---|---|
| CpG island | pilot model | 2.07 [1.72, 2.50], above 1 in 41 of 45 | 1.86 [1.55, 2.24], 39 of 45 |
| CpG island | linear baseline | 2.02 [1.68, 2.42], 41 of 45 | 1.89 [1.62, 2.20], 40 of 45 |
| promoter without island | pilot model | 1.46 [1.30, 1.64] | 1.34 [1.17, 1.53] |
| promoter without island | linear baseline | 1.39 [1.24, 1.55] | 1.35 [1.22, 1.51] |
| CpG island, model ratio over baseline ratio (paired) | — | 1.02 (model worse in 24 of 45) | 0.99 (24 of 45) |

On the confirmation chromosomes, CpG islands are 2.1% of bins and hold 7.7% of the pilot model's excess error (5.7% for the linear baseline).
The CpG-island ratio has z = 6.7 on confirmation, past the corrected threshold (p < 7.9e-6). The promoter-without-island ratio (z = 4.3) does not pass it.

## Baseline and noise floor

Without matching for level the ratio is larger for the model than for the baseline (printed by the summary script; not in `numbers.json`). The matching removes that difference.
The noise floor is the squared difference of two pseudo-replicates divided by 4.

## Attack

`ATTACK.md`, lead 3. A random-partition control is in conjecture 5's data: classes of the same size at random positions show no effect.

## Limits

- The pilot model is small and trained on one chromosome. The full model can differ.
- Experiments within a cell type are not independent. The 45 experiments come from fewer cell types.
- The pseudo-replicate noise floor can understate biological variation at promoters.

## Design choice this bears on

A raw error map points at promoters. That is not evidence of a model weakness there. Before adding promoter-specific capacity or loss weight,
compare against the linear baseline at matched level. On this evidence the leverage at promoters is in better inputs, not in a different decoder.

## Fairness

Analysis result. CpG islands are sequence-derived.

## Code and numbers

`code/strat2.py`, `code/collect.py`. `numbers.json`: `*.level_matched.region4|*`. Figure: `figs/excess_error_by_region_level_matched.png`.
