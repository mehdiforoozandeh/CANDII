# Conjecture 5. The best mix of other tracks differs at CpG islands and transcription start sites

Status: conjecture. All three conditions of the attack plan held on the confirmation chromosomes. The effect is small.

## Claim

The linear baseline predicts a track from the other tracks of the same cell with one set of weights for the whole genome.
Weights fit separately inside a sequence-defined class lower the error inside CpG islands by about 7% and inside bins next to a
transcription start site by about 11%. Over the whole genome the gain is about 1%. Random classes of the same size give no gain.

## Evidence (25 bp; weights fit on chr1; relative drop of squared error, mean over experiments)

| class partition | discovery (chr8 + chr21), 30 experiments | confirmation (chr10 + chr19), 45 validation experiments |
|---|---|---|
| CpG island, whole genome | 0.76% +/- 0.14%, 30 of 30 gain | 1.02% +/- 0.14%, 45 of 45 |
| CpG island, inside the islands | 7.3% +/- 0.9% | 7.2% +/- 0.9% |
| TSS distance, whole genome | 1.05% +/- 0.18%, 30 of 30 | 1.30% +/- 0.17%, 44 of 45 |
| TSS distance, inside the nearest class | 10.6% +/- 1.5% | 11.7% +/- 1.5% |
| GC class at 1 kb, whole genome | 1.55% +/- 0.38%, 30 of 30 | 1.56% +/- 0.32%, 45 of 45 |
| random classes, size of the TSS class | -0.02%, 0 of 30 | -0.03%, 1 of 45 |
| random classes, size of the island class | 0.00%, 3 of 30 | -0.01%, 9 of 45 |

The discovery set is the first 30 targets of the baseline list (training and validation experiments). The confirmation set is the 45 validation experiments.
Conservation, CTCF motif and mappability classes gain 0.4% or less.

## Baseline and noise floor

The random partitions are the noise floor: they cost 0.00% to 0.03%. The comparison baseline is the same ridge with a class intercept, so the gain is
from class-specific weights, not from a class-specific mean.

## Attack

`ATTACK.md`, lead 4: at least 90% of experiments gain for the CpG island and TSS classes (100% and 98%); random classes gain at most 0.1% (they lose);
the gain inside CpG islands is at least 3% (7.2%).

## Limits

- A linear model with class-specific weights is a weak test of an interaction. A network with DNA input can learn this by itself.
- The gain is 1% of the error. It does not justify a new component by itself.
- The classes overlap (islands, TSS, high GC). The gains do not add.

## Design choice this bears on

Sequence context acts as a gate on how tracks inform each other, more than as an additive predictor (conjecture 3). If the DNA pathway is redesigned,
let it modulate the cross-track mixing (for example a multiplicative gate on the fused features) instead of adding a sequence-only term to the output.
Check: the pilot model's error inside CpG islands with DNA replaced by N rose by 5.0% on discovery, about the same as elsewhere, so the pilot model
does not yet use DNA this way.

## Fairness

CpG islands, TSS distance and GC are sequence or annotation derived and usable. The candidate regulatory elements partition is external data
(analysis only); it gains 1.1% to 1.2%, no more than the GC class.

## Code and numbers

`code/inter.py`, `code/collect.py`. `numbers.json`: `discovery.interaction`, `confirmation.interaction`.
