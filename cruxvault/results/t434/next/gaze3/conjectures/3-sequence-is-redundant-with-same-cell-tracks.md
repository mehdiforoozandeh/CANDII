# Conjecture 3. Sequence predicts the average landscape well and the cell-specific remainder poorly

Status: conjecture. All three conditions of the attack plan held on the confirmation chromosomes.

## Claim

Sequence features explain about half of the variance of a track at 10 kb. Almost all of that is the cross-cell average and the
lab-specific GC response of conjecture 1. Once the other tracks of the same cell are known, sequence explains 2% to 4% of what is left.
This is a sufficient reason for the observation that the DNA input does not improve imputation when same-cell tracks are present.

## Evidence (median R2 of a ridge model on sequence features; fit on chr1)

| target | discovery, 10 kb | confirmation, 10 kb | discovery, 1 kb | n experiments |
|---|---|---|---|---|
| the track | 0.476 | 0.477 | 0.352 | 286 |
| track minus cross-cell average | 0.172 | 0.176 | 0.125 | 286 |
| track minus fitted cross-cell average | 0.108 | 0.117 | 0.100 | 286 |
| also minus the experiment's own control | 0.077 | 0.084 | 0.067 | 245 |
| track minus the linear baseline (same-cell tracks) | 0.021 | 0.035 | 0.019 | 123 |

- GC content and mappability alone (12 features) reach 0.403 of the 0.476 on the track (discovery, 10 kb).
- The linear-baseline residual holds 7.9% of track variance at 10 kb (discovery). Sequence explains 2.1% of that, about 0.2% of track variance.
- At 25 bp, sequence explains a median 0.45% of the linear-baseline residual of 45 validation experiments (2.5% after noise correction).
- The exception is H3K9me3: 0.129 of the linear-baseline residual at 10 kb (9 experiments, discovery).
- Pilot model, 45 validation experiments, discovery: with DNA replaced by N the error changes by a median of -0.2% (worse in 21 of 45).
  With the DNA of another window: median +4.2% (worse in 30 of 45). Three targets depend on DNA (up to +183%).
  Confirmation: N, median +0.0% (worse in 23 of 45); another window, median +4.3% (worse in 32 of 45); largest +179%.

## Baseline and noise floor

The cross-cell average alone has a median Pearson correlation of 0.53 to 0.59 with a validation track at 25 bp; the linear baseline 0.71 to 0.77
(45 validation experiments, three discovery chromosomes). On the confirmation chromosomes: 0.55 and 0.61; 0.73 and 0.77.

## Attack

`ATTACK.md`, lead 2. Thresholds: R2 on the linear-baseline residual below 0.05 (observed 0.035); R2 on the track above 0.35 (observed 0.477);
median error change with DNA removed inside -5% to +5% (observed +0.0%).

## Limits

- The feature set is hand-built: GC, CpG, dinucleotides, 4-mers at 1 kb, repeats, mappability, 16 motifs. A deep sequence model can find more.
  The claim is a lower bound on what sequence adds, with a strong linear and small-network probe.
- The linear baseline exists only for experiments in cell types with other tracks. Sparse cell types are not covered.
- The pilot model does not exhaust the sequence. With its own calibration curve removed first, sequence features still explain a mean 4.6% of its
  squared error on discovery (4.7% on confirmation), against 2.1% (1.7%) for the linear baseline; the model's share is larger in 39 of 45 (39 of 45)
  experiments. In absolute terms this is 0.012 of a mean squared error of 0.27, so it does not change the claim. The pilot model's error is 1.3 times the linear baseline's.

## Design choice this bears on

Do not expect a larger sequence encoder to improve dense-input imputation. The value of the DNA input is in (1) the lab-specific response
of conjectures 1 and 2, (2) sparse-input cell types, and (3) H3K9me3. Evaluate any DNA change on input-thinned validation, not on the dense boards.

## Fairness

Analysis result. All features are sequence-derived and usable.

## Code and numbers

`code/seqr2b.py`, `code/seqres.py`, `code/seqres_lvl.py`, `code/dna_abl.py`. `numbers.json`: `*.seq_r2_10kb.r2_median`, `*.seq_r2_1kb.r2_median`,
`*.seq_r2_10kb.var_share_of_track`, `discovery.seq_on_residual_25bp`, `*.seq_on_error_level_controlled`, `*.dna_ablation`, `*.ladder`. Figure: `figs/sequence_r2_by_target.png`.
