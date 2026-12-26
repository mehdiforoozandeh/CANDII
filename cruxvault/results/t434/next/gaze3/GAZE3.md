# Third data gaze: DNA sequence and public annotations against the signal tracks and the model's errors

Date: 2026-12-25. Cluster: Solar. Branch: `exp/t434-gaze3`. Every number is in `numbers.json`; the key is given in each conjecture file.
Everything below is a conjecture, not a finding. The pilot model is small (about 1 million parameters) and was trained on chr1 only.

## The question

The model has two inputs: signal tracks and DNA. The DNA input has not helped so far. This gaze looked at the sequence and at public annotations
to learn (1) why, (2) where errors line up with sequence, (3) which sequence classes change how tracks inform each other, and (4) if
mapping artifacts are left in the data. The aim was leads that change a design choice.

## Set-up in one paragraph

367 measurements (321 training, 46 validation; 52 cell types; 35 assay types) at 25 bp. Fits used chr1. Discovery tests used chr8 and chr21.
Confirmation used chr10 and chr19, opened once, after `ATTACK.md` was committed (three commits, one per wave; the third wave reverses a decision of the second, in the open).
The baselines are the cross-cell average and a linear baseline (ridge on the other tracks of the same cell). `census.md` has the details.
`leads.tsv` lists the 20 looks of the discovery step, about 6,300 tests. The corrected threshold is p < 7.9e-6.

## Conjectures

| # | conjecture | effect on confirmation | baseline or noise floor | n | design choice |
|---|---|---|---|---|---|
| 1 | The two largest labs differ in GC response; sequence predicts the difference | GC correlation Ren +0.31, Bernstein -0.29; difference over cell types 0.66, p = 3.8e-7; GC adds +0.078 R2 at 1 kb to the cross-cell average | 0 under no lab effect; own control adds +0.050 | 114 and 81 experiments; 9 and 17 cell types | give the decoder the lab (or a per-experiment GC-response scalar) |
| 2 | With no same-cell inputs, the pilot model uses DNA to remove that lab-specific GC response | DNA removed: lab difference in GC tilt +0.85 +/- 0.18 (discovery +0.98 +/- 0.21); error up in 27 of 45, median +4.0% | with DNA: -0.23 +/- 0.17 | 23 and 12 validation experiments | judge the DNA input on input-thinned validation; a few sequence-derived tracks may do the same work |
| 3 | Sequence is redundant once same-cell tracks are known | sequence R2 0.477 on the track, 0.035 on the linear-baseline residual (10 kb); DNA removed: median error change +0.0% | GC and mappability alone give 0.40 of the 0.48 | 286 and 123 experiments; 45 validation experiments | do not grow the sequence encoder for the dense boards |
| 4 | At equal signal level, CpG islands carry about twice the excess error, for the pilot model and the linear baseline alike | 1.86 [1.55, 2.24] and 1.89 [1.62, 2.20]; paired ratio 0.99 | 1 | 45 validation experiments | a raw error map at promoters is not evidence of a decoder weakness |
| 5 | The best mix of other tracks differs at CpG islands and TSS | error drop 7.2% inside islands, 11.7% next to TSS, about 1% genome-wide | random classes: -0.01% to -0.03% | 45 validation experiments | let sequence gate the cross-track mixing instead of adding a sequence-only term |

All five are usable under the fair-data rule: they need the hg38 sequence, sequence-derived annotation, and the recorded lab of an experiment.
One layer is external data and was used for analysis only: the ENCODE candidate regulatory elements. It added nothing beyond the GC class.

Files: `conjectures/1-lab-specific-gc-response.md`, `conjectures/2-dna-input-removes-lab-gc-response-when-inputs-are-absent.md`,
`conjectures/3-sequence-is-redundant-with-same-cell-tracks.md`, `conjectures/4-cpg-island-excess-error-is-not-model-specific.md`,
`conjectures/5-mixing-weights-differ-at-promoters.md`.

## How the conjectures fit together

Sequence explains about half of a track at 10 kb, and nearly all of that is shared by every cell type (conjecture 3). The part of the remainder
that sequence still predicts is mostly a lab effect: the Ren and Bernstein libraries respond to GC content with opposite relative signs, and their
controls do too (conjecture 1). The other tracks of the same cell and lab carry the same effect, so a model with dense inputs does not need the DNA
for it. With no same-cell inputs the pilot model does need it: with the DNA removed, the lab difference comes back in its residual
(conjecture 2). This is the one place where the DNA input was seen to do work, and the work needs GC content, not motifs.
At promoters the error is high for a different reason: the target itself is harder there, for a linear baseline as much as for the model
(conjecture 4), and the best way to combine tracks changes there (conjecture 5).

![GC correlation by lab](figs/gc_correlation_by_lab.png)
![Sequence R2 by target](figs/sequence_r2_by_target.png)
![Transfer of the sequence-predicted component](figs/sequence_bias_transfer_by_lab.png)
![Excess error by region at matched level](figs/excess_error_by_region_level_matched.png)

## Dead leads

- Mapping artifacts (question 4): blocks with low mappability, segmental duplication or satellite repeats are 8.0% of 1 kb blocks on the confirmation
  chromosomes and hold a median 2.0% of each track's top-1% signal blocks. No class to mask.
- Bias of the linear baseline by annotation class: 5,759 class-by-assay-group tests, no hit after correction; every bias is below 0.05 transform units.
- Repeat classes at matched level: excess error in L1 is 0.90 to 0.92 times that of non-repeat bins. No repeat-specific weakness.
- Lab-specific GC tilt left in the pilot model's residual with full inputs: Ren -0.20 +/- 0.12, Bernstein +0.08 +/- 0.10 (discovery). Null.
- DNA used to memorize the training chromosome: ablation on chr1 gives a median change of +1.2%. Null.
- Sequence-predictable error of the pilot model beyond its calibration curve: real (larger than the linear baseline's in 39 of 45 experiments on
  confirmation) but 0.015 of a mean squared error of 0.33. Too small to explain why the pilot model is worse than the linear baseline.
- Conservation and CTCF-motif classes as gates for cross-track mixing: gain 0.4% or less.

## Not done

Replication timing, A/B compartments and phyloP were not downloaded. Oriented profiles at CTCF motifs and TSS (`code/anchor_profile.py`) were written and not run.
H3K9me3 by repeat family was not examined beyond the null of the stratified test. Four motifs were not found by name. The second seed of the pilot model was not used.

## Limits that apply to all of it

- One pilot model, one seed, chr1 training. Each model statement needs the full model before it is a finding.
- Experiments of one cell type are not independent. Where the claim allows, the test is over cell types (conjecture 1).
- Lab and cell-type set are confounded except for two cell types.
- The discovery and confirmation chromosomes share the fits from chr1.

## Decisions taken during the run (2026-12-25)

- Cross-cell average and linear baseline as the two baselines; options were the cross-cell average alone or the earlier gaze's baseline with principal directions. Reason: the linear baseline is the fair stand-in for "the other tracks are known".
- Pilot model seed 0 only; the second seed's prediction job was stopped part-way. Reason: no planned analysis used it, and it held 6 CPUs and the GPU.
- UCSC GENCODE V44 tables in place of the EBI GTF. Reason: the EBI download failed.
- Confirmation in three waves in place of one. Reason: two tests (level-controlled sequence on error; input thinning) were designed after the first wave was written. Each wave's conditions were committed before its job was submitted.
- The second interaction job ran the same targets in reverse order to halve the wall time; `collect.py` merges the two outputs by track.
- No package was installed. No dataset left Solar. Decisions are logged here and not in the repository's `DECISIONS.md`, because that file has uncommitted edits in another worktree.

## Resources

40 Solar jobs, 38.1 allocated CPU-hours, one GPU job of 1.6 hours. Disk: 24 GB under `/project/compbio-lab/mfa76/gaze3` (limit 60 GB). No job is still running.

## Reproduction

`code/` holds every script. `JOBS.tsv` lists the Solar jobs. `downloads.tsv` lists the public files with checksums. Order: `cache.py`, `annot.py`, `ladder.py`,
then the analysis scripts named in `leads.tsv`, then `collect.py` (builds `numbers.json`) and `figs.py`.

**TL;DR:** The sequence carries little that the other tracks of the same cell do not already carry, with one exception that matters for design.
The two largest labs differ in their response to GC content, their controls show it too, and the pilot model removes this difference with its DNA input when
same-cell inputs are absent. All five conjectures held on chr10 and chr19 under conditions written in advance. The next experiment is on the full model, with
input-thinned validation: (1) add the lab to the decoder's covariates, and (2) replace or supplement the DNA encoder with GC, CpG and mappability tracks. Growing the sequence encoder for the dense boards is not supported by this evidence.
