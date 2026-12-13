# Design review of the synthetic epigenome generator (t412)

Date: 2026-12-08. Reviewed: `tools/t412/synthgen.py` (version 1, commit 5431ea7f),
`tools/t412/SYNTHGEN.md`, `tests/test_t412_synthgen.py`, the sampler in
`tools/minicandi/dataset.py`, the fair scorer `tools/t412/fastloop/fast_score.py`, the covariate
shift record `cruxvault/results/t406/covshift/COVSHIFT.md`, and the literature digest
`cruxvault/notes/lit_synthetic_training_data.md`. This is a review of the design from the code.
No model was trained and no generator output was compared with real tracks, so every judgment
below is a reasoned expectation, not a measurement.

## Verdict

1. Version 1 would probably hurt imputation on real cells when mixed with real rows. It placed
   synthetic genes at random CpG-rich bins of the real genome, so the same DNA and the same real
   Average pointed to different signal in synthetic cells and in real cells.
2. The cheaper repair is to place the synthetic elements where the training Average has them
   (`--anchor-average`, implemented, off by default). The PI must rule on it, because the
   generator then reads an aggregate of training counts.
3. The cross-assay relations come from a hand-written emission table. They are plausible in sign
   and unverified in size. They need one check against the training rows before any mixed run.
4. Version 1 made assays of one family exact copies, and made two views of one track differ by
   read noise only. Both teach overconfidence. A per-assay and a per-view smooth field now break
   this (implemented).
5. Version 1 tied a random lab effect to each real lab name. That is a fabricated label effect.
   Unmeasured effects are now drawn per view; only measured effects are tied to a label
   (implemented).
6. The mechanistic covariate effects (read length and run type through mappability and pileup
   shape) are the part most likely to transfer. They need calibration on training rows first.
7. Under the fair protocol the blind targets are predicted at the training-typical setup
   (`fast_score.py`, arm F). The synthetic blind-setup views therefore cannot act on the primary
   blind score through the output covariates. They act on correction and on the shifted-setup
   holdout.
8. The fair blind score can move only through better imputation for unseen cells. That path
   depends on items 1 to 3, so the anchor and the emission check come first.
9. The count noise in version 1 was close to Poisson (NB size about 140 per count for a planted
   size of 5). The size is now about 35. The true value must be measured.
10. Expect the gain, if any, at a small synthetic share. The literature digest reports that an
    unfiltered synthetic pool made a production model worse (source 1).

## Question 1: does the synthetic biology transfer?

What the model sees per window: the DNA, the leave-one-cell-out Average, and the other assays of
the cell (`dataset.py`, `average`, `plan`).

Findings on version 1:

- **DNA to signal.** `build_annotation` drew TSSs with weight exp(1.5 z(CpG) + compartment), 8
  genes per Mb. The draw is random, so most real CpG islands get no synthetic gene and most
  synthetic genes sit at bins without a real promoter. In a mixed table the model reads one DNA
  window with two contradictory labels. The model has no input that separates the two row types
  except the donor id (0 for every synthetic row), so it must either average the two answers or
  learn "donor 0 means synthetic layout". 7 of 51 blind targets also have donor id 0 (COVSHIFT.md
  result 5); the fair arm replaces the donor with a real one, so this leak does not reach the
  primary score, and it does reach arm A and arm B.
- **Average to signal.** In a mixed table with the real `average_h5`, a synthetic cell is not in
  the sum, so it reads the full real Average. That Average has peaks at real genes; the synthetic
  target has peaks elsewhere. The Average is the strongest imputation input, and these rows teach
  the model to distrust it.
- **Cross-assay.** `FAMILIES` gives 19 families for 36 tracks. All 14 assays of the `acetyl`
  family had one emission row, so they were identical up to read noise. No assay had variation
  of its own. Imputation inside a synthetic cell was therefore much easier than in a real cell.
  The emission values are not measured.

Is the tie to the real genome good or harmful? The tie to real coordinates is needed: DNA, the
Average and mappability are indexed by position. The harm is the layout that disagrees with the
real layout. Three alternatives:

| option | what it does | judgment |
|---|---|---|
| Anchor the layout to the training Average | elements sit at Average H3K4me3, H3K27ac/H3K4me1, H3K36me3, H3K9me3 | Recommended. DNA, Average and signal agree for both row types. Implemented as `--anchor-average`. Cost: the generator reads an aggregate of training counts |
| Layout from DNA features only, made deterministic | every CpG island is a promoter | Rejected as the only fix. It stays wrong for CpG-poor promoters and all enhancers, and the Average still disagrees |
| Keep the random layout and mark synthetic rows | a synthetic flag in the covariates | Rejected for now. `META_COLUMNS` has no free column; it needs a contract change. A flag also lets the model wall the synthetic rows off, which removes the transfer we want |

With the anchor, a synthetic cell is a random on/off program over real element positions. The
cell-type programs stay synthetic. The open risk is the emission table.

## Question 2: which covariate effects matter?

For the fair blind score: none through the output side (verdict 7). For correction and the
shifted-setup holdout, in order of value:

1. **Read length and run type through mappability** (`mappability`). This is mechanistic, needs
   no label, and is the main physical difference between 36 bp single-end and 100 bp paired-end.
   Weak points: (a) the form `1 - repeat x exp(-(R_eff - 24) / 60)` and the 120 bp mate rescue
   are guesses; (b) k-mer uniqueness is computed inside one chromosome of a three-chromosome
   subset, so a repeat whose other copies are on other chromosomes counts as unique. Calibrate
   on training rows (question 5, step 1).
2. **Fragment extension against true fragments** (`ViewSim`). Single-end rows use one estimated
   extension; paired-end rows use both mates. This changes peak shape at 25 bp. The four length
   classes are adequate. `xcor.err_*` is a guess with a small effect.
3. **Lab signal-to-noise ratio and GC curve.** These are real effects, and version 1 drew them
   at random per lab name. A random draw for "Michael Snyder, Stanford" is the only evidence the
   model would get about that lab in the histone classes (0 broad-histone and 11 narrow-histone
   training rows, COVSHIFT.md result 3), and it is wrong with near certainty. Now: measured
   effects are tied to the label, unmeasured effects are drawn per view. The model then learns
   that a view pair can differ in signal-to-noise ratio and GC slope without a label cue, which
   widens its predictive distribution instead of biasing its mean.
4. **Platform.** Same treatment as lab. Low priority.

Views of one synthetic track give the only cross-setup pairs of one biosample that the training
data can hold, because real augmentation arms cannot reach 100 bp paired-end. That is the
strongest argument for the generator. Its value depends on step 1 of question 5.

## Question 3: calibration

- **Count dispersion.** Units per bin are NB; a count sums the units of about 7 bins (180 bp /
  25 bp). Version 1 also drew each of 4 length classes with the full size. Arithmetic: 4 classes
  x 7 bins x size 5 = 140, so the counts were close to Poisson. The classes now share the size
  (4 x size/4), which gives about 7 x 5 = 35 per count. Neither value is measured.
- **Halves.** `pr1`, `pr2` are binomial halves. That matches real pseudoreplicates exactly.
  Same-view pairs (kind 3) are safe.
- **View pairs (kind 2).** In version 1 two views shared one noise-free signal, so the target
  was predictable to Poisson precision after the covariate effect. Two real experiments on one
  cell type differ far more. A model trained on such pairs learns a too-narrow NB for correction.
  The per-view field (`view.rep_jitter_sd`, default 0.2, a guess) adds that spread.
- **Imputation (kind 1).** The per-(cell, assay) field (`signal.assay_jitter_sd`, default 0.3, a
  guess) gives each assay variation that no other assay explains.
- **Duplicates.** The `nodedup` arm adds Poisson(0.1 x units). Real duplicates rise with local
  signal faster than that. The QC columns are not model inputs (`qc_on_input` false in
  `fastloop/base_config.json`), so this is low priority.
- **Risk that remains.** A wrong dispersion in synthetic rows moves the learned dispersion in
  proportion to the synthetic share. Gate the share on real validation calibration, not only on
  correlation.

## Question 4: ablation ladder beyond the five mixes

All runs in the fast loop (chr1, chr8, chr21), scored with arm F on validation, the
shifted-setup holdout, and the three axes. Rungs, each changing one thing:

| rung | tables | question it answers |
|---|---|---|
| 0 | original + augmented, 2 seeds | the baseline and its seed noise |
| 1 | + anchored synthetic at cell share 0.1, 0.25, 0.5 (`merge --syn-frac`) | is there a useful share at all |
| 2 | rung 1 best share, unanchored layout | does the layout conflict hurt (question 1) |
| 3 | rung 1 best share, `--biology shifted` | is the gain from covariate contrasts alone; biology is uninformative |
| 4 | rung 1 best share, `--biology single` | the same without teaching "other assays are noise" |
| 5 | rung 1 best share, `--views 1` | is the gain from biology alone; no view pairs |
| 6 | rung 1 best share, 2nd seed of the generator and of training | is the gain above seed noise |

Reading: rung 3 or 4 equal to rung 1 means that the biology adds nothing and the cheap
covariates-only generator is enough. Rung 5 equal to rung 1 means that the view pairs add
nothing. Rung 2 below rung 1 confirms the anchor. That is 9 training runs beyond the five mixes.

## Question 5: which measured statistics calibrate which parameters first

`cruxvault/results/t412/covstudy/priors.json` did not exist at review time. Order:

1. **Coverage in low-uniqueness bins against unique bins, by read length and run type**
   (training rows, per class) -> `genome.map_lambda_bp`, `genome.pe_rescue_bp`,
   `genome.map_floor`. First, because it is label-free and is the blind shift itself.
2. **Spread between two experiments (or two biological replicates) of one cell and assay, above
   the Poisson part** -> `view.rep_jitter_sd`; **dispersion of counts around a smooth local
   mean** -> `nb_size.<assay>`. These set calibration.
3. **Cross-assay correlation matrix inside training cells (25 bp and 1 kb)** -> a gate, then
   `emission.<assay>.<component>` and `signal.assay_jitter_sd`. Generate 8 cells, compute the
   same matrix, and refuse a mixed run when the two disagree in sign or by a large margin.
4. **FRiP-like signal share and peak width per assay** -> `signal_frac.<assay>`, `width.<assay>`.
5. **Per-lab GC slope and signal-to-noise ratio, for labs with training rows in the class** ->
   `lab.<lab>.gc_lin`, `.gc_quad`, `.snr`. A lab without training rows in a class stays
   unmeasured and is drawn per view.
6. Depth and fragment length are already measured.

## Ranked plan

| rank | item | axis | cost | state |
|---|---|---|---|---|
| 1 | Anchor the layout to the training Average | imputation, blind | low | implemented, off by default, needs the PI's ruling |
| 2 | Unmeasured lab and platform effects per view, measured ones per label | correction | low | implemented |
| 3 | Per-assay and per-view biological variation | calibration, imputation | low | implemented, defaults are guesses |
| 4 | NB size shared by the length classes | calibration | low | implemented |
| 5 | Controls `--biology shifted` and `single` | ablation | low | implemented |
| 6 | Blind views with an empty antibody (share 0.7) | correction | low | implemented |
| 7 | Cross-assay correlation gate against training rows | imputation | medium, needs Fir | not done |
| 8 | Calibrate mappability on training rows | correction | medium, needs the covariate study | not done |
| 9 | k-mer uniqueness against the whole genome, not one chromosome | correction | medium | not done |
| 10 | Synthetic assay panels matched to the training and blind panels | imputation | low | not done |
| 11 | A synthetic flag in the covariates | all | high, contract change | not recommended now |

## What changed in the code

- `build_annotation(..., anchor)`, `load_anchor`, `generate(anchor_average=)`, CLI
  `--anchor-average`.
- `view_effects` replaces `lab_effects`; the effects of each view are columns of
  `synthgen/setups.tsv`; `priors_used.json` no longer has an `effects` key.
- `_jitter`; priors `signal.assay_jitter_sd`, `view.rep_jitter_sd`, `signal.jitter_scale_bp`,
  `anchor.power`, `setup.blind_antibody_unknown_frac`.
- `ViewSim`: `nb_size / K` per length class.
- `generate(biology=)`, CLI `--biology {planted, shifted, single}`.
- Output for a given seed differs from version 1. Any version 1 output must be regenerated.
- `tools/t412/synthgen_job.sh` was outside this review's files. It does not pass
  `--anchor-average` or `--biology`.

## Not checked

- No real count was read. The claims about real data are from metadata records and from general
  knowledge of ChIP-seq.
- The default values of the two jitter priors and of `anchor.power` are guesses.
- The anchor was tested on a tiny synthetic genome only.
- With the `panel` mask scheme, a real cell would copy the missing-assay pattern of a synthetic
  cell. The fast loop's `base_config.json` does not set `mask_scheme`, so the default `uniform`
  applies (`dataset.py` line 283) and this does not occur there.

**TL;DR:** Version 1 had three defects that would teach wrong relations: a gene layout that
contradicts the real DNA and Average, fabricated effects tied to real lab names, and assays and
views that were noise-free copies of each other. All three are repaired in code, with tests. The
layout repair reads the training Average and is off by default until the PI rules. Before a mixed
training run, check the synthetic cross-assay correlations against training rows and calibrate
mappability from the covariate study.
