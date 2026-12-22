# Second gazing session: which miniCANDI variants are worth a full-scale training

Date: 2026-12-22. Branch `exp/t434-gaze2` (cut from `origin/exp/t434-final-recipe`). Cluster: Fir,
login node only, no SLURM job, 0 CPU-h of the 200 CPU-h cap. No blind signal value was read: blind
rows were read as metadata only (cell, assay, run type, read length, depth, lab, platform).
Validation tracks were read for diagnosis. Nothing was fitted on a scored experiment.

This session complements `../gaze/GAZE.md` (statistics of the counts). It looks at three things
that the first session did not: (1) the scored task of each board against the training task,
(2) the error of the final model against the neighbor-cell ridge by assay, by input count and by
genomic scale, (3) the loss curves of the final runs.

Every number below is in `tables.md` or `fir_metadata_output.txt` in this folder. Each evidence
block names the script (`code/`) that made it. A statement marked **guess** has no measurement.

## Terms

- **Model alone**: the mean of the three final train-only models (`final_mm_nd_trainonly`, seeds
  0, 1, 2), with no blend.
- **Ridge**: the neighbor-cell ridge regression of the recipe. **Blend**: the recipe's mix of both
  at model share 0.25.
- **Input assays** of a target: the assays of the same cell type that the model can read when it
  predicts the target, i.e. the non-control training experiments of that cell type (training plus
  validation experiments for a blind target).
- **Core marks**: H3K4me3, H3K4me1, H3K27ac, H3K27me3, H3K9me3, H3K36me3. They are the only
  histone marks on the blind boards.
- **r**: Pearson correlation. **Rendered space**: the signal track of the board (minus log10 of a
  p-value), 25 bp, chr1 + chr8 + chr21. **Count space**: arcsinh of (count / track mean) on block
  sums, the transform of the first session, same three chromosomes (chr21 from bin 400,000).
- **Ceiling**: the r that a perfect predictor reaches against the pooled track, from the two read
  halves of the experiment (Spearman-Brown).
- **SE**: standard error over experiments.

## Ranked table of variants for full-scale training

The four variants already queued (peak weighting, linear cross-assay skip, coarse loss plus
multi-scale inputs, extra baseline seeds) are not in the table. "Composes" means with those three
changes. No variant needs a GPU: one baseline training took 3.7 h of wall time on CPU
(`log.jsonl`, `wall_seconds` 13,487 at 160,000 windows), so a variant that costs 4 to 16 times
more per window still fits a CPU job. A GPU only shortens variant 1.

No lead of this session has strong evidence. The order below weighs (1) how secure the
observation is, (2) whether the change was ever trained, (3) the risk of the run.

| rank | name (mine) | the one change | observation that motivates it | expected effect, and board | effort; laptop tonight? | risk for an unattended run | composes | GPU |
|---|---|---|---|---|---|---|---|---|
| 1 | Long context | `context_bins` 4096 (102 kb) with `n_levels` 5, both existing config keys; same parameter budget. | Conjecture 3: at 100 kb blocks the ceiling is 0.999 and the model reaches r 0.875; on long-domain marks the gap of the model to the ridge grows from +0.028 at 25 bp to +0.062 at 5 to 25 kb. 33 of 51 blind targets are broad histone marks. Never trained (`../EVIDENCE.md` A6 lists it as untested). | **Guess**: better broad marks on all four boards, most on the blind boards. | 1 to 2 h (two configs, a check of the prediction tiling at the new length). Yes. A laptop check already passed: one forward and backward step at 4096 bins and 5 levels on a synthetic batch, finite loss and gradients, 963,422 parameters at the same budget (baseline 993,615), 4 times the baseline time per window (`code/ctx_check.py`). | Medium. 4 times the memory and time per window; never trained at this length. Queue it with `batch_size` 2 at the same `windows_seen`, and a second copy at `context_bins` 2048. | Yes; it is the natural partner of the queued coarse loss | Optional |
| 2 | Long context + coarse loss | Variant 1 with the queued coarse-loss and multi-scale-input keys. | Conjecture 3, limits: the two candidate causes of the coarse-scale error are the window and the 25 bp loss. One run with both separates "neither" from "either". | **Guess**: as variant 1. | 0.5 h after variant 1. Yes. | As variant 1. | It is a composition | Optional |
| 3 | Core-assay specialist | Loss weight 1 on the 8 blind assays (6 core marks, DNase-seq, ATAC-seq) and the control, a small weight (0.1) on the other 27 assays, which stay as inputs. | Conjecture 2: the blend's gain on validation sits in assays that are not on the blind boards (+0.055, 24 of 24) and is +0.010 (SE 0.011) on the core marks; the model reaches 0.725 of the ceiling on core marks against 0.849 on the others. | **Guess**: better blind boards; worse validation board on the 24 other-assay experiments. | 2 to 3 h (a weight map beside `loss_assay_weight` in `losses.py` of the holiday branch, one unit test). Yes. | Low to medium. Equal assay weights gave +0.011 and -0.013 in two seeds (`../noneighbour/RESULT.md`), so 3 seeds are needed. | Yes | No |
| 4 | Blind-task model | Variant 3 plus the blind input profile as training mask in half of the windows (`mask_scheme: profile`, the keys of `tools/minicandi/configs/t406/combo_w2x_ext_sparse_dropout.json`). | Conjecture 1 (on record since t406): 43 of 51 blind targets have at most 3 input assays. The mask alone was trained once on the older recipe and was a tie on the thinned validation set (-0.002 [-0.010, +0.009], one seed, crux t407). It was never combined with a loss on the blind assays only, and never scored on a blind board. | **Guess**: better blind boards if the two parts interact; the mask alone is not recommended again. | 0.5 h after variant 3 (the mask is config only and has its own test). Yes. | Low to medium. | Yes | No |
| 5 | Average-input dropout | In training, with probability 0.3, the cross-cell Average input of the target is hidden. | Conjecture 5: the nearest other cell type of a blind cell type has DNase-seq r 0.63 (median, corrected for track noise) against 0.88 for a validation cell type. The effect of this distance on accuracy was not found on validation (p 0.33, 15 experiments), and Max's "reference dropout 0.3" on the full CANDI was a tie (-0.004). | **Guess**, weak: better blind boards; a small loss on validation. | 2 h. Yes. | Low. | Yes | No |
| 6 | Request dropout | In training, with probability 0.3, the output-side run type, read length, lab, platform, antibody and donor of a target are replaced by a learned "unknown" value; the blind request then uses "unknown" for every covariate that training does not cover. | Conjecture 4 (on record since t406): 48 of 51 blind targets are out of the training range on read length, lab or platform. Requests with training-typical covariates were tested at prediction time and did not help; a trained "unknown" value was never tested. | **Guess**: smaller height errors on the blind boards. | 3 to 4 h (`covariates.py`, the request builder of the recipe, tests). Tonight only if nothing else is built. | Medium. It changes the request path of prediction, so the scoring chain must be smoke-tested. | Yes | No |
| 7 | Larger model, longer training (GPU) | 4 times the parameters, 4 times the windows. | Look 1: no evidence for it. Train and held-out loss are equal (1.13 and 1.15), and the held-out loss fell by 0.002 in the last 25% of the steps. A 4.0 M parameter model was already a tie. | None expected. Listed because the PI offered GPUs. Use it only together with variant 1. | 0.5 h. Yes. | Low. | Yes | Yes |

My recommendation for the queue, in priority order: variant 1 (3 seeds at 4096, 1 seed at
2048), variant 2 (3 seeds), variant 3 (3 seeds), variant 4 (3 seeds), then 5 and 6 with 2 seeds
each. All train-only and train-plus-validation, as the queued variants. Variant 7 only as
"1 + 7".

Two readings to add to the scoring of every holiday variant, at no training cost: (1) the
core-mark subset of the validation board (18 experiments), beside the full mean; (2) the thinned
validation set of t406 (`cruxvault/results/t406/sparse/`, inputs cut to the blind profile).
Variants 3 and 4 cannot be judged without them, because the plain validation board does not
contain the blind task.

## Conjecture 1 (on record since t406; restated with the final tables). The blind boards test imputation from one or two input assays, and the validation board does not

**Status.** Not new. `cruxvault/results/t406/DIAGNOSIS.md` ("Blind, descriptive") and hypothesis
h102 hold it. I found this only after my first draft had ranked it first; the rank was changed.

**Evidence, measured here** (`code/meta_blind.py`, `code/avail.py`; output in
`fir_metadata_output.txt`, `avail.tsv`; metadata columns of
`fir:/scratch/mforooz/t434/holiday_blind/tables/eic_v1_7_acc34of34_blind_t434_cap50M/measurements.tsv`).

| quantity | validation (45 targets) | blind (51 targets) |
|---|---|---|
| input assays per target: minimum / quartile / median / quartile / maximum | 2 / 6 / 11 / 18 / 25 | 1 / 1 / 1 / 2 / 11 |
| targets with at most 3 input assays | 6 | 43 |
| targets with 10 or more input assays | 23 | 2 |
| most frequent input sets (blind) | | DNase-seq only: 22; DNase-seq and H3K4me3: 14; H3K27ac only: 7 |
| cell types that hold the target assay: minimum / median / maximum | 3 / 11 / 34 | 4 / 21 / 37 |
| assays on the board | 23 | 8 |

Under the mask of the final config (`mask_scheme` uniform, each track hidden with probability
drawn from 0.2 to 0.8), a simulation over the 51 training cell types gave the share of imputation
targets with 0 / 1 visible assays of the same cell: 0.15 / 0.13 when cell types are drawn
uniformly and 0.03 / 0.06 when tracks are drawn uniformly. The simulation is mine; the sampler
was not run.

**What the record already tested.** (1) Validation targets re-predicted with inputs thinned to
the blind profile: median genome-wide correlation 0.599 to 0.556, a drop of 0.042; the
pre-registered expectation of h102 was at least 0.08, so h102 was recorded as refuted
(`cruxvault/results/t406/sparse/sparse_summary_val.tsv`). (2) One training with the blind profile
as mask in half of the windows (crux t407): -0.002 [-0.010, +0.009] on the thinned validation
set, a tie (`cruxvault/results/t406/ORCHESTRATE_PLAN_AND_LOG.md`, 2026-12-08). (3) The thinning
test of the masking lead: count correlation at 800 bp 0.833 with all inputs, 0.814 with the core
marks only, 0.762 with none.

**Limits.** Thinning explains 0.042 of the blind gap of 0.110 that t406 measured. The rest lies
in the blind targets themselves: conjectures 2, 4 and 5 are three candidates for it.

**Follow-up.** Score every holiday variant on the thinned validation set of t406. No training
variant follows from this conjecture alone (variant 4 combines it with conjecture 2).

## Conjecture 2. The gain of the neighbor blend on validation may come from assays that the blind boards do not have

**Claim.** On the six core marks the model alone ties the ridge on validation. The blend's gain
is carried by 24 experiments of other histone marks and by DNase-seq.

**Evidence** (`code/rows_gap.py`, `code/strata.py`; input `rows_val.tsv.gz` of
`origin/exp/t434-proto-render`, rendered space, 45 validation experiments; `tables.md` section
strata).

| group | n | r model alone | r ridge alone | r blend | blend minus model (SE) | blend better in | ridge minus model (SE) |
|---|---|---|---|---|---|---|---|
| all validation | 45 | 0.577 | 0.616 | 0.618 | +0.041 (0.008) | 40 | +0.039 (0.010) |
| core marks | 18 | 0.530 | 0.531 | 0.539 | +0.010 (0.011) | 13 | +0.001 (0.014) |
| other histone marks | 24 | 0.608 | 0.663 | 0.663 | +0.055 (0.009) | 24 | +0.056 (0.011) |
| DNase-seq | 3 | 0.616 | 0.756 | 0.733 | +0.117 (0.028) | 3 | +0.140 (0.047) |

The gap between blend and model has a Spearman correlation of -0.48 with the count of training
cell types that hold the assay (45 experiments). The largest gains are in rare acetylation marks
of rich cells (H2BK12ac +0.18, H4K8ac +0.11, H4K91ac +0.10, H2BK5ac +0.09 in r).

Second method, count space, no rendering (`code/scale.py`, `code/scale_sum.py`, 42 experiments):
ridge minus model at 25 bp is +0.024 (SE 0.021) on 17 core-mark experiments and +0.025 (SE 0.012)
on 22 other-mark experiments. In count space the two groups do not differ at 25 bp, so the
rendered-space split is partly a rendering effect. At 1 kb and above the core marks show a gap of
+0.040 to +0.043 (SE 0.022 to 0.024). The second method therefore supports "small and uncertain
on core marks", and does not support "zero".

A related fact: the model alone reaches 0.725 (SE 0.034) of the ceiling on core marks and 0.849
(SE 0.020) on the other marks at 25 bp in count space (`code/ceil_by_inputs.py`). The core marks
are the hard part, and they are the whole blind board.

Third method, on record (`origin/exp/t434-next-noneighbour`, `noneighbour/by_group.tsv`, rendered
space, older tables, 43 experiments): ridge minus model in r is +0.070 for assays held by 5 or
fewer training cell types (13 experiments) and +0.009 for the others (30); +0.053 in cell types
with more than 12 training assays (21) and +0.003 in the others (22). The record therefore
already shows where the gain sits. New here: the two strata with no gain are the blind board's
kind of target (core marks, cell types with few assays).

**Limits.** 18 core-mark experiments; the SE allows a true gain of up to about +0.03. The ridge
used in count space is the one fitted on the three scored chromosomes (`ridge3/full`), not the
stored genome-wide ridge. Three DNase-seq experiments only.

**Follow-up.** Report every holiday variant on the core-mark subset of the validation board
beside the full mean (no new job; the rows exist per experiment). New data: none. Wet-lab: none.

## Conjecture 3. The model may lose most to the ridge at 5 to 25 kb on long-domain marks, and its coarse-scale error is far above the noise

**Claim.** The error of the model alone is not bin-level noise. A large part is coherent over 25
to 100 kb, where the data are almost noise-free, and on marks with long domains a regression
that reads one position at a time beats the model most at these scales.

**Evidence** (`code/scale.py`, `code/scale_sum.py`; truth counts from the first session's cache,
model cores `fir:/scratch/mforooz/t434/final/cores/final_mm_nd_trainonly/seed{0,1,2}/val`, ridge
`fir:/scratch/mforooz/t434/proto/render/ridge3/pred/full`; 42 validation experiments, 3 skipped
because the ridge file lacks a chromosome).

| block | ceiling r | r model | r ridge | ridge minus model, all (SE) | same, long-domain marks, n = 16 (SE) | same, narrow marks, n = 20 (SE) | residual variance kept, model | same, read-half difference |
|---|---|---|---|---|---|---|---|---|
| 25 bp | 0.803 | 0.637 | 0.668 | +0.031 (0.014) | +0.028 (0.011) | +0.027 (0.020) | 1 | 1 |
| 200 bp | 0.862 | 0.694 | 0.729 | +0.035 (0.014) | +0.039 (0.013) | +0.028 (0.020) | 0.730 | 0.632 |
| 1 kb | 0.942 | 0.783 | 0.822 | +0.039 (0.014) | +0.055 (0.016) | +0.026 (0.018) | 0.398 | 0.200 |
| 5 kb | 0.983 | 0.839 | 0.878 | +0.040 (0.012) | +0.062 (0.018) | +0.024 (0.014) | 0.252 | 0.045 |
| 25 kb | 0.995 | 0.863 | 0.901 | +0.038 (0.012) | +0.062 (0.019) | +0.022 (0.013) | 0.183 | 0.0095 |
| 100 kb | 0.999 | 0.875 | 0.910 | +0.035 (0.012) | +0.056 (0.020) | +0.022 (0.014) | 0.140 | 0.0025 |

Long-domain marks: H3K9me3, H3K27me3, H3K36me3, H3K79me1, H3K79me2, H4K20me1. "Residual variance
kept" is the variance of block means of the 25 bp residual over the 25 bp residual variance;
white noise would give 0.00025 at 100 kb. The model's window is 25.6 kb (`context_bins` 1024) and
its coarsest token is 400 bp (4 levels).

What the coarse error is not (`code/scale2.py`, `code/scale2_sum.py`):

- It is not a cell-level field such as copy number. The 100 kb residuals of two validation
  experiments of the same cell type and different assays have a mean correlation of -0.03 (26
  pairs).
- It is partly an assay-level pattern: same assay, other cell type: +0.15 for the model and
  +0.08 for the ridge (30 pairs; quartiles -0.04 to +0.36).
- It is mostly shared with the ridge: the residuals of model and ridge correlate 0.83 to 0.91.
  So most of it is information that neither predictor has.

Second method, on record, rendered space (`noneighbour/by_group.tsv`): ridge minus model in r at
25 bp and at 1 kb is +0.034 and +0.041 for the 6 repressive-mark experiments, +0.009 and +0.012
for 13 broad active, +0.008 and +0.013 for 12 sharp active. The direction agrees (larger at 1 kb
in every group); the size is smaller than in count space. On record too: the model's prediction
is smoother than the truth (autocorrelation half-width 28 bins against 9 on the blind tracks,
`cruxvault/results/t406/DIAGNOSIS.md`), and position inside the 25.6 kb window does not change
the 25 bp accuracy (0.7192 near a window boundary, 0.7181 elsewhere).

**Limits.** The second method gives a smaller effect, so the confidence is low to moderate. The
ridge beats the model at coarse scale without any context, so the window length
is not proven to be the cause; a short window is one candidate cause, and the loss (25 bp
likelihood only) is the other, which the queued coarse-loss variant tests. The shared residual
(0.83 to 0.91) caps the gain of any architecture change. Count space, not the board's measure.

**Follow-up.** Computation: variants 1 and 2, and read the queued coarse-loss variant by mark group at
1 kb and 25 kb, not only at 25 bp. New data and wet-lab: none.

## Conjecture 4 (on record since t406; restated with the final tables). The blind request lies outside the covariates that training covers (metadata only)

**Evidence** (`code/meta_blind.py`).

| quantity | training (267 non-control) | validation (45) | blind (51) |
|---|---|---|---|
| paired-end | 26 | 2 | 44 |
| read length 100 or 101 | 5 | 0 | 48 |
| lab of M. Snyder | 5 | 0 | 48 |
| sequencing platform OBI:0002049 | 6 | 1 | 51 |
| broad histone / narrow histone / accessibility | 91 / 138 / 38 | 19 / 23 / 3 | 33 / 12 / 6 |
| training experiments with the target's assay class and run type, median over targets | | 84 | 2 |
| targets with none of these from the same lab | | 0 | 35 |
| targets with at most 4 training experiments of the same assay and run type | | 10 | 42 (20 with none) |

**Status.** Not new: `cruxvault/results/t406/covshift/COVSHIFT.md` holds it (48 of 51 blind targets
out of the class training range on read length, lab or platform), and `proto_height` found that
the model memorised the covariates of the 5 paired-end histone experiments. The counts above are
the same fact on the final tables. Two details are added: 20 blind targets have no training
experiment of their assay and run type, and 65% of the blind board is broad histone against 42%
of validation.

**Limits.** Metadata only. The recipe's standard request already replaces lab and platform by the
class-typical value; run type and read length stay the target's own.

**Follow-up.** Variant 6.

## Conjecture 5. The blind cell types may be further from every other cell type than the validation cell types are

**Evidence** (`code/cellsim.py`, `code/cellsim_check.py`; training-role DNase-seq tracks only,
chr8, 1 kb blocks, count space; 34 cell types hold a DNase-seq track).

| quantity | blind cell types (9 with DNase-seq) | validation cell types (13) |
|---|---|---|
| r of DNase-seq with the nearest other cell type, median | 0.576 | 0.804 |
| the same after division by the split-half reliabilities | 0.629 | 0.880 |
| split-half reliability of the DNase-seq track, median | 0.939 | 0.961 |
| blind below validation, share of the 117 cell pairs | 0.915 | |
| per target: largest DNase-seq r to a cell type that holds the target assay, median | 0.553 (38 targets) | 0.777 (29 targets) |

Attack that it survived: track quality and protocol. All 34 tracks come from one lab; the
reliabilities are close; the difference stays after the noise correction.

Consequence, weak: on validation the r of the model alone rises with the DNase-seq similarity of
the target cell to its nearest relative (Spearman +0.40 over 29 histone experiments; within-assay
centered Pearson +0.52, 15 experiments, 13 cell types; `code/iso_join.py`). A split at 0.75
showed no difference in the plain mean (0.621 against 0.609). On the thinned validation set of
t406, where the model depends more on the Average, the within-assay relation has a permutation
p of 0.42 (15 experiments, `code/iso_sparse.py`). The consequence for accuracy is therefore not
shown; only the distance itself is.

**Limits.** 9 and 13 cell types. One chromosome, one assay as the yardstick. 13 blind targets
have no DNase-seq input and are not covered.

**Follow-up.** Variant 5. Computation: a validation subset "isolated cell types" (C16, C46, C48)
as a second reading of every variant.

## What was looked at and showed nothing

| look | result | source |
|---|---|---|
| Capacity: train against held-out loss of the 3 final runs | Train loss 1.10 to 1.13 and held-out loss 1.150 in the last 10% of the steps: no gap. Held-out loss 1.1526, 1.1526, 1.1522 at 75 to 90% and 1.1511, 1.1503, 1.1499 at 90 to 100%: flat. The model is not overfitting and is not still learning at the final learning rate. This does not support a larger model. | `code/meta1.py` |
| Copy number or mappability, by the mean control fold of a bin | Bins with control fold 1.5 to 3 are 14.6% of bins and 21.7% of the model's squared residual (ridge 21.0%); above 3: 0.07% of bins, 0.17%. No region class carries the error. | `code/scale.py`, control strata |
| The experiment's own control as a coarse predictor | Adding it to the model's prediction raises R2 at 100 kb by +0.039 (SE 0.008), but the sign of the coupling changes per experiment (-0.32 to +0.58). It is the known per-experiment contrast, and it needs the target to fit. | `code/scale2_sum.py` |
| A cell-level coarse error field | Absent (-0.03, see conjecture 3). | `code/scale2_sum.py` |
| Height in rendered space | Reproduced, not new: truth-on-prediction slope 1.32 (median) for the model and 1.34 for the blend; the best affine map per track would lower log squared error by 0.26 for the model, 4 times the gap to the blend (0.062). `proto_render` showed that no per-assay map transfers. | `code/rows_slope.py` |
| Input count against accuracy within core marks | No trend on validation (see conjecture 1, limits). | `code/ceil_by_inputs.py` |

Not looked at, for lack of time or files: GC content, CpG islands and TSS distance as predictors
of the residual (no annotation file was at hand on Fir; the model has its own DNA tower, and a
redesigned DNA encoder was a null); experiment quality (FRiP, NSC) against the residual (the
strength leads cover it).

## Decisions made in this session

| decision | options | choice and reason |
|---|---|---|
| Split of discovery and confirmation | hold out validation experiments; none | None. The 45 validation experiments were all used, and the first session had already opened them. Every claim here is a conjecture; the blind boards are the only confirmation left. |
| Charter with the PI | ask; proceed | Proceeded on the coordinator's brief (the PI is away). |
| Model alone | one seed; 3-seed mean | 3-seed mean of the cores, to remove the seed height lottery from the comparison. |
| Ridge in count space | stored genome-wide ridge; `ridge3/full` | `ridge3/full`: it stores count-space predictions for all 45 targets on the three chromosomes. |
| Compute | SLURM jobs; login node | Login node, one process, each script under 8 minutes and 2 threads. Fir's queue did not start our jobs today. No job was submitted. |
| Python on the login node | build a venv; reuse | `module load python/3.11 scipy-stack` plus `PYTHONPATH` to the existing `/scratch/mforooz/enctest_env` for h5py. No install. |
| Solar pilot of a top lead | run; skip | Skipped. The staged copy on Solar belongs to another agent and was not confirmed complete, and the list had priority. A short pilot of variant 1 at 20,000 windows is the run to make there. |
| Laptop check of variant 1 | skip; run | Ran `code/ctx_check.py` in the candii env (synthetic tables, the final config with `context_bins` 4096 and `n_levels` 5). The data-side keys are not exercised by it. |
| Rank 1 | blind-regime masks; long context | First draft: blind-regime masks. A check of the older record (t406, t407) showed that the mask was already trained once and was a tie, so it left the first rank. Long context is first: it was never trained, it is config only, and two methods agree on the direction. Its evidence is still low to moderate. |
| Accuracy of hidden training libraries against cell isolation | run; drop | Dropped: the store holds 8 such libraries, too few for a test across cell types (`code/iso_train.py`). |

## Files

`tables.md` (all tables), `fir_metadata_output.txt`, `rows_gap.tsv`, `avail.tsv`, `scale.json`,
`scale2.json`, `cellsim.json`, `code/`. On Fir: `/scratch/mforooz/t434/gaze2` (code, logs, out; under 25 files).

