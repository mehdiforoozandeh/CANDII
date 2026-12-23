# Three training-side ideas for miniCANDI, tested as prototypes

Date: 2026-12-22. Branch `exp/t434-proto-train`. Cluster: Fir. CPU used: 516 CPU-h of the
600 CPU-h cap (sacct, all `t434_pt_*` jobs). No blind experiment was read. No step was fitted on
a scored experiment. Every number comes from `rows_c1/`, `rows_lab/` and `summary_c1.tsv` in this
folder (built by `analyze.py`), or from the `run.json` of a run on Fir.

## 1. The answer

No idea passed as a clear win. One arm has a real signal, and the lab check found a lead that
costs no training.

1. **Idea A (multi-scale inputs, coarse loss): does not work.** Four ways of giving the model
   block sums, the coarse loss, and inputs plus loss all tie or lose against an unchanged single
   model. The input pyramid is worse than the noise floor.
2. **Idea B (peak weighting): unclear, with a real signal.** It raised the correlation in both
   seeds (mean +0.012, floor 0.0047), most on DNase-seq (+0.060 and +0.049, floor 0.011). Its
   squared error was worse in one seed (+0.077) and equal in the other (-0.011).
3. **Idea C, depth as an exact multiplier: does not work.** The squared error rose by 0.27 in
   the primary score, and 20 times on DNase-seq.
4. **Idea C, lab conditioning in the trunk: does not work.** It was worse (+0.052), and it used
   the lab label less than the unchanged model does.
5. **Lead from the lab check, no training needed.** The unchanged model already uses the lab
   label. For the 3 of 15 experiments whose recorded lab differs from the lab label that the
   recipe feeds, the recorded lab lowered the squared error in 3 of 3 (by 1.6%, 9% and 14%).
6. **No whole-genome training is recommended from this work.** No combination was trained
   (section 6).

## 2. Method and terms

- **Proxy**: the pilot of `../single/RESULT.md` section 4. Training: the final configuration at
  80,000 windows (`tools/minicandi/configs/t434/next_single/sg_base.json`), same data and length
  as its four baseline seeds on Fir. Scoring: 15 validation experiments (7 narrow histone,
  7 broad histone, 1 DNase-seq), chromosomes 1, 8 and 21 whole, model alone, recipe version 2
  rendering.
- **Primary score**: the mean over experiments of log(squared error / squared error of the
  3-seed baseline ensemble). Every table gives the arm minus the mean of the 4 baseline single
  seeds, so 0 means "equal to an unchanged single model" and a negative value is better.
- **Correlation**: the same difference for the Pearson correlation of the rendered track.
- **Peak error**: the same log ratio for the squared error on the truth's top 1% and top 20% of
  bins.
- **Noise floor**: 2 times the standard deviation over the 4 baseline seeds: 0.034 (primary),
  0.0047 (correlation), 0.058 (top 1%), 0.040 (top 20%). Per class the floors are 0.18 (narrow),
  0.13 (broad) and 0.037 (DNase-seq) for the primary score, and 0.022, 0.022 and 0.011 for the
  correlation. A result inside the floor is a tie.
- **Cost multiple**: floating-point operations of one training window against the baseline
  (`flops_per_window` in `run.json`). Wall time is not comparable: the node speed varied 3 times.
- The trained model has 993,615 parameters (`run.json`).

## 3. Results

Seed 0 for every arm; peak weighting also has seed 1. Class columns: primary / correlation.

| idea | arm | cost multiple | primary | correlation | top 1% / top 20% error | narrow histone | broad histone | DNase-seq (1 experiment) | verdict |
|---|---|---|---|---|---|---|---|---|---|
| A | input channels: running means over 200 bp, 1 kb, 5 kb | 1.002 | +0.010 | -0.0075 | +0.044 / +0.039 | -0.045 / +0.005 | +0.058 / -0.014 | +0.047 / -0.047 | does not work (tie; correlation below the floor) |
| A | input pyramid: block sums at each encoder level | 1.005 | +0.050 | -0.0115 | +0.091 / +0.081 | -0.005 / +0.004 | +0.106 / -0.026 | +0.041 / -0.018 | does not work (worse) |
| A | average-pool shortcut in the encoder, no new input | 1.000 | +0.007 | +0.0023 | +0.030 / +0.022 | -0.036 / +0.010 | +0.045 / -0.007 | +0.035 / +0.013 | tie |
| A | coarse loss on 200 bp and 1 kb block sums | 1.000 | -0.010 | -0.0006 | -0.020 / -0.011 | -0.054 / +0.012 | +0.028 / -0.012 | +0.033 / -0.011 | tie |
| A | input channels + coarse loss | 1.002 | +0.014 | -0.0053 | +0.042 / +0.033 | -0.037 / +0.004 | +0.064 / -0.014 | +0.026 / -0.006 | does not work (tie; correlation below the floor) |
| B | peak weighting, seed 0 | 1.000 | +0.077 | +0.0043 | +0.031 / +0.072 | +0.173 / +0.006 | -0.007 / -0.006 | -0.008 / +0.060 | see mean |
| B | peak weighting, seed 1 | 1.000 | -0.011 | +0.0206 | -0.030 / -0.006 | +0.034 / +0.014 | -0.057 / +0.023 | -0.006 / +0.049 | see mean |
| B | peak weighting, mean of 2 seeds | 1.000 | +0.033 | +0.0125 | +0.001 / +0.033 | +0.103 / +0.010 | -0.032 / +0.008 | -0.007 / +0.055 | unclear: correlation better, squared error not |
| C | depth as an exact multiplier | 1.000 | +0.275 | -0.0267 | +0.268 / +0.274 | +0.122 / +0.017 | +0.041 / -0.008 | +2.980 / -0.462 | does not work |
| C | lab conditioning in the trunk | 0.920 | +0.052 | -0.0112 | +0.059 / +0.064 | +0.046 / -0.014 | +0.066 / -0.008 | +0.001 / -0.017 | does not work (worse) |

Held-out count loss (NB negative log-likelihood on held-out training windows; the only count-space
number this pilot has; comparable only for arms that keep the loss): baseline seeds 1.1594 to
1.1631; input channels 1.1582; input pyramid 1.1599; average-pool shortcut 1.1594; depth
multiplier 1.1627; lab conditioning 1.1610. All are inside or at the edge of the baseline range.
Count CRPS was not computed (decision 9).

Further facts.

- Every model predicts too low in the truth's top 1% of bins: the mean of prediction minus truth
  there is -12.6 to -14.8 signal units for the baseline seeds. Peak weighting moved it to -11.3
  and -12.1. On DNase-seq the baseline is 91 units too low, and no arm changed that (-89 to -94).
- Peak weighting made peaks taller (core height +19% and +10% against the baseline mean). The
  squared error of narrow histone marks follows the height, as in `../single/RESULT.md`: seed 0
  became 43% taller than its own baseline seed and lost; seed 1 became 1.5% taller and tied.
- Depth as an exact multiplier failed on DNase-seq because the log link let the mean grow without
  limit at peaks (core height 20 times the baseline's, correlation 0.18 against 0.65). The arm
  changed two things at once (the link, and depth hidden from the output covariates); it does not
  show which one failed.

## 4. Idea A and the PI's three questions

**The encoder, read from the code** (`tools/minicandi/rungs/unet.py`, `components.py`).

- Input transform: each count becomes a Pearson residual, (count - expected) / standard
  deviation under an NB with the track's flat rate at the experiment's depth, clipped at 30.
  Then a per-track network (1 to 8 to 8 features, one GELU) and a mask step. The 36 tracks x 9
  features are mixed into 25 channels by a 1x1 convolution.
- Four encoder levels. Each is one convolution (kernel 5, group normalization, GELU, residual)
  followed by a downsampling by 2. The resolutions are 25, 50, 100 and 200 bp, and 400 bp at the
  bottleneck, where two attention layers see the whole 25.6 kb window.
- **The downsampling is a learned strided convolution (kernel 2, stride 2). There is no max
  pooling and no average pooling in the count encoder.** Only the DNA branch pools (average, 25 bp).
- The brief named finding f418 as the reason for max pooling. f418 in `cruxvault/` is about
  thinned validation inputs and does not concern pooling. I found no max pooling in
  `tools/minicandi` and no finding about it in `cruxvault/*.md` or `cruxvault/results/t434`.

**The arms.**

| arm | what it does | new parameters |
|---|---|---|
| input channels (the naive form) | per track, the running mean of the visible counts over 8, 40 and 200 bins, as log(1 + fold over the flat rate), added to the 25 bp features | 32 |
| input pyramid | the visible counts summed over 2, 4, 8 and 16 bins (the encoder's own factors), as the Pearson residual of the sum, added to the encoder features at the level of the same resolution | 11,100 |
| average-pool shortcut | no new input: each downsampling also adds the plain average of each pair of positions | 0 |
| coarse loss | NB loss of the 200 bp and 1 kb block sums on the output, weight 1/8 and 1/40, fixed pooled dispersion | 0 |

Deep supervision at the decoder levels was not built (decision 6).

**Answers.**

1. *Do the pooled convolution layers already do the work of multi-scale inputs?* The numbers say
   yes. The Pearson residual is linear in the count, the residual convolutions keep a linear
   path, and a strided convolution can average its inputs. Three ways of handing the model the
   block sums gave +0.010, +0.050 and +0.007 in the primary score (floor 0.034) and -0.0075,
   -0.0115 and +0.0023 in correlation (floor 0.0047). None is a gain.
2. *If so, why would multi-scale inputs help?* They did not help. The data study's gain of 0.03
   in correlation from smoothed inputs was measured on a linear model that sees one bin. This
   model sees 25.6 kb. The hypothesis that pooling destroys the block sum does not apply, because
   the encoder has no max pooling; the average-pool shortcut, which guarantees a block-mean path,
   tied (+0.007).
3. *If they were useful, how should they enter?* Of the three forms, the one closest to the
   convolution design (the pyramid) was the worst (+0.050; broad histone +0.106), and the
   plainest (25 bp channels) tied. So there is no evidence for a level-matched input.

The coarse loss tied at 25 bp (-0.010), as its earlier three-scale version did
(`../../leads/coarse-loss/RESULT.md` section 10). This version differs: no 5 kb term, and the
comparison is against four baseline seeds on the final tables. The earlier rise of 31% to 42% in
the squared error of sharp marks did not repeat (narrow histone -0.054, floor 0.18).

## 5. Idea C: the lab-scramble evaluation

Method: seed 0 of the unchanged model and of the lab-conditioning arm, chromosome 8, 15
experiments, three lab labels on the output side: the class-typical lab (the recipe's request),
the experiment's recorded lab, and another training lab of the same assay class
(`tools.t434.core predict --lab typical|own|swap`). File: `rows_lab/`.

| model | label | primary against the same model with the typical lab | correlation |
|---|---|---|---|
| unchanged | another lab | +0.083 (SE 0.050; up to +0.69 on one H3K4me3 experiment) | -0.045 (SE 0.019) |
| unchanged | recorded lab | -0.017 (3 experiments differ: -0.016, -0.094, -0.145) | +0.005 |
| lab conditioning in the trunk | another lab | -0.002 (SE 0.024) | -0.018 (SE 0.009) |
| lab conditioning in the trunk | recorded lab | -0.007 (the same 3: -0.018, -0.044, -0.037) | +0.001 |

- The unchanged model is not ignoring the lab: a wrong lab label costs 8% in squared error and
  0.045 in correlation. The data study's worry does not hold for it.
- Conditioning the trunk on the pooled covariates made the model less sensitive to the label,
  and worse overall.
- For 12 of the 15 experiments the recorded lab equals the class-typical lab. For the other 3
  the recorded lab was better in both models. This is 3 experiments on one chromosome and one
  seed. It is a lead and not a result.

## 6. Combination

No combination of the best arms was trained. Reasons: (1) no arm passed, so there was no "best
arms" set; (2) the two slow nodes took 96 CPU-h for two trainings, and the cap then held one
more model, which went to the second seed of peak weighting; (3) Fir went offline at the end of
the day. The one combination that was run is inside idea A (input channels + coarse loss): +0.014,
a tie.

## 7. Which board each idea should move

Boards: (1) challenge validation, (2) 2019 blind, (3) corrected blind, (4) our imputation,
correction and calibration board.

| idea | boards it should move | what this pilot says |
|---|---|---|
| A, any form | none expected from these numbers | tie on squared error and correlation; held-out count loss inside the seed range, so no sign for board 4 either |
| B, peak weighting | 1, 2, 3 through the correlation measures and the DNase-seq experiments; a risk for the squared-error measures of narrow histone marks; board 4 unknown (the weighted loss is no longer the plain likelihood, so calibration can get worse) | correlation +0.012; DNase-seq correlation +0.055; squared error not better |
| C, depth multiplier | none | worse |
| C, lab in the trunk | none | worse |
| recorded lab in the request (lead) | 1, 2, 3 for experiments whose lab is not the class-typical one; no effect on board 4, which requests recorded processing already | 3 of 3 experiments better |

## 8. What a whole-genome confirmation would cost

No arm is a winner, so none is proposed. For reference, if the PI wants peak weighting or the
lab lead confirmed:

- Peak weighting: 3 seeds of the full training. A full training took 27 to 120 CPU-h on Fir
  (`../single/RESULT.md` section 8), so 80 to 360 CPU-h. Genome-wide cores, rendering and scoring
  of one entry on the validation board cost at most 169 CPU-h (`../EVIDENCE.md` section 9). Total:
  about 250 to 530 CPU-h. I would first run a cheaper step: 2 more pilot seeds and a milder weight
  (power 0.5), about 100 to 200 CPU-h, because the squared-error sign is not settled.
- Recorded lab: no training. One more core pass of the final seeds for the validation
  experiments whose recorded lab differs from the class-typical lab, then rendering and scoring:
  below the 169 CPU-h of one entry.

## 9. Limits

- One seed for every arm except peak weighting (2 seeds). The brief asked for 2 seeds per kept
  arm; no arm other than peak weighting was kept.
- 15 experiments, one DNase-seq experiment, no ATAC-seq. The DNase-seq column is one experiment.
- Half-length trainings, model alone, no neighbor blend. The blend gives the model a share of
  0.25 and would shrink every effect.
- Peak weighting was tested at one strength (power 1, cap 10). Window sampling was not tested.
- The trainings draw windows from the whole genome, as the baseline seeds do; only the scoring
  is on chromosomes 1, 8 and 21 (decision 2).
- The proxy was not checked against the genome-wide board (`../single/RESULT.md` section 4).

## 10. Code, jobs and files

- Model and loss switches, all off by default: `multiscale_input`, `input_pyramid`,
  `encoder_avg_shortcut`, `mean_link` (`tools/minicandi/rungs/unet.py`, `components.py`);
  `loss_peak_weight` (`tools/minicandi/losses.py`). Lab option: `tools/t434/core.py --lab`.
  Scorer columns `mse20obs`, `bias1obs`, `bias20obs`: `tools/t434/single.py`.
- Configs: `tools/minicandi/configs/t434/proto_train/pt_*.json`. Each equals the pilot baseline
  plus its own keys (checked by a test).
- Jobs: `slurm/t434/submit_proto.sh` (the pilot's submitter with its own root, ledger and
  prefix). Ledger: `JOBS.tsv`. On Fir: `/scratch/mforooz/t434/proto/train` (kit copy, runs,
  cores, score rows; `summary_c1.txt` and `summary_lab.txt` are written by the last job).
  Nothing was written to `/project`.
- Tests: `tests/test_t434_proto_train.py` (9) passes, with 499 tests of the touched files.
  `tests/test_minicandi_recipe_keys.py::test_defaults_are_bit_identical_to_the_tree_before`
  fails on this branch and on the commit before my first change (a metadata key,
  `covariate_vocab`, added earlier); I did not change it.

## 11. Decisions (all mine, 2026-12-22; the PI can reverse any)

1. Arm against the mean of the 4 baseline seeds, with the 3-seed ensemble as the scorer's
   reference. Option: pairing with baseline seed 0 only. Reason: the pilot's floors are defined
   on the 4 seeds; baseline seed 0 is itself 0.025 better than the mean.
2. Trainings equal the baseline seeds (whole-genome windows, 80,000 windows). Reason: the brief
   asked for the same length and data as the existing seeds, so that they serve as the baseline.
3. Idea A arms follow the coordinator's relayed question from the PI: naive channels, input
   pyramid, a no-new-input encoder arm, coarse loss, channels + loss.
4. The no-new-input arm is an average-pool shortcut in parallel with the strided convolution,
   because the encoder has no max pooling to replace.
5. Coarse loss: block sizes 8 and 40 bins, weights 1/8 and 1/40, fixed pooled dispersion.
   Options: the three-scale version of the earlier lead (a repeat), doubled weights. Reason: the
   5 kb term had 10 times the per-bin gradient in the earlier lead; 1/block size makes each scale
   count as much as the per-bin term.
6. Deep supervision at the decoder levels was not built. Reason: it needs new output heads, and
   the plain coarse loss tied.
7. Peak weighting: weight = clamp(leave-one-cell-out Average of training tracks / flat rate, 1,
   10), a weighted mean. Options: window sampling, a milder power. Reason: a 25.6 kb window always
   holds peaks and background, so a per-bin weight is the direct lever; the weight never reads the
   target experiment.
8. Depth multiplier: log link (mean = depth factor x flat rate x exp(output)) and depth hidden
   from the output covariates. Lab conditioning: the existing `film_placement: all`.
9. Count CRPS was not computed. Reason: the stored cores would need a count renderer and count
   truth for the pilot; the held-out count loss is reported in its place.
10. Lab-scramble passes on chromosome 8 only, to save 40 CPU-h.
11. The second cycle went to channels + coarse loss and to seed 1 of peak weighting; the cap
    held two more models after cycle 1 and the lab passes. No combination, no other second seeds.
12. The cap was counted in measured CPU time (516 CPU-h); the gate was run before every sbatch,
    except the 10-minute collect job, for which I ran it right after.
13. The budget limit in `tools/t434/budget.py` was not edited. The gate never refused.
14. Slow nodes fc20605 and fc20616 were added to the exclude list of the submitter after two
    trainings timed out on them; both were resumed (a resume is exact on CPU).
15. This folder is not converted to the tracked-evidence contract (no `runall.sh`, no
    `MANIFEST.tsv`). The row files are small and committed.
16. The kit copy on Fir (about 8,100 files) is kept until the last job has run. It can be
    removed or packed afterward.

**TL;DR:** Ten prototype trainings tested multi-scale inputs in four forms, a coarse loss, peak
weighting, depth as an exact multiplier and lab conditioning in the trunk. None lowered the
squared error against an unchanged single model beyond the noise floor of 0.034. Multi-scale
inputs do not help because the encoder already downsamples with learned convolutions and has no
max pooling. Peak weighting raised the correlation in both seeds (+0.012, and +0.055 on
DNase-seq) at an unsettled cost in squared error, so it needs a milder weight and more seeds
before any full training. The lab check showed that the unchanged model uses the lab label, and
that the recorded lab beat the class-typical lab on 3 of 3 experiments where they differ; that
is a recipe lead with no training cost.
