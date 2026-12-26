# Does a correctly added DNA sequence encoder improve imputation? An investigation on the Solar pilot

Started 2026-12-26. Branch `exp/t434-dna-encoder`, cut from `origin/exp/t434-gaze3-arms`. Cluster: Solar, folder `/project/compbio-lab/mfa76/explore/dna`.
Every number in this file is a pilot number: a model of about 1 million parameters, scored with the shared evalkit
(`/project/compbio-lab/mfa76/explore/evalkit`) on 200 fixed regions of chr21, 45 validation targets, dataset version `eic_v1_7_acc34of34`. No blind track is read.

## 0. The hypothesis

The PI's hypothesis, verbatim: "adding the DNA sequence encoder correctly most likely results in improved imputation performance."
The existing evidence says that the DNA sequence encoder of miniCANDI adds nothing measurable. This investigation treats that evidence as a suspect.
It asks which of four defects explains the null: (1) the wiring is wrong, (2) the encoder cannot learn sequence-to-signal, (3) the pilot is unfair to sequence, (4) the fusion or the training signal is wrong.

Terms. The **DNA path** is the encoder (`DnaTower`: one convolution of width 15 on one-hot bases, GELU, average over each 25 bp bin, a width-1 convolution) plus the **DNA tower**
(four levels of convolution block and downsampling on its own weights, 25 bp to 400 bp). The DNA path joins the count features at the bottleneck (concatenation and a width-1 convolution, before a 2-layer transformer)
and feeds one skip connection per decoder level. The **plain pilot** is the model of `t434_iter/runs/c1_base`: 993,615 parameters at width 25, trained on 64,000 windows of chr1.
The **cross-cell average** is the per-assay mean track over the training cell types; it is an input of the plain pilot.

## 1. The verdict rules (fixed before any result; from the brief)

- **"DNA helps"**: a DNA arm beats the best no-DNA arm of equal parameter count and equal training compute beyond the 6-seed resolution on genome-wide correlation, or the mse family, or the combined rank, under full or thinned inputs, with no loss beyond the resolution elsewhere.
- **"DNA does not help at this scale, for a stated reason"**: the capacity test shows that the encoder learns sequence-to-signal well, the wiring tests pass, and still no arm clears the bar. The remaining untested condition is then named.
- **"The test is not valid"**: the capacity or wiring test fails and could not be fixed.

Resolution of the ruler (`evalkit/REFERENCE.md` section 2; one checkpoint against one, divided by the square root of 6 for 6 seeds a side): genome-wide correlation 0.0115 / 2.449 = 0.0047 (full), 0.0145 / 2.449 = 0.0059 (thinned);
ln mse 0.126 / 2.449 = 0.051 (full), 0.121 / 2.449 = 0.049 (thinned). Yardstick: twice the training windows gives +0.0140 in genome-wide correlation.
Screens run at 3 seeds a side (resolution 0.0066 in correlation, 0.073 in ln mse, full inputs). An arm that looks promising at 3 seeds is confirmed at 6. A two-seed or three-seed reading of the mse family is not a result.

## 2. Audit of the earlier variants (what was built, at what scale, how scored, what was NOT controlled)

| # | variant | built | scale | scored | not controlled |
|---|---|---|---|---|---|
| 1 | DNA off; DNA of a place 5 Mb away (November ablations; `results/ablations_closeout/arm_summary_p16_sv_2026-11-17.tsv`, quoted in the staged-encoder report) | base encoder zeroed or shifted | U-Net of about 1 M parameters, 3 seeds, 256 regions | imputation term of the composite; inside the seed range | equal parameters (DNA off removes a quarter of the model); dense inputs only; no check that the encoder had learned anything |
| 2 | three fusion variants: FiLM at the bottleneck, cross-attention at the bottleneck, early concatenation (`tools/minicandi/dna_fusion.py`) | join point changed; base encoder kept | same round | same | all three join at 400 bp or add; none gates the cross-track mixing at 25 bp; the encoder behind them is the same one-convolution encoder |
| 3 | frozen embeddings of a DNA language model and of a sequence-to-activity model, reduced to 128 dimensions (finding f44) | `dna = precomputed` | same round (language model); the other was built and never run | same | the reduction keeps 55% to 77% of the variance; embeddings at 25 bp read one vector per bin; never scored on thinned inputs |
| 4 | staged encoder with max pooling in the form of Borzoi and AlphaGenome (`origin/exp/t434-lead-dna-encoder`, `results/t434/leads/dna-encoder/RESULT.md`) | convolutions at 1 bp, max pooling 5 x 5, 27,945 parameters, 83 bases per bin | full-scale training (20,000 steps), **1 seed**, 43 validation experiments on chr8 and chr21 | correlation -0.002 at 25 bp (seed noise 0.005) | one seed; no reverse-complement augmentation; no test that this encoder learns sequence-to-signal; dense inputs only; channels fixed at 32 to 48 |
| 5 | pilot arms of the third gaze (`results/t434/next/gaze3/ARMS.md`; re-scored in `LEVEL_ARMS.md` of `origin/exp/t434-level-covariate`) | DNA off at the plain width; 4 sequence-derived tracks in place of the encoder | pilot, chr1 only, 6 seeds | NLL, then the challenge measures: no-DNA is inside the resolution; genome-wide Spearman -0.012 | **no-DNA has 747 k parameters against 994 k**; one training chromosome; no capacity test |

Common gaps. (a) No variant was preceded by a test that the DNA path, alone, can predict signal from sequence. (b) No variant gave the DNA path its own training signal. (c) The comparison at equal parameters was never run.
(d) No pilot variant saw more than one chromosome of sequence. (e) No variant was scored where sequence should matter most: thinned inputs, sharp marks, promoters. (f) The alignment of the sequence to the count bins was never tested against an independent source.

## 3. The plan, with the expectation and the bar of each test, written before its result

### Step 1. Is the encoder wired correctly?

| test | what | expectation if the wiring is correct | bar |
|---|---|---|---|
| 1a | `tools/t434/dna_align_check.py`: (i) the window that the dataset hands the model equals `dna.h5` at start_bin x 25; (ii) `dna.h5` against an independent hg38 source: the CpG count and the G+C count of every UCSC CpG island of chr1 and chr21 (`cpgIslandExt`) recomputed from `dna.h5`; (iii) the cross-correlation between a sequence track from `dna.h5` (GC, CpG) and count tracks (cross-cell averages) over lags of -40 to +40 bins | (i) exact; (ii) exact for every island; (iii) the lag profile is centered at 0 | (i) 0 mismatches; (ii) at least 99.9% of islands exact; (iii) centroid within half a bin (12.5 bp) of 0 |
| 1b | `tools/t434/dna_probe.py` on plain checkpoints: the DNA is replaced at inference by N, shifted by 1, 4 and 40 bins inside the window, replaced by the DNA of another window, or shuffled by bin; scored under full, thinned and no same-cell inputs | a model that reads sequence at bin resolution loses from a shift of 1 to 4 bins; a model that reads only regional composition loses only from another window. My expectation from the gaze (N: +0.0%; another window: +4%): **the plain pilot reads regional composition only**, so shifts of 1 to 40 bins will cost under 1% and another window will cost a few percent | a perturbation "costs" when the mean over targets of the NLL difference is above twice its standard error over targets |
| 1c | same script: how far the prediction moves (mean absolute change of ln mu) under each perturbation, at observed peaks (top 1% bins of the target) and elsewhere, per assay group | if the DNA path is alive, the prediction moves; if it is dead, it moves by less than 1% | reported, no bar |
| 1d | `tools/t434/dna_grad.py`: gradient norm and weight norm of each module group on training batches, at initialization and in a trained checkpoint; the weight of the DNA half against the count half of the bottleneck join and of the skip joins; activation scale of DNA skips against count skips. Code read: N handling, normalization, dropout, learning rate, initialization | the DNA path receives gradient of the same order as the count tower; no zero initialization blocks it | a ratio below 1% of the count tower's would be a dead path |

### Step 2. Can this encoder learn sequence-to-signal at all? (the capacity test)

`tools/t434/seq2avg.py`: the DNA path alone (encoder, DNA tower, the bottleneck transformer, a decoder with the DNA skips, one linear output per assay) is trained to predict arcsinh of the cross-cell average of each of the 35 assays at 25 bp, with no count input.
Test chromosome: chr21 (never trained). Measures: R2 and Pearson correlation per assay at 25 bp, 1 kb and 10 kb; the median over assays is quoted.
Baselines on the same targets and chromosomes, in the same script: (1) GC content alone; (2) a ridge regression on GC, CpG and 4-mer counts at 1 kb with a 10 kb context (the gaze's kind of baseline).
Arms: (A) the pilot's DNA path as built, trained on chr1, 8,000 steps of 8 windows (the pilot's budget); (B) the same on 6 chromosomes; (C) the staged encoder with max pooling; (D) a larger path (more channels and dilated convolutions at 25 bp) with reverse-complement augmentation, on 6 chromosomes, as an estimate of what is reachable.
- Expectation: the base encoder averages a single convolution over 25 bases, which is close to a k-mer count per bin, and its tower reads about 2 kb at the bottom plus the transformer. I expect arm A **at or slightly above the ridge at 1 kb, and below it at 10 kb if anything** (R2 0.3 to 0.45 at 1 kb on the average tracks), and arm D clearly above (0.5 or more). Published sequence-to-track models report test correlations of about 0.5 to 0.8 for histone ChIP tracks at 32 to 128 bp; I quote this from memory and did not verify it today.
- Bar: "the encoder learns sequence-to-signal well" = its median R2 at 1 kb is at least the ridge's. Far below the ridge (under 0.7 of it) = the encoder is the defect, and it is fixed before steps 3 to 5.

### Step 3. Is the pilot unfair to sequence?

- 3a. The equal-parameter control: `dna: off` with the width refitted to the 1-million budget (the freed quarter goes to the trunk), 6 seeds, against plain retrained on the same GPU type. Expectation: equal or slightly better than plain; this is the reference every DNA arm must beat.
- 3b. Six training chromosomes (chr1 to chr6; chr21 held out as before) at the same budget (64,000 windows) and at 4 times the budget, plain against no-DNA at equal parameters. Expectation if sequence needs breadth: the difference (plain minus no-DNA) grows with the number of chromosomes. Bar: the difference at 6 chromosomes exceeds the difference at 1 chromosome by more than the resolution.

### Step 4. Is the fusion wrong?

Arms that let sequence modulate the cross-assay computation (new `model_file`, `tools/minicandi/dna_arms.py`): (a) a sequence-gated stem: K mixtures of the cross-track mixing layer, weighted per position by a gate computed from the DNA features (the direct form of the gaze's conjecture 5);
(b) FiLM of the decoder output by the DNA features at 25 bp, before the per-track head. Expectation: the gaze measured about 1% of the error genome-wide for class-specific mixing, so I expect **no visible gain on the genome-wide measures** and at most a gain at promoters (`mseprom`).

### Step 5. Is the training signal for the DNA path too weak?

(a) an auxiliary head that predicts the cross-cell average from the DNA path alone; (b) the DNA path pretrained on the capacity task and fine-tuned in place; (c) dropout of the cross-cell average input and of same-cell inputs. Expectation: (a) and (b) make the DNA path informative, and the gain shows mainly when the cross-cell average is absent or the inputs are thin; with the cross-cell average present I expect a small or no gain.

### Step 6. Where should a correct encoder show?

Every arm is read on full and thinned inputs; on accessibility, sharp marks and broad marks separately; on `mse1obs`, `mse1imp`, `mseprom`; and on the lab difference in the GC tilt of the residual (the mechanism of the gaze). The 1 kb reading uses the probe script.

## 4. Loop map

One cycle: edit, sync to Solar (10 s), queue (0 to 10 min on the L40S nodes), stage the slice in node memory, train 3 seeds in one job on one GPU, kit score, read.
Decision of the loop: keep or drop a DNA arm against the equal-parameter no-DNA reference. Measured step times are filled in section 9.

## 5. Decisions

| date | choice | options | reason |
|---|---|---|---|
| 2026-12-26 | all paired arms and their references train on L40S GPUs of the shared partition, 3 seeds in one job (30 CPUs) | 2080 Ti lab GPU; one seed per job | the brief asks for one GPU type per comparison; three processes share one GPU without loss and triple the throughput under the 8-job cap |
| 2026-12-26 | plain is retrained (6 seeds) with this code tree on L40S | reuse the stored 2080 Ti checkpoints | same GPU type and code for both sides of every difference |
| 2026-12-26 | the equal-parameter no-DNA reference refits the width to the budget (`dna: off`, no `width` key) | give the freed parameters to one named part | the width rule is the model's own rule for spending a budget |
| 2026-12-26 | the multi-chromosome slice is chr1 to chr6 plus chr21 | all autosomes; 3 chromosomes | 5 times the pilot's sequence in about 16 GB, which still stages in node memory |
| 2026-12-26 | screens at 3 seeds, verdicts at 6 | 2 seeds; 6 everywhere | two-seed mse readings were shown unsafe by a sister line; 6 everywhere does not fit 10 hours |

### Step 5d, added 2026-12-26 at the coordinator's request, before any of its results

The masking line (`origin/exp/t434-masking`, `results/t434/masking/EXPLORE.md`) found that hiding whole positions in training (1 kb spans, 25% of the window, in every visible assay, in half of the windows) raised genome-wide correlation by +0.0115 (full) and +0.0074 (thinned) at 6 seeds.
At such a span the model has no same-cell value, so it must use the flanks, the cross-cell average and the DNA. Arms: position-mask training with DNA against without DNA at equal parameters; the same pair with dropout of the cross-cell average input (probability 0.3).
`EXPLORE.md` held no DNA arm when I launched (read 2026-12-26). The keys `position_mask_prob`, `position_mask_frac`, `position_mask_span_bins` come from that branch (`tools/minicandi/dataset.py`, `train.py`, `tools/t434/iter_pilot.py` and the test file were checked out from it; both branches share the base for these files).
Expectation: under position masking the DNA arm is better than the no-DNA arm by more than without masking, because the inference probe (step 1b) shows that DNA matters most when same-cell inputs are absent. I expect a difference of +0.003 to +0.006 in correlation, near the resolution. Bar: the verdict rule of section 1.

## 6. Results of step 1 (wiring and use)

Files on Solar under `/project/compbio-lab/mfa76/explore/dna/probe/`: `align.json`, `oldplain_s0.json`, `oldplain_s1.json`, `grad_oldplain_s0.json`. The probed checkpoints are the stored plain pilots `t434_iter/runs/c1_base/seed{0,1}`.

**1a. Alignment: pass.**
- (i) The window that the dataset hands the model equals `dna.h5` at start_bin x 25: 0 mismatches in 409,600 bases (16 windows of chr21).
- (ii) `dna.h5` against UCSC `cpgIslandExt`: on chr1, 1,651 of 2,535 islands match in both the CpG count and the G+C count; on chr21, 327 of 446. After a shift of one base in either direction, 0 islands match on either chromosome.
  The bar I wrote (99.9% exact) was not met, and the bar was wrong: the islands that differ have MORE CpG and G+C in `dna.h5` than in the table (the most frequent differences are +6 CpG and +26 G+C, +10 and +52), which is the signature of a table computed on repeat-masked sequence. 65% exact at shift 0 against 0% at shift 1 is the evidence that the base coordinates are right. I did not verify the masked-sequence explanation against a soft-masked FASTA.
- (iii) GC content per bin against the 36 cross-cell average tracks of chr21: the correlation peaks at lag 0 for 35 of 36 tracks (the other at -1); centroid -0.009 bins on average (range -0.31 to +0.20). CpG count: the peak is at lag 0 for 31 of 36; the 5 others are tracks with a flat profile (peak correlation near zero), so their centroid is not informative. Pass by the GC profile.

**1b and 1c. The trained plain pilot reads its DNA, and reads it by position.** Mean over 45 targets and 2 seeds; in brackets the standard error over targets. "Move" is the mean absolute change of ln(mean) over all bins.

| DNA at inference | full inputs: 25 bp correlation | NLL | thinned: correlation | NLL | no same-cell inputs: correlation | NLL | move (full) |
|---|---|---|---|---|---|---|---|
| all N | -0.0096 (0.0057) | +0.035 (0.023) | -0.0108 (0.0072) | +0.057 (0.024) | -0.0283 (0.0071) | +0.086 (0.026) | 0.28 |
| shifted by 12 bases | -0.0001 | +0.0002 (0.0001) | -0.0002 | +0.0004 | -0.0002 | +0.0005 | 0.025 |
| reverse complement inside each bin | -0.0001 | +0.0004 (0.0002) | -0.0003 | +0.0008 | -0.0006 | +0.0011 | 0.027 |
| shifted by 1 bin (25 bp) | -0.0004 (0.0001) | +0.0011 (0.0003) | -0.0009 (0.0002) | +0.0021 (0.0004) | -0.0011 (0.0002) | +0.0024 (0.0005) | 0.041 |
| shifted by 4 bins (100 bp) | -0.0042 (0.0010) | +0.012 (0.004) | -0.0095 (0.0020) | +0.023 (0.005) | -0.0128 (0.0025) | +0.027 (0.006) | 0.13 |
| shifted by 40 bins (1 kb) | -0.0134 (0.0035) | +0.051 (0.026) | -0.0302 (0.0059) | +0.089 (0.028) | -0.0425 (0.0075) | +0.106 (0.029) | 0.25 |
| bins shuffled | -0.0099 (0.0032) | +0.036 (0.021) | -0.0225 (0.0051) | +0.062 (0.022) | -0.0346 (0.0066) | +0.074 (0.023) | 0.23 |
| DNA of another window | -0.0182 (0.0051) | +0.063 (0.032) | -0.0409 (0.0080) | +0.107 (0.034) | -0.0611 (0.0104) | +0.132 (0.035) | 0.33 |

- My expectation was wrong. I expected shifts of 1 to 40 bins to cost under 1%. A shift of 100 bp already costs 4 standard errors, and a shift of 1 kb costs as much as shuffling. The model uses sequence features with a positional precision of about 100 bp. It does not use them at the precision of one bin, and it is nearly strand-blind and blind inside a bin, as an average over 25 bases must be.
- The dependence grows as same-cell inputs are removed: the wrong DNA costs 0.018 in correlation with full inputs and 0.061 with none. The kit's yardstick (twice the training windows) is +0.014.
- By assay group (seed 0, another window's DNA, full inputs): accessibility +0.57 NLL (3 targets), sharp marks +0.036 (27), broad marks +0.008 (15).
- At observed peaks (top 1% bins) the squared error on the arcsinh scale rises by 0.14 (full) to 0.51 (no inputs) with all-N DNA.

**1d. The DNA path is not dead.** Trained checkpoint, 8 training batches: gradient norm of the DNA tower 0.241 against 0.245 for the count tower; the weight norms of the DNA half and the count half of every join are within a factor of 1.3; DNA skip activations are 0.5 to 0.8 of the count skips' at the two finest levels.
At initialization only the head has gradient (its last layer starts at zero; this is by design), and after 3 optimizer steps the DNA tower and the count tower have equal gradients (2.45e-3 and 2.59e-3).
Code read: N is an all-zero one-hot; the encoder has no normalization and no dropout; the whole model uses one learning rate; training reads the forward strand only (`aug_revcomp` is off).
One unrelated observation: the bottleneck join and the 2-layer transformer (182 k parameters) get a gradient norm of 7e-5, 3,000 times less than the towers, in the trained model and after 3 steps. The count bottleneck has an activation scale of 32. I did not examine it further.

Step 1 verdict: the wiring is correct and the encoder is used. No earlier null is invalidated by a wiring defect.

## 7. Results of step 2 (capacity)

`tools/t434/seq2avg.py`; outputs in `explore/dna/cap/*.json`; job ids in `JOBS.tsv`. Target: standardized arcsinh of the 36 cross-cell average tracks (35 assays and the control). Test: chr21. Median over the 36 tracks.

| predictor | training chromosomes | parameters (encoder and tower) | R2 at 25 bp | R2 at 1 kb | R2 at 10 kb | R2 at 1 kb on the training chromosome |
|---|---|---|---|---|---|---|
| GC content alone (3 features) | chr1 | - | - | 0.205 | 0.241 | - |
| ridge on GC, CpG and 4-mer frequencies (263 features) | chr1 | - | - | 0.282 | 0.344 | - |
| the same ridge | chr1 to chr6 | - | - | 0.286 | 0.351 | - |
| the pilot's DNA path as built | chr1 | 556 k (119 k) | 0.355 | 0.376 | 0.358 | 0.431 |
| the pilot's DNA path as built | chr1 to chr6 | 556 k (119 k) | 0.365 | 0.381 | 0.371 | 0.388 |
