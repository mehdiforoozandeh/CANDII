# A staged DNA encoder with max pooling: design, rule and result

Status on 2026-12-19: sections 2 to 5 (earlier evidence, design, cost, decision rule) were written
and committed before any score existed. Sections 1 and 6 to 9 were written after the run. The
squared-error numbers are provisional (section 9, first item).

Terms. The **DNA encoder** is the part of miniCANDI that turns the one-hot DNA of a window (25,600
bases) into one feature vector per 25 bp bin. The **base encoder** is the encoder of the unchanged
model: one convolution of width 15 on the bases, then the average over each 25 bp bin. The
**staged encoder** is the encoder of this test: convolutions at 1 bp, max pooling by 5, convolutions
at 5 bp, max pooling by 5. **Max pooling** keeps the largest value of each feature in a window, so
one strong motif match in a bin survives; average pooling divides it by 25. The **seed noise** of a
statistic is its largest absolute value between two seeds of the unchanged model (seeds 0, 1 and 2
give three pairs). A **mark group** is one of: sharp active marks, broad active marks, other
acetylation marks and H2A.Z, repressive marks, accessibility.

## 1. The answer in three sentences

The staged encoder did not add value by the rule written before the scores: on the 43 validation
experiments the correlation with the observed track changed by -0.002 (seed noise 0.005) at 25 bp
and by -0.006 (seed noise 0.010) at 1 kb, and no mark group gained. The diagnostic for the
hypothesis found no gain in sharp marks or inside peaks; the one sign in the hypothesized direction
is a gain of +0.009 in cell types with few training assays, which a loss of -0.014 in rich cell
types cancels. Pooling late and with a maximum, in the form that Borzoi and AlphaGenome use, does
not make the DNA input useful to this model at this size, so the base encoder stays; this is one
seed and it gives a direction, not a measured effect.

## 2. What was already measured about the DNA input

- The DNA input has shown no measurable contribution so far. In the ablation round of November
  (three seeds, U-Net of about 1 million parameters, 256 regions), the model without DNA was inside
  the seed range of the model with DNA (`../../room_diag/ROOM.md`, lever on the DNA encoder; rows
  `abl_dna_off_dna_off_unet` and `abl_dna_source_dna_shift5mb_unet` of
  `../../../ablations_closeout/arm_summary_p16_sv_2026-11-17.tsv`: imputation term 0.412 without
  DNA and 0.418 with the DNA of a place 5 Mb away, seed ranges 0.025 and 0.003). I did not find the
  row of the unchanged U-Net in that table, so the comparison "inside the seed range" is quoted
  from `ROOM.md`.
- Changing how the DNA features join the count features (three variants) and replacing the
  encoder by frozen embeddings of a DNA language model also stayed inside the seed range (same
  table and `ROOM.md`). Embeddings of a large sequence-to-activity model were built but never run,
  and a project ruling keeps them out of the final entry. No earlier run changed the encoder's own
  layers or its pooling, so this test repeats nothing.

Those nulls have two readings: the DNA carries little that the counts and the cross-cell average
do not already give, or the base encoder throws the DNA information away before the model can use
it. The PI's hypothesis is the second reading. This test separates the two.

## 3. Design choices of Borzoi and AlphaGenome, and the miniature

Sources, all read on 2026-12-19. **B-paper**: Linder et al. 2025, main text and Methods
(`cruxvault/raw/linder-2025-borzoi.xml`). **B-params**: `examples/params_pred.json` of
github.com/calico/borzoi at commit `f10f8c7`. **B-code**: `src/baskerville/blocks.py` of
github.com/calico/baskerville at commit `e899740` (classes `ConvDNA`, `ConvBlock`, `ConvTower`,
`UnetBorzoiBlock`). **AG1-paper**: Avsec et al. 2026, Extended Data Fig. 1
(`cruxvault/raw/avsec-2026-alphagenome.xml`). **AG1-code**:
`src/alphagenome_research/v1/model/{convolutions,layers,model}.py` of
github.com/google-deepmind/alphagenome_research at commit `9c85e52` (classes `DnaEmbedder`,
`ConvBlock`, `DownResBlock`, `SequenceEncoder`, `UpResBlock`, `RMSBatchNorm`, function `pool`).
**AG2-paper**: Gayoso et al. 2026, Methods, "Sequence encoder" with its pseudocode, pages 21 to 23
(`cruxvault/raw/gayoso-2026-alphagenome2.pdf`). Where the two AlphaGenome versions differ, the
miniature follows version 2, the newer one.

| Design choice | Borzoi | AlphaGenome | The miniature | Why |
|---|---|---|---|---|
| Resolution of the first layers | 1 bp (B-params `conv_dna`) | 1 bp (AG1-code `DnaEmbedder`; AG2-paper) | 1 bp | Same. Motifs are read before any pooling. |
| Stem | One convolution, width 15, 512 channels, no normalization and no activation before it (B-params; B-code `ConvDNA`) | One convolution, width 15, 768 channels, then one residual convolution block at 1 bp (AG1-code `DnaEmbedder`; AG2-paper pseudocode) | Convolution of width 15, 32 channels, then one residual block at 1 bp | AlphaGenome's form. Width 15 agrees in both sources and equals the base encoder. 32 channels equal the base encoder, so the test changes the layers and the pooling and holds the number of first-layer motif filters fixed. |
| Convolution block | Normalization, GELU, convolution of width 5; one convolution a stage (B-code `ConvBlock`; B-params `num_convs` 1; B-paper Methods) | Normalization, GELU, convolution of width 5 (AG1-code `ConvBlock`; AG2-paper `conv_block`) | RMS normalization, GELU, convolution of width 5 | Both sources agree on the order (normalize, activate, convolve) and on width 5. |
| Blocks in a stage | 1, no residual (B-paper: "only a single convolution with a width of five in each block") | 2: one that widens the channels with a zero-padded residual, one plain residual (AG1-code `DownResBlock`; AG2-paper) | 2, AlphaGenome's form | Conflict; AlphaGenome is preferred. |
| Pooling type | Max pooling (B-paper: "we used max pooling instead of attention pooling"; B-code `nn.MaxPool1d`) | Max pooling (AG1-code `pool`, default `reduce='max'`; AG2-paper "stride-2 max-pooling") | Max pooling | Both sources agree. This is the PI's second point. |
| Pooling factor and place | 2 after every stage, seven times, 1 bp to 128 bp (B-params: `conv_dna` pool 2, `res_tower` repeat 6 pool 2) | 2 after every stage, seven times, 1 bp to 128 bp (AG1-code `SequenceEncoder`; AG2-paper) | 5 after the 1 bp stage, 5 after the 5 bp stage | Could not copy. 25 is not a power of 2; its only staging is 5 x 5. The pooling stays at the end of each stage, and 25 bp is reached at the end of the encoder. |
| Channel growth | 512, then 608 to 1,536 in six steps, a factor of about 1.17 a step (B-params `filters_init`, `filters_end`, `divisible_by` 32) | 768 to 1,536, plus 128 a stage (AG1-code `DownResBlock`; AG2-paper) | 32 at 1 bp, 48 at 5 bp | Linear growth, as AlphaGenome. One pooling by 5 is about 2.3 halvings; AlphaGenome grows by one sixth of its stem width a halving, which gives 32 x (1 + 2.3 / 6) = 44; 48 is the next multiple of 16. |
| Normalization | Batch normalization, synchronized over devices (B-params `norm_type` batch-sync) | Version 1: batch normalization on the RMS only (AG1-code `RMSBatchNorm`). Version 2: RMS normalization with no batch statistics (AG2-paper) | RMS normalization over the channels of each position, with a learned scale and offset for each channel, no batch statistics | Conflict between the versions; version 2 is followed. A batch of 8 windows also makes batch statistics noisy. The paper does not state the axis of the RMS; I used the standard definition (over channels). |
| Convolution weights | Plain | Version 1: weight-standardized (AG1-code `StandardizedConv1D`). Version 2: plain ("ordinary unnormalized 1D convolutions") | Plain | Version 2. |
| Activation | GELU (B-params) | GELU (AG1-code `gelu`, the sigmoid approximation; AG2-paper) | GELU, exact form | Same function as the rest of miniCANDI. |
| Residual connections in the encoder | None in the tower (B-paper) | In every block; zero padding where the channels grow (AG1-code; AG2-paper) | AlphaGenome's form | Conflict; AlphaGenome is preferred. |
| Conditioning on the cell state inside the encoder | None | Version 2 only: a scale and shift from the condition after every normalization (AG2-paper) | None | Not copied. miniCANDI's DNA branch has no condition on purpose: it is cell-type agnostic, and the covariates enter the count branch and the decoder. |
| Where features finer than the trunk feed the decoder | Skips at 64 bp and 32 bp, down to the output resolution of 32 bp, not finer (B-paper; B-params two `unet_conv`) | Skips at every resolution down to 1 bp, because outputs are at 1 bp (AG1-code `SequenceDecoder`; AG2-paper) | No skip finer than 25 bp. The 25 bp output of the encoder feeds the existing DNA tower, whose four levels feed the decoder skips, as today | Both sources stop the skips at their output resolution. miniCANDI's output is at 25 bp, so the same rule gives no skip at 1 bp or 5 bp. |
| What follows the encoder | 8 transformer blocks at 128 bp (B-params) | Transformer tower at 128 bp (AG1-paper; AG2-paper) | A normalization, GELU and width-1 convolution to the trunk width (25 channels), then the existing DNA tower (25 bp to 400 bp) and the bottleneck transformer, unchanged | Could not copy the channel rule here: the trunk width is fixed at 25 by the parameter budget, so the encoder's 48 channels are projected down. AlphaGenome's width-1 block is used for the projection. |

Not copied, with the reason: the dropout of Borzoi's transformer and its L2 penalty (training
settings, not encoder design); reverse-complement and shift augmentation (a training change, a
second variable); AlphaGenome's sequence parallelism (hardware).

### The layer list (read from the built model, `tools/minicandi/components.py`, class `DnaTower`)

B is the batch (8). Shapes are [batch, channels, positions].

| Step | Layer | Output shape | Parameters |
|---|---|---|---|
| 0 | one-hot DNA | [B, 4, 25600] | 0 |
| 1 | convolution 4 to 32, width 15 | [B, 32, 25600] | 1,952 |
| 2 | add: RMS normalization, GELU, convolution 32 to 32, width 5 | [B, 32, 25600] | 5,216 |
| 3 | max pooling by 5 | [B, 32, 5120] | 0 |
| 4 | RMS normalization, GELU, convolution 32 to 48, width 5; add the input, zero-padded to 48 channels | [B, 48, 5120] | 7,792 |
| 5 | add: RMS normalization, GELU, convolution 48 to 48, width 5 | [B, 48, 5120] | 11,664 |
| 6 | max pooling by 5 | [B, 48, 1024] | 0 |
| 7 | RMS normalization, GELU, convolution 48 to 25, width 1 | [B, 25, 1024] | 1,321 |
| | Total | | 27,945 |

One 25 bp bin reads 83 bases (29 on each side of the bin), checked by the test
`tests/test_minicandi_dna_encoder.py`. The base encoder reads 39 bases a bin.

## 4. Parameters and cost

- Unchanged model: 993,615 parameters (the three run records `run.json` of the baseline seeds on
  Fir, and the built model on the laptop). Its base encoder has 2,777 parameters, 0.28% of the
  model. The DNA tower behind it, at 25 bp and coarser, has 116,600 (11.7%).
- With the staged encoder: 993,615 - 2,777 + 27,945 = 1,018,783 parameters, 2.5% above the
  unchanged model. The trunk width stays 25: the width search reads the configuration without the
  new key. The model's own rule (total within 10% of 1,000,000) still holds and is still checked.
- Training step on the laptop, 8 threads, a random batch of 8 windows, network only: 0.336 s for
  the unchanged model, 0.522 s with the staged encoder, a factor of 1.55 (script `time_step.py`,
  the same measurement runs on Fir in the smoke job; the Fir number is in section 6).
- The three baseline runs took 6,780 s, 9,778 s and 18,997 s for 20,000 steps on 12 CPUs
  (`run.json`), so the node matters more than the encoder. At a factor of 1.55 the staged run is
  expected between 2.9 h and 8.2 h, that is, 35 to 98 CPU-h.

## 5. The decision rule (written before any score)

Data: 43 validation experiments, model alone (no regression blend), chr8 and chr21 (7.67 million
bins of 25 bp an experiment), rendered at each experiment's recorded processing by the same code
as the stored baseline predictions. chr1 is left out to stay inside the compute cap of 180 CPU-h
(`DECISIONS.md`, entry 4). One run of the staged encoder, seed 0, against seeds 0, 1 and 2 of the
unchanged model. The staged run starts from the same weights as baseline seed 0 in every layer
outside the encoder and sees the same batches.

Statistics, per experiment, at 25 bp and at 1 kb (means of 40 bins): (1) the correlation of the
rendered track with the observed track; (2) the squared error over the variance of the observed
track. The **gain** of a set of experiments is the mean over the set of "staged run minus the mean
of the three baseline seeds". The seed noise of the same set is the largest absolute mean
difference between two baseline seeds.

**The staged encoder adds value if all three hold at 25 bp:**
1. The correlation gain on all 43 experiments is above 2 times its seed noise.
2. No mark group loses more than 2 times its own seed noise in correlation.
3. No mark group loses more than 5% in squared error (mean log ratio above log 1.05) unless that
   loss is inside 2 times the group's seed noise. The clause on the seed noise is needed because
   the squared error of this model moves by more than 5% between seeds in some groups (the
   embedding-probe lead measured a seed noise of 0.25 log units on all 43).

If rule 1 fails and no group gains above 2 times its seed noise, the verdict is "no value". If rule
1 fails and a group gains above 2 times its seed noise, the verdict is "a direction in that group",
not a pass. The 1 kb numbers are reported beside the 25 bp numbers and do not enter the rule. One
seed gives a direction, not a measured gain.

**The diagnostic for the PI's hypothesis, fixed now.** Motif-level information should help most
where the signal is set by short sequence elements and where the model has few measured inputs to
lean on. So the gain should be largest (a) in sharp active marks and accessibility, and smaller or
absent in broad active and repressive marks; (b) inside peaks: the correlation over the 5% of bins
with the highest observed signal of each experiment, and the share of those bins that are also in
the top 5% of the prediction; (c) in the 22 experiments of cell types with 12 or fewer training
assays, compared with the 21 in richer cell types. The hypothesis is supported if (a), (b) and (c)
point the same way with gains above the seed noise. If the staged encoder gains nowhere, the first
reading of section 2 stands: the DNA adds little that the other inputs do not carry.

**The projected board score is not computed in this pass.** The pilot board mean of one seed has a
seed spread of 0.03 to 0.05 (`../coarse-loss` lead on its branch; `../XCELL_PROGRAMME.md`), which
is larger than any gain this test can show. It is the next step only if the rule passes.

## 6. Result

Run: seed 0, 20,000 steps, 160,000 windows, 1,018,783 parameters, no resume, 17,143 s of training
on 12 CPUs (0.86 s a step; `run_dnaenc_s0.json`). The baseline seeds took 0.34, 0.49 and 0.95 s a
step on their nodes, so the node hides the encoder's cost; the network-only factor on one Fir
node was 1.20 (`time_step.json`). All 43 experiments were predicted and scored. Tables:
`summary.tsv`, `verdict.tsv`, `by_experiment.tsv`, built by `analyze.py` from the 43 files in
`score/`.

Gain: the staged run minus the mean of baseline seeds 0, 1 and 2, averaged over the experiments
of the set. SE: over experiments. Correlation: higher is better. Log of squared error over
variance: lower is better; +0.10 is about 10% more squared error.

### 6.1 The rule

| Rule | Set | Value | Seed noise | Result |
|---|---|---|---|---|
| 1. Correlation gain above 2 x seed noise | All 43 | -0.0022 | 0.0052 | fails |
| 2. No group loses more than 2 x seed noise in correlation | 5 mark groups | largest loss -0.0152 (other acetylation marks and H2A.Z, seed noise 0.0085) | | holds |
| 3. No group loses more than 5% in squared error outside 2 x seed noise | Repressive (6) | +0.100 | 0.018 | fails (provisional, section 9) |
| 3. | The four other groups | | | holds |

Rule 1 fails and no mark group gains above 2 times its seed noise. **Verdict: no value.**
18 of 43 experiments have a higher correlation with the staged encoder.

### 6.2 The comparison, all 43 experiments

| Measure | Baseline, mean of 3 seeds | Staged encoder | Gain | SE | Seed noise |
|---|---|---|---|---|---|
| Correlation, 25 bp | 0.5610 | 0.5588 | -0.0022 | 0.0036 | 0.0052 |
| Correlation, 1 kb | 0.6902 | 0.6841 | -0.0061 | 0.0034 | 0.0099 |
| Log squared error over variance, 25 bp | +0.055 | +0.130 | +0.075 | 0.036 | 0.247 |
| Log squared error over variance, 1 kb | +0.020 | +0.115 | +0.095 | 0.045 | 0.295 |
| Rank correlation, 25 bp | 0.1903 | 0.1972 | +0.0069 | 0.0036 | 0.0265 |
| Held-out loss of training (count likelihood, 128 windows) | 1.2511, 1.2501, 1.2498 | 1.2517 | | | |

Every row is a tie. The three seed pairs behind the seed noise of the first row: -0.0013, +0.0039,
+0.0052.

Second route for the headline. Each chromosome apart: chr8 -0.0013 (seed noise 0.0050), chr21
-0.0039 (seed noise 0.0059). The paired difference with baseline seed 0, which shares the start
and the batches: -0.0014. The rank correlation and the held-out loss do not use the rendered
height. All agree that there is no gain.

### 6.3 By mark group, 25 bp

| Group (n) | Correlation: baseline | Gain | SE | Seed noise | Log squared error: gain | SE | Seed noise |
|---|---|---|---|---|---|---|---|
| Sharp active (12) | 0.703 | -0.0022 | 0.0026 | 0.0032 | +0.227 | 0.074 | 0.142 |
| Broad active (13) | 0.518 | -0.0022 | 0.0067 | 0.0064 | -0.028 | 0.058 | 0.774 |
| Other acetylation marks and H2A.Z (11) | 0.608 | -0.0152 | 0.0063 | 0.0085 | +0.031 | 0.044 | 0.049 |
| Repressive (6) | 0.274 | +0.0079 | 0.0082 | 0.0484 | +0.100 | 0.112 | 0.018 |
| Accessibility (1) | 0.623 | +0.079 | none | 0.210 | -0.077 | none | 0.089 |

No group gains in correlation. The other acetylation marks lose 1.8 times their seed noise
(2.4 SE). The one accessibility experiment is inside its own seed noise, which is very large.

### 6.4 The diagnostic for the hypothesis

| Where motif-level information should help | Measure | Gain | SE | Seed noise | Reading |
|---|---|---|---|---|---|
| (a) Sharp active and accessibility (13) | Correlation, 25 bp | +0.0040 | 0.0067 | 0.0182 | no gain |
| (a) Broad active and repressive (19), the contrast | Correlation, 25 bp | +0.0010 | 0.0053 | 0.0159 | no gain, and no contrast with the row above |
| (b) Inside the top 5% of observed bins, all 43 | Correlation | -0.0055 | 0.0032 | 0.0053 | no gain |
| (b) The same, sharp active and accessibility (13) | Correlation | +0.0032 | 0.0067 | 0.0182 | no gain |
| (b) Share of the top 5% observed bins that are in the top 5% predicted, all 43 | Share | +0.0065 | 0.0028 | 0.0111 | no gain |
| (c) Cell types with 12 or fewer training assays (22) | Correlation, 25 bp | +0.0085 | 0.0046 | 0.0038 | a gain of 2.2 times the seed noise, 1.8 SE |
| (c) Cell types with more than 12 training assays (21) | Correlation, 25 bp | -0.0135 | 0.0045 | 0.0080 | a loss of 1.7 times the seed noise, 3.0 SE |

The hypothesis asked for (a), (b) and (c) to point the same way. (a) and (b) show nothing. (c)
points the hypothesized way: the staged encoder helps a little where the model has few measured
assays and hurts where it has many. The two effects cancel on the 43. At 1 kb the gain of the
low-assay set is +0.003 (seed noise 0.013), so the sign does not hold at the coarser scale. I read
(c) as a weak direction that one seed cannot confirm.

### 6.5 Peak height

The staged run predicts taller peaks than baseline seed 0: the mean of the top 1% of core values
is 26% higher (median over experiments) and the median best slope (the multiplier of the
prediction that fits the observed track; 1 is the right height) is 0.67 against 1.01. This is the
source of the squared-error losses in section 6.3. See section 9, first item, before using it.

## 7. What this means for the recipe (proposal)

- **No recipe change.** The key `dna_encoder` stays off. The code is behind the flag, the
  unchanged model is bit-identical, and the tests are in place if a later test wants the encoder.
- **On the PI's hypothesis.** The test separates two readings of the earlier nulls. Reading 1: the
  DNA adds little beyond the counts of the same cell and the cross-cell average. Reading 2: the
  base encoder discards the motif information by averaging first. A miniature of the reference
  design that keeps base resolution through two stages and pools with a maximum gave no gain, so
  this run supports reading 1 at this model size and this amount of training. It does not show
  that a large sequence model would add nothing: the sources use encoders more than a thousand
  times larger, trained on thousands of tracks.
- **Cost.** The staged encoder adds 2.5% parameters and a factor of 1.20 to the network's
  training step. Cost is not the reason to leave it out; the missing gain is.

## 8. Next steps with cost

1. Wait for the separate diagnosis of the peak-height shift (section 9, first item). It decides
   whether the squared-error rows of this report stand. No cost in this lead.
2. Not proposed: more seeds of this arm (about 90 CPU-h each with scoring). The correlation is a
   tie with a small SE (0.0036), and the diagnostic gave one weak sign out of three.
3. Optional, only if the PI wants to follow sign (c): two more seeds of the staged encoder and
   the comparison restricted to the 22 experiments in cell types with 12 or fewer assays, about
   180 CPU-h. The zero-shot setting (a cell type with one or two assays) is where a DNA gain would
   matter most, and the validation set does not test it well.
4. Not proposed in this pass: the projected board score. With a correlation tie it cannot show a
   gain above its one-seed spread of 0.03 to 0.05.

## 9. What I could not determine

- **The peak-height shift is unexplained, and the squared-error conclusions are provisional.**
  This run and the cell-type embedding run of 2026-12-18 changed unrelated parts of the model, and
  both show the same shift against the baseline seeds: taller peaks (median best slope 0.67 in
  both; 1.01, 0.77 and 0.93 for baseline seeds 0, 1 and 2) and a correlation of the unrendered
  core that is higher by about 0.02 (+0.021 here, SE 0.004, seed noise 0.002; +0.022 there). Two
  unrelated changes that give the same shift point to a common cause outside both changes, for
  example a difference between the training code that produced the baseline seeds and the code of
  this week's runs. I did not test this. A separate diagnosis is running. Until it reports, these
  statements are provisional: every squared-error row of sections 6.2 and 6.3, the failure of rule
  3 in the repressive group, and section 6.5.
- **What does not depend on the height shift.** The correlation of the rendered track at 25 bp
  and 1 kb, on chr8 and on chr21 (a correlation does not change with a constant multiplier,
  although a change of peak shape could move it); the rank correlation; the correlation inside
  peaks and the top-5% overlap; the held-out count loss of training, which is a tie. Rule 1 and
  the verdict "no value" rest on these alone. If the diagnosis finds that this week's runs differ
  from the baseline seeds in training, the fair baseline for the correlation rows changes too, and
  the comparison needs a baseline retrained with the current code.
- One seed. The run shares the start and the batches of baseline seed 0, but the training paths
  separate, so the paired difference is not much tighter than the difference to the three-seed mean.
- chr1 was not scored, nothing is genome-wide, and no board score was computed.
- Accessibility has one experiment with a model prediction. The hypothesis names accessibility
  first, and this validation set cannot test it.
- The axis of the RMS normalization in AlphaGenome 2 is not stated in the paper. I used the
  standard form (over the channels of each position).
- Other miniatures were not tried: more stages, wider channels, a condition inside the encoder,
  reverse-complement augmentation. The PI asked for one encoder.
- Whether the encoder would help a model that sees fewer assays of the cell (the zero-shot case).

Compute: 178.6 CPU-h reserved of the cap of 180 (`JOBS.tsv`); about 92 CPU-h used (training 58.7,
the idle resume job 0.9, the smoke job 5.5, predictions and scoring 26.5). No job is running. Files
on Fir are under `/scratch/mforooz/t434/leads/dna-encoder/` only.

What failed: two of 43 prediction tasks hit their 22-minute limit on slow nodes and were rerun
with a 45-minute limit; they then took under 5 minutes each.

**TL;DR:** A miniature of the AlphaGenome 2 sequence encoder (convolutions at 1 bp and 5 bp, max
pooling to 25 bp at the end, 27,945 parameters, model +2.5%) replaced the base encoder in one
seed-0 run of the candidate recipe. On 43 validation experiments the correlation changed by -0.002
at 25 bp (seed noise 0.005) and -0.006 at 1 kb (seed noise 0.010); no mark group gained, and
sharp marks and peaks showed no gain. The verdict by the rule written before the scores is "no
value", so the base encoder stays and the recipe does not change. One weak sign fits the
hypothesis: +0.009 in cell types with few training assays, cancelled by -0.014 in rich cell types.
The squared-error numbers are provisional, because this run shares an unexplained peak-height
shift with another run of this week; a separate diagnosis is running, and the verdict does not
rest on those numbers.
