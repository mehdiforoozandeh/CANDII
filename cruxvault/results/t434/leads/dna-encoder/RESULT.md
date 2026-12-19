# A staged DNA encoder with max pooling: design, rule and result

Status on 2026-12-19: sections 2 to 5 (earlier evidence, design, cost, decision rule) were written
and committed before any score existed. Sections 1 and 6 to 9 are filled after the run.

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

_To be written after the run._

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

_To be written after the run._

## 7. What this means for the recipe (proposal)

_To be written after the run._

## 8. Next steps with cost

_To be written after the run._

## 9. What I could not determine

_To be written after the run._
