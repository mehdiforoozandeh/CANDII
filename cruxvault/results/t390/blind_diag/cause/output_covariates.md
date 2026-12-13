# Cause aspect: output covariates (issue 72), 2026-12-02

Hypothesis tested: the blind targets' output covariates (C', the target's covariates, i.e. depth, run type and read length) lie outside the training range, and FiLM does not extrapolate on them, so the predicted scale and peak height are wrong. Pre-stated expectation: under blind-like C', the predicted total falls to 0.5-0.7 of the depth-scaled expectation, and peak height stays below about 250 counts per bin.

Scripts and small outputs are in `output_covariates/` beside this file. Cluster outputs: Nibi `/scratch/mforooz/eicx_blind/cause/output_covariates/` (mu arrays `val/*.npz`, `blind/*.npz`). Jobs: Nibi 29325835 (validation probe, CPU, 8 cores), 29325836 (blind probe, CPU), 29326871 (counts per read, blind); Fir 7999237 (counts per read, validation). Two first submissions (29322612, 29322614) failed in 2 s on a missing `module load` and wrote nothing. Model: seed-0 weights `runs_rcp/rcp_combo_w2x_unet/seed0_blindavg`, kit `RCP9_i72`, tables `eic_v1_2_blind`. The blind probe ledgered one pass in `eval/eic_v1_2_blind_tv/BLIND_PASSES.tsv` with a repeat reason.

## Results

### 1. The output-depth response is linear, and peaks grow far past 250 (refutes the depth part)

Probe `oc_probe.py`: chr21, the same windows and inputs, only columns 0-2 of the target's C' changed. Ratios against the target's own C' (`probe_summary.out`):

| target | depth prompt x16 (own rt, rl): total ratio | max mu ratio | max mu at x16 | depth 214 M (300 M DNase) only: total / depth ratio |
|---|---|---|---|---|
| C02M22 H3K4me3 (22 M, 36 bp SE) | 16.7 | 15.4 | 475 | 1.04 |
| C12M16 H3K27ac (65 M, 36 bp SE) | 16.3 | 15.0 | 2,896 | 1.01 |
| C46M18 H3K36me3 (53 M, 36 bp SE) | 16.3 | 12.9 | 1,658 | 1.01 |
| C03M02 DNase-seq (44 M, 36 bp SE) | 15.9 | 18.1 | 1,327 | 0.99 |

Over the sweep 0.25x-16x (up to 1.04 G reads), total/depth stayed 0.99-1.18 and the bin order did not move (Pearson with the own-C' prediction 0.990-1.000). On the 3 blind targets, depth x0.5 and x2 also gave total/depth 0.99-1.02. So the predicted total follows the depth prompt exactly, and peak mu reaches 475-2,896, far above the 250 training maximum. Depth enters the NB mean almost only through the hard offset, not through FiLM (see 3).

### 2. The read-length response is about half of the physical one (supports a read-length cause)

Under overlap counting, a read adds 1 to every 25 bp bin it touches, so counts per read are about 1 + rl/25: 2.44 at 36 bp, 4.04 at 76 bp, 5.00 at 100 bp. A 36 bp to 100 bp change should multiply the total by 2.05.

| target | change of C' at own depth | total ratio | physical | learned / physical |
|---|---|---|---|---|
| C02M22 H3K4me3 (val) | 36 -> 100 bp | 1.72 | 2.05 | 0.84 |
| C12M16 H3K27ac (val) | 36 -> 100 bp | 1.32 | 2.05 | 0.65 |
| C46M18 H3K36me3 (val) | 36 -> 100 bp | 1.18 | 2.05 | 0.57 |
| C03M02 DNase-seq (val) | 36 -> 100 bp | 1.10 | 2.05 | 0.54 |
| C38M22 H3K4me3 (blind) | 36 bp SE -> own 100 bp PE | 1.30 | 2.05 | 0.63 |
| C06M16 H3K27ac (blind) | 36 bp SE -> own 100 bp PE | 1.54 | 2.05 | 0.75 |
| C05M18 H3K36me3 (blind) | 36 bp SE -> own 100 bp PE | 1.49 | 2.05 | 0.73 |

The run-type flag alone changed the total by 0.99-1.07. The full blind-like prompt (214 M, PE, 100 bp; DNase 300 M, PE, 76 bp) gave 0.57-0.81 of the depth x counts-per-read expectation (C02M22 0.81, C12M16 0.66, C46M18 0.57, C03M02 0.67). This number falls in the pre-stated 0.5-0.7 range, but the cause is the read length, not the depth.

On blind, the model prompted with 36 bp SE at the target's own depth predicted 0.39-0.56 of the observed total. The physical 36 bp share is 2.44 / 5.03 = 0.49. So the model predicts a 36 bp-scale track correctly and then adds only 1.30-1.54x for the 100 bp reads, against 2.05x.

### 3. Why depth is linear by design and read length is not

- `CountTransform("pearson").add_back` (`tools/minicandi/components.py`): mu = s·l + eta·sqrt(s·l + (s·l)²/r), with s = depth_reads / 2^24 and the per-track constants l (mean count per bin at 2^24 reads) and r (NB size), fitted on training inputs at the start of training (`train.py set_pearson_stats`). The checkpoint holds r = 0.10-0.20 and l = 0.35-0.48 for the seven blind histone and DNase-seq tracks (ATAC-seq l = 0.69, r = 0.12) (`output_covariates/probe_out/val/pearson_stats.json`). With r this small, (s·l)²/r dominates above about 4 M reads, so mu ≈ s·l·(1 + eta/sqrt(r)): linear in depth for a fixed network output eta.
- The network output eta barely reacts to the depth prompt: the 99.9 % quantile of eta moved by at most 1.6 units across the 64-fold sweep (C02M22 8.6-10.1, C12M16 15.6-16.2, C46M18 3.3-4.6, C03M02 5.0-5.9). So FiLM is near-inert on depth, and depth reaches mu through the offset. No hard clamp applies: `MU_MAX` is 1e6 (`contract.py`), and the add-back clamps eta only at 60.
- Read length enters only through the C' embedding (`covariates.py`: standardized (rl - 75)/50 into an MLP, then FiLM in the U-Net head, `rungs/unet.py`). It is not in s, and l was fitted on a mix of mostly 36 bp inputs. So the network must learn the 2.05x counts-per-read factor from data.

### 4. The training targets rarely show 100 bp reads (lead item 1)

From `covtab.py` / `covtab.out` (`eic_v1_2_blind/measurements.tsv`, in_eic = train, every view, by rows; the sampler draws any view):

| class | rows | read length | run type | depth_reads, median (max) |
|---|---|---|---|---|
| histone, training | 1,763 | 36 bp: 1,175 (67 %); 30-41 bp: 1,308 (74 %); 75-83 bp: 404 (23 %); 100 bp: 9 (0.5 %, 8 of them one H3K27ac experiment in C38) | SE 1,643, PE 64, mixed 56 | 22 M (226 M); 11 M effective under the pseudoreplicate halves |
| histone, blind | 43 | 100 bp: 43 | PE 43 | 214 M (296 M) |
| DNase-seq, training | 199 | 36 bp: 192, 27 bp: 7 | SE 117, PE 58, mixed 24 | 61 M (479 M) |
| DNase-seq, blind | 3 | 76 bp: 3 (never a DNase-seq target length in training) | PE 3 | 304 M (357 M) |
| ATAC-seq, training | 30 | 100 bp: 24 | PE 26 | 41 M (141 M) |

On the model's log2-depth scale, blind histone targets sit at z = 1.49-2.07 against a training maximum of 1.88 (16 of 43 are above the training maximum; 42 of 43 are above the training 99th percentile). Expected counts per bin (depth x counts per read / 1.24e8 bins) are 5.3-12.0 on blind histone targets and at most 6.9 (99th percentile 3.6) in training. Fragment length is not in C' (`D6`; it is a QC column and `qc_on_input` is false), so it cannot act through the model.

### 5. Second method: counts per read in the existing genome-wide predictions (lead items 2 and 3)

`cpr.py` summed chr21 mu of the existing predictions (blind: Nibi `tv_blindavg/counts`, 51 targets; validation: Fir `runs_rcp/eic_val/rcp_combo_w2x_unet_s0/counts`, 43 targets) and the targets' observed counts, both divided by depth_reads (`cpr_summary.out`). No re-prompting.

| set | read length | n | predicted / observed total, median (range) | predicted counts per 1,000 reads (chr21) | observed |
|---|---|---|---|---|---|
| validation histone | 36 bp SE | 27 | 1.08 (0.75-1.29) | 31.1 | 29.7 |
| validation histone | 75-76 bp SE | 9 | 1.04-1.07 | 50.1 | 47.7-48.3 |
| blind histone | 100 bp PE | 45 | 0.59 (0.38-0.84) | 35.5 | 61.1 |
| blind ATAC-seq | 100 bp PE | 3 | 1.06 (0.68-1.07) | 49.0 | 47.0 |
| blind DNase-seq | 76 bp PE | 3 | 0.72 (0.55-0.86) | 27.9 | 39.1 |

- The model learned the 36 -> 76 bp step: predicted per read rose 1.61x (physical 4.04 / 2.44 = 1.66). There are 404 training rows at 75-83 bp.
- It did not learn 100 bp for histone: blind 100 bp per read is 1.14x the 36 bp value, against 2.06x observed and 2.05x physical. Predicted totals per read on blind track a factor near the 36-41 bp one, not the 5.00 one.
- Where 100 bp was common in training (ATAC-seq, 24 of 30 rows), the blind total is right (1.06). Where the blind read length was never a training target length (DNase-seq at 76 bp), the total is short (0.72).
- Lead item 3: the read-length under-response explains most of the 0.58 total ratio. Scaling the blind totals by the missing read-length factor gives 0.59 x 2.05 / 1.14 = 1.06 (cross-target estimate), or 0.78-1.14 per target from the probe (C05M18 0.80, C06M16 0.78, C38M22 1.14). The rest (0.78-0.80 on two of three probe targets) needs another cause, e.g. the few inputs of the blind cells (`inputs_shift.md`).

The two methods agree in direction and roughly in size. The probe gives a learned 100 bp factor of 1.18-1.72 (0.57-0.84 of physical). The cross-target estimate gives 1.14 (0.56 of physical). The cross-target number also carries cell and input differences.

### 6. Peak shape: output covariates change it only a little

After a global rescale of mu to the observed chr21 total, the mean of mu over the top 0.1 % of observed bins, divided by the observed mean there:

| blind target | own C' (100 bp PE) | 36 bp SE, own depth | 30 M, 36 bp SE (training-typical) | Pearson with observed, own / training-typical |
|---|---|---|---|---|
| C38M22 H3K4me3 | 0.19 | 0.29 | 0.26 | 0.824 / 0.829 |
| C06M16 H3K27ac | 0.22 | 0.47 | 0.44 | 0.704 / 0.703 |
| C05M18 H3K36me3 | 0.65 | 1.24 | 1.14 | 0.819 / 0.759 |

The depth prompt did not change this ratio (C38M22 0.19-0.20 over x0.5-x2). The 100 bp prompt lifts the background more than the peaks, so it flattens peaks by 1.5-2.1x. On validation the same flattening appeared (C12M16 0.76 -> 0.53). But the narrow-mark peaks on blind stay 2-5x too low under every prompt. So the output covariates are a minor part of the peak deficit. The rest lies in what eta learns from the inputs.

## Cause I believe, with confidence

The depth part of the hypothesis is refuted. Output depth enters through a hard size-factor offset, and the response is linear to at least 1 G reads with no peak ceiling. Confidence: high. Evidence: the 64-fold sweep on 4 targets and the 4-fold sweep on 3 blind targets; the near-constant eta; the add-back formula; and the earlier downward re-prompt (`../BLIND_DIAG.md`).

The read-length part is supported. The offset counts reads, but a 100 bp read adds 2.05x the counts of a 36 bp read. The model must learn that factor through FiLM from 9 training rows of 100 bp histone. It learned about half of it (0.54-0.84 of physical in the probe, 0.56 across targets). This explains most of the 0.58 total ratio (corrected 0.78-1.14). Confidence: moderate-high. Evidence against: (1) on two of three probe targets about 20 % of the shortfall remains; (2) the learned factor varies by target (1.10-1.72), so the remainder depends on context; (3) the probe used 7 targets on chr21 only.

The output covariates explain little of the peak deficit: a 1.5-2.1x relative flattening from the 100 bp prompt, against a 3-10x deficit.

## Implied change, and how to test it cheaply

1. **Architecture (main change):** put counts per read into the size factor. Define s = depth_reads x (1 + read_length / 25) / (2^24 x 2.44), or use the track's total stored counts as the depth. Use it in both the input transform and the NB add-back, and refit l and r in those units. Then read length needs no learning, and depth stays exactly linear. Keep read_length in C' only as a residual covariate (for example for peak shape), not as the carrier of scale. If training moves to extension counting (t401, `implementation/t401-retrain-extended-counts`), counts per read follow the extension size, not the read length. The same rule then applies with (1 + extsize/25) as the factor.
2. **Training data:** add 100 bp paired-end histone targets, or augment by prompt. Re-describe a training target's C' with its read-length-scaled depth so the model sees consistent pairs. This is weaker than change 1, because it still asks FiLM to learn a known physical constant.
3. **Cheap test without retraining:** prompt each blind target with C' = (36 bp, SE, depth_reads x 5.00 / 2.44). Depth is linear (result 1), so this gives a 36 bp-scale prediction rescaled by the physical factor. From the probe, the chr21 total would move from 0.58-0.73 to 0.78-1.15 of observed, and the relative peaks would rise 1.5-2.1x. It needs `--prompt-depth-reads`-style C' overrides for run type and read length in `predict.py` plus a genome-wide blind prediction array (the caller's call; cost about that of array 28973115). A chr21-only check needs no new code: `oc_probe.py` with one more arm.
4. **Cheap test of change 1:** fine-tune or retrain miniCANDI with the count-depth size factor at the 160k-window recipe. Compare the validation totals per read for 36, 76 and 100 bp against 2.44 : 4.04 : 5.00, and the blind chr21 totals against observed. Success: the blind total ratio rises from 0.58 to 0.9-1.1 with validation unchanged.

Side note, not tested: the Pearson input transform clips z at +-30 (`PEARSON_CLIP`). With r about 0.1, z ≈ 0.32 x (y / (s·l) - 1), so input bins above about 95x the track's expected mean are clipped, both in training and on blind. This caps the peak information the model gets from its inputs. It may bear on the peak deficit and belongs to the input-side aspect.
