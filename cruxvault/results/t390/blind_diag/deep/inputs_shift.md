# What the model saw: inputs and the validation-to-blind shift (issue 72, deep diagnosis)

2026-12-02. No new predictions. Scripts and outputs are in `inputs_shift/` beside this file. Cluster copies are in Nibi `/scratch/mforooz/eicx_blind/diag2/inputs_shift/` and Fir `/scratch/mforooz/eicx_blind_diag2/inputs_shift/`. Jobs: Nibi 29283312 (`trackcheck.py`, 2.5 min) and 29283407 (`countrange.py`, 0.6 min).

## Two prediction settings, from the code and the job lines

| | validation | blind |
|---|---|---|
| model weights | `runs_rcp/rcp_combo_w2x_unet/seed0` (training tracks only) | `seed0_blindavg`: the same weights (tensor-equal, `SOURCE.md`); only `average_h5` differs |
| cluster, tables | Fir, `tables/eic_v1_2` | Nibi, `tables/eic_v1_2_blind` (superset, same `covariates.json` vocabulary) |
| eval set | `eval/eic_v1_2/evalset.json` | `eval/eic_v1_2_blind_tv/evalset_blind.json` |
| inputs | the cell's training tracks | the cell's training **plus validation** tracks (D24); 8 of 148 inputs are validation rows |
| Average-signal input | `eic_v1_average.h5` | `eic_v1_2_blind_average.h5`: 9 of 34 DNase-seq cells switched from single-end to paired-end views (D22; chr21 Pearson 0.982 with the old file) |
| model config (`run.json`) | `input_depth native`, `average_input true`, `control_input true`, `qc_on_input false`, `train_halves pairs` | identical |
| output covariates C' | the target row's own covariates (`predict.py` `predict_chrom`, `tds = None`) | identical rule |

Blind submit line: `sacct -j 28973115_0 -o SubmitLine` (`predict.sh ... seed0_blindavg tables/eic_v1_2_blind .../evalset_blind.json blind ... --fraglen-table ...`). The per-target inventories are in `inputs_shift/{val,blind}_{targets,inputs}.tsv` (`inventory.py`).

## Results

### 1. The blind cells had far fewer and different inputs (`inventory.py`)

| | validation (43 targets, 25 cells) | blind (51 targets, 12 cells) |
|---|---|---|
| inputs per target, median (min-max) | 11 (3-26) | 2 (1-12) |
| targets whose only input is DNase-seq | 0 | 22 (all of C19, C28, C39, C40) |
| targets with 0 histone inputs | 0 | 22; another 21 have 1 (H3K4me3 or H3K27ac) |
| control input | 43 of 43; the target's own control on 32 | 29 of 51, never the target's own control; 22 have none |
| input run type | 566 single-end, 11 paired-end, 12 mixed | 84 single-end, 56 paired-end, 8 mixed |
| paired-end input depth, median (max) | 80 M (175 M) | 106 M (267 M) |

Training rarely shows the model a DNase-only window. `mask_prob_range` is (0.2, 0.8) (`dataset.py` DEFAULTS), and cells C19, C28, C39 and C40 hold only DNase-seq in training. So the model could not train on them as imputation windows.

**This shift does not explain the rank drop.** On the MOESM2 board (`../blind_boards/raw/board_moesm2.tsv`), the mean gwcorr rank (of 25-26) was 19.7 for the 22 DNase-only targets, 18.0 for the 21 targets with 2-3 inputs, and 19.0 for the 8 targets with 5-12 inputs. The gwspear rank was 4.0, 1.7 and 8.1. Fewer inputs did lower the absolute Pearson on H3K27me3 (median 0.062 DNase-only against 0.265 with 2-3 inputs) and on H3K9me3 (0.049 against 0.125). But every input group placed about 19 on Pearson.

### 2. The DNase input of 3 blind cells was a view the model never saw

For C19, C28 and C40, the training tables (`eic_v1_2`) held only the `.se` view of the DNase-seq experiment: 78 M, 101 M and 131 M single-end reads. The blind tables added a paired-end base view of 210 M, 261 M and 267 M lines, and the eval set used it. The base and `.se` views agree in shape (chr21 Pearson 0.95, 0.91, 0.93; `trackcheck.json` `dnase_views`). The base views hold 2.0-2.8 times the counts. The paired-end depth of 210-267 M is above every training DNase base view (max 190 M, `covshift.out`). C39's paired-end base (61 M) was already in training.

### 3. The blind targets' output covariates sit outside training

All 51 blind targets are paired-end. 48 have 100 bp reads, and the median depth was 214 M lines (z = +1.83 on the model's log2-depth scale; validation median z = +0.59). Among the training rows, histone ChIP-seq at 100 bp paired-end is 8 rows of about 1,800 (all views). Paired-end histone base views reach 106 M at most (`covshift.out`). The antibody is outside the training vocabulary for 36 of 51 blind targets (id 0), against 4 of 43 on validation (`vocab.py`). The lab, platform, pipeline and pipeline-version values are all known.

### 4. No silent error in the blind input tracks (`trackcheck.json`, 44 unique inputs)

- Every input has all 23 chromosomes (chr1-22, chrX) plus chrY, and none is empty. The `depth_reads` attribute in each file equals the table's value.
- Counts per tagAlign line matched the store rule (one count per 25 bp bin touched, i.e. about 1 + read length / 25): 36 bp 2.39-2.44 (expected 2.44), 76 bp 4.02-4.03 (4.04), 100 bp 5.00-5.02 (5.00). Each paired-end mate is one line, both in `depth_reads` and in the counts. So PE counting is consistent, not doubled against its own depth. The DNase paired-end rows use 1 line per fragment in `depth_fragments` (`align_views.py` line 894: `lpu = 1` for the DNase pipeline), so their `depth_fragments` equals `depth_reads`.
- The blind observed targets gave 5.02-5.03 counts per line (100 bp). Training targets are mostly 36 bp (2.44 per line). So at the same line depth, a blind target holds 2.06 times the counts of a typical training target.
- Fragment length does not reach the model (`qc_on_input false`; `frag_len` is a QC column) and is used only in the p-value conversion.

### 5. Predicted totals fall short evenly on every chromosome (`trackcheck.json`, 11 targets)

The genome-wide predicted / observed total was 0.50-0.83 (median 0.58). The per-chromosome median ranged from 0.53 (chr2) to 0.68 (chr18), and chrX (0.65) was similar to the autosomes. So no chromosome failed. A single target spread from 0.32 to 1.23 (C28M29 chr8, C07M20 chr19). The two targets whose inputs had the longest reads had the highest ratios: C31M16 (76 bp inputs) 0.83 and C38M22 (100 bp inputs) 0.68. On validation, the same ratio was 0.77-1.33 (`../val_scale_diag/DIAG_TABLE.tsv` `k_depth`), and 0.84-1.02 on the four 76 bp single-end targets. C12M01 (ATAC-seq) and the C19 targets are not in `cov_blind.tsv` and were skipped.

### 6. Blind peak counts lie about 10 times beyond any training target (`countrange.json`, chr21)

| | 99.99 % quantile of counts per 25 bp bin | max |
|---|---|---|
| training H3K4me3 + H3K27ac base views (16 sampled) | 1-114 | 71-250 |
| blind narrow-histone observed targets (median) | 984 | 829-2958 |
| blind broad-histone observed targets (median) | 82 | 489-2882 |
| predicted mu, 11 blind targets, all chromosomes | -- | 203-476 |

A count-space NB model trained on targets that never exceeded about 250 per bin did not produce 1,000. Its mean stayed in the training range (H3K4me3 mu about 150-170 at observed about 1,000, `../BLIND_DIAG.md` finding 5). Most training targets were also read as pseudoreplicate halves at half depth (`train_halves pairs`), so the training targets were smaller still.

## Ranked differences between the two settings

| rank | difference | evidence | good ranks but bad magnitudes? |
|---|---|---|---|
| 1 | Target counts per bin 5-10 times above the training range: 100 bp paired-end mates at about 214 M lines give 5.03 counts per line and peak bins near 1,000, against training targets of 36 bp at 30-40 M reads (2.44 per line, peaks at 250 or below) | results 3, 4, 6 | **yes.** A model that saturates near its training range compresses the top of the distribution monotonically. Spearman holds and Pearson and MSE fall. Predicted totals are 0.58 of observed evenly on every chromosome (result 5) |
| 2 | Output covariates out of range: paired-end flag, read length 100 (8 training rows), log2 depth at z = +1.8; unknown antibody on 36 of 51 targets | result 3 | yes. The depth prompt rescales linearly (re-prompt probe in `../BLIND_DIAG.md`). If the model read 100 bp like 36 bp, the total would be 2.44 / 5.03 = 0.49 of observed. If it read 100 bp like 76 bp, the total would be 4.04 / 5.03 = 0.80. The measured 0.58 lies between |
| 3 | Fewer inputs: 22 targets have DNase-seq alone, 43 of 51 have at most 1 histone input, and no target has its own control | result 1 | mostly no. It lowers absolute Pearson on H3K27me3 and H3K9me3, but the Pearson rank (about 19) is the same in every input group |
| 4 | New paired-end DNase views (210-267 M) as the only input in C19, C28 and C40; validation-role inputs added (8 of 148) | result 2 | minor. The shape matches the training view (r 0.91-0.95); the scale is above the training DNase range |
| 5 | Rebuilt Average-signal file | D22 (chr21 Pearson 0.982 with the old file) | no |
| -- | silent errors (chromosome names, empty chromosomes, doubled PE counts, mismatched depth attribute) | result 4 | none found |

## Cause I believe, with confidence

The main input-side cause of the blind magnitude error is that the blind targets live in a count regime the model never saw as a target. Their reads are long, paired-end and deep, so a bin holds 5-10 times the counts of any training target. The NB mean does not extrapolate there. It keeps the bin order (gwspear rank 3) but compresses the peaks and undershoots the totals (0.58), and the convex count-to-p conversion turns that into poor Pearson and MSE. Confidence: moderate. Evidence for: results 3-6, the even per-chromosome shortfall, the linear depth response in the re-prompt probe, and the correct totals on validation, where targets were single-end 36-76 bp. Evidence against: (1) the error is not only a scale error. False hotspots recur at the same loci across marks (`../BLIND_DIAG.md` finding 5) in C05 (with a control input) and in C39 (DNase only, no control), so the shared source would be the Average-signal track or the DNA, not the control. (2) Result 1 shows that fewer inputs lower the absolute Pearson on repressive marks. (3) Read length, PE flag and depth were not varied separately here.

## What would test it next

1. Re-prompt on chr21 for one cell with C' read length = 36 and run type = single-end, and the depth prompt at about 40 M lines. Compare the predicted total with the observed reads thinned and trimmed to that setting. If the ratio moves from 0.58 toward 1, result 1 in the ranking holds. This needs a prediction run and is the caller's call.
2. Score the blind observed reads rebuilt to the training regime (R1 only, trimmed to 36 bp, about 40 M reads) as the conversion target. This needs no prediction (CPU only).
3. For the hotspots, read the Average-signal file and the DNA mask at chr9 bins 3784417 and 997572 and chr21 bins 328798-328801.
