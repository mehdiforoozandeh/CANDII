# False high-signal loci in the miniCANDI blind predictions (issue 72, deep pass)

2026-12-02. This pass covers 46 blind targets: every row of `cov_blind.tsv`, genome-wide, chr1-22 and chrX. ATAC-seq and C19M22/C19M29 have no cov row, so they are out. Nibi outputs are in `/scratch/mforooz/eicx_blind/diag2/hotspot/` (jobs in its `JOBS.txt`). Fir outputs are in `/scratch/mforooz/eicx/diag2/hotspot/` (job 7820066). The small copies are in `scan/`, `mask/` and the `*.tsv` files beside this file.

## Results

1. **The false-high loci carry almost none of the board loss.** Each target's own board numbers were recomputed with three masks. Each mask deletes bins from both the prediction and the truth on the board's grid (`hotspot_mask.py`, `mask/*.mask.json`). The recomputed MSE and Pearson with no mask equal the board values to every printed digit on all 44 targets checked (`../../blind_boards/raw/board_moesm2.tsv`). With every mask applied (recurrent loci, ENCODE blacklist v2 and the target's own top false-high bins), the median genome-wide Pearson moved from 0.329 to 0.331, i.e. a median gain of 0.002. The 32 broad-mark targets (H3K27me3, H3K36me3, H3K4me1, H3K9me3) had a median gain of 0.002. The masked bins held a median 1.5% of the squared error. Examples: C28M17 went from 0.021 to 0.020, C39M17 from 0.037 to 0.034, C05M17 from 0.265 to 0.272.
2. **A truth-informed upper bound agrees.** The scan deleted the target's own worst 0.01% of bins by squared error (12,124 bins), which uses the truth (`scan/*.json`, `top_err_shares`). Broad-mark Pearson still moved little: C28M29 went from 0.020 to 0.022, C39M17 from 0.037 to 0.043, C19M17 from 0.087 to 0.107. Deleting the worst 0.1% moved C28M17 from 0.021 to 0.071 only, against a median entrant of 0.214. The low broad-mark Pearson is therefore spread over the genome. It does not sit in a few loci.
3. **Exceptions: H3K9me3 and two DNase-seq targets.** On H3K9me3 the v2 regions held 10-38% of the squared error (C07M29 0.376, C31M29 0.247, C28M29 0.193). Deleting them raised Pearson by 0.01-0.06, e.g. C31M29 from 0.189 to 0.249 and C05M29 from 0.050 to 0.078. That is still below the median entrant on 6 of 8 H3K9me3 targets. On C31M02 and C38M02 (DNase-seq) the recurrent loci held 69% and 58% of the squared error, almost all of it as under-prediction: the share of the masked error with prediction above truth was 0.00. The cause is truth outliers. For example, chr1:633,900-634,150 has a truth -log10 p of up to 6,810 against a prediction of 781 (`loci_err.tsv`). These bins are false-low, not false-high.

## What the loci are

`hotspot_scan.py` took, per target, the 300 bins with the largest excess `mu - s·obs`, among bins with `mu` at or above the target's 99.9% quantile. Here `s = sum(mu)/sum(obs)` (median 0.60). `hotspot_agg.py` merged bins within 1 kb across targets into 1,647 loci. Of these, 127 recur in 3 or more targets (`loci_cand.tsv`). Over the 46 targets, a median 43% of the 300 bins fall in ENCODE blacklist v2 and 56% fall in a recurrent locus. Only 21% fall in the scorer's blacklist. The scorer's blacklist is the 2019 challenge list: 38 regions, 17 kb in all (`hg38.blacklist.bed.gz` in `candi/bench/assets`). Blacklist v2 has 636 regions, 227 Mb in all (`/project/def-maxwl/mforooz/ONION/genome/hg38-blacklist.v2.bed`).

There are three classes of loci.

**(a) Artifact regions: pericentromeric and satellite "High Signal Regions" (v2).** These are the loci that recur across cells and marks. Examples: chr16:34.57-34.60 Mb (43 of 46 targets, 12 cells), chr16:46.38-46.40 Mb (43), chr5:49.60-49.67 Mb (37), chr1:633,975-634,075 (33), chr21:8,219,850-8,220,100 (32, the brief's bins 328798-328801), chr1:143.24-143.27 Mb (27), chr2:90.38 Mb, chr4:49.1 Mb and chr10:133.69 Mb. All of the top 16 recurrent loci overlap v2 "High Signal Region". 65 of the 127 recurrent loci overlap v2.
- The brief's chr21 bins 328798-328801 and 329378-329381 lie inside the scorer's own blacklist (chr21:8,219,780-8,220,120 and 8,234,330-8,234,620, i.e. bins 328791-328804 and 329373-329384). The scorer deletes these bins, so they add nothing to the board's MSE or Pearson.
- At 329378 the blind observed counts are also high: median 605 in cells whose inputs are paired-end and 920 in the other cells. The prediction is below the observed count there (ratio 0.48-0.62, `feat_blind_seed.tsv`). At 328798 the observed count is about 50 and the prediction is 5-7 times the scaled observed count.
- Every input track of every cell is 50-250 times its chromosome mean at these two bins. This holds for the control, the DNase-seq input (fold 95-784), the other marks and every group of the Average (`feat_blind_seed.tsv`, `feat_val_seed.tsv`).

**(b) Cell-specific spikes copied from one input track.** The brief's chr9 bins 3784417 (chr9:94,610,425) and 997572 (chr9:24,939,300) are high only in C05. They are in the top 0.1% of predicted bins on all 4 C05 targets and in none of the other 42 (`feat_blind_seed.tsv`). At these bins, the C05 DNase-seq input track (ENCSR C05M02, single-end, 66 M reads) is 124 and 111 times its chromosome mean. The C05 H3K4me3 input is 8.5 and 5.7 times, the C05 control is 4.6 and 11.6 times, and the Average DNase-seq is 7.3 and 5.3 times. The C05 ChIP observed counts there are 11-26, and the truth -log10 p is about 0 (`scan/C05M*.cand.tsv`).
- C19 has 27 single-cell recurrent loci (`loci_cand.tsv`). Its only model input is one paired-end DNase-seq track of 210 M reads (eval set `eic_v1_2_blind_tv/evalset_blind.json`).
- chr9 bin 1383553 is high in C05M17, C51M17 and C51M20. There the cell's H3K4me3 input is 130-135 times its chromosome mean, so an H3K4me3 peak is carried into H3K27me3 and H3K4me1.

**(c) An Average-type prior at Polycomb targets.** H3K27me3 is predicted high where the observed count is 3-8 at HOXA (chr7:27.16-27.19 Mb, 4 cells). It is also predicted high at chr1:118.98 Mb, chr12:53.94 Mb (HOXC) and chr2:44.94 Mb. These regions carry H3K27me3 in most training cells, so the prediction follows the cross-cell prior there and misses the blind cell. Confidence in this reading is low: I did not read the Average fold at these loci.

## Validation cells

Feature job 7820066 read the 11 seed loci in the 43 validation predictions on Fir (`/project/def-maxwl/mforooz/ONION/runs_rcp/eic_val/rcp_combo_w2x_unet_s0/counts`; result `feat_val_seed.tsv`).
- The chr21 artifact loci are also in the top 0.1% of predicted bins in all 43 validation targets. There the prediction agrees with the observed counts: the median ratio to scaled observed is 0.89 at 328798 and 0.73 at 329378, and the observed maximum is 54 and 89.
- The C05 chr9 loci are not high in validation. Their median predicted percentile is 86.2 and 83.0, and no validation target has them in its top 0.1%.
- The artifact class is therefore shared with validation, where it is mostly right. The cell-specific class is blind-only, because it comes from that cell's inputs.

## Cause I believe, and the evidence against it

There are three drivers, all from the model's inputs, and none from the target's own assay. (1) For artifact regions, every input is extremely high there, both in the cell and in the Average. The model reproduces the pile-up that its training ChIP-seq tracks also show. In a blind cell where the paired-end ChIP-seq row is low there, the result is a false high. (2) For cell-specific spikes, the model carries a focal spike of one input track (mostly DNase-seq, sometimes H3K4me3) into every output mark of that cell. (3) At Polycomb targets the prediction follows the cross-cell prior. Confidence: high for (2) at the C05 chr9 loci, moderate for (1) and low for (3).

Evidence against, and limits:
- At 329378 the observed counts are high in the blind cells too, so not every artifact locus is false-high in count space.
- I did not check mappability directly, because no mappability track is on the clusters. The paired-end versus single-end explanation for why 328798 is low in blind observed counts is untested.
- `ratio` uses one genome-wide scale `s` per target, so locus ratios carry the 0.60 scale offset of finding 3 in BLIND_DIAG.
- The mask test changes only this entry. Entrants would also gain on the v2 regions, so the rank effect of masking is at most what the Pearson change suggests. I did not rerank.

## What this means for issue 72

The hotspots do not explain the Pearson and MSE gap on the blind board. Deleting them, or the worst 0.01% of bins by error, leaves broad-mark Pearson far below the median entrant. The gap comes from the genome-wide value scale and shape (BLIND_DIAG findings 3 and 5), not from loci. The one exception that matters for the board is H3K9me3, where the v2 regions hold 10-38% of the squared error.

## What would test it next

1. Zero the inputs at v2 regions, or post-mask the prediction there to the target's genome median, and rescore H3K9me3 only. This tests whether the H3K9me3 gain is real against the entrants, by reranking.
2. Run a C05 re-prediction on chr9 with the C05 DNase-seq input set to its chromosome mean near chr9:94.61 Mb. If the four C05 hotspots vanish, driver (2) is confirmed by intervention.
3. Read the Average H3K27me3 fold at HOXA and HOXC to test driver (3).

## Scripts

`hotspot_scan.py` (pass 1, per target: count-space candidates and p-space error concentration), `hotspot_agg.py` (merge into loci), `hotspot_feat.py` (inputs, control, Average and observed values at given loci), `hotspot_mask.py` (board MSE and Pearson with masks). The loci files are `loci_seed.tsv`, `loci_cand.tsv`, `loci_err.tsv` and `loci_recurrent.tsv` (183 loci: candidate loci in 3 or more targets, plus error loci in 3 or more targets with prediction above truth).
