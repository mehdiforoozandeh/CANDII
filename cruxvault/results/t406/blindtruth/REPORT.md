# t406 F1: the depth and processing that made the EIC blind truth

Diagnostic use of the blind truth only. Nothing here was fitted for a prediction, and no blind score was computed. Code: `tools/t406/blindtruth.py`. Rebuild with `bash runall.sh`. Nibi root `/scratch/mforooz/t406/F1`; array 30045317, 2.50 CPU-h. Smoke 30044925 and cancelled array 30044926 (wrong first lambda fit, caught before any task ran): never resubmit.

## Answer

- **MOESM2 ChIP-seq (45 targets).** The truth is MACS2 output at exactly 60 M tags (30 M read pairs, both mates counted), with the experiment's own fragment length d. On the 32 tracks with a clean step peak, |log2(N / 60 M)| <= 0.0002. All 45 tracks are within 0.1 log2 of 60 M. The libraries hold 132.7-296.6 M filtered tags (median 213.8 M), so the truth used about 20-45 % of the reads.
- **MOESM2 DNase-seq and ATAC-seq (6 targets).** The smoothing window is 73 bp, not the 150 bp in the paper and wiki. N is 99.6-100.0 M tags for DNase-seq; ATAC-seq gives 98.5, 106.0 and 129.4 M. Inference: 50 M pairs. C38M01 is low confidence.
- **Control.** Not identifiable from the track. chip-seq-pipeline2 v1.3.0 `encode_task_macs2_signal_track_chip.py` sets `sval = lines(treatment tagAlign)/1e6`, so the p-value scale depends on the treatment tag count only; the control moves only the local background lambda. The default `ctl_subsample_reads` is 0 (no cap). Today's portal controls hold 45.7-164.2 M tags (median 106.3 M), 5 below 60 M. The 2019 control pairing is not published.
- **Zenodo 14736608 single-end truth (base of MOESM4).** ChIP tracks at 30.0 M single-end tags; DNase-seq at 50.0 M with d = 150. lambda and d equal our EIC_REPRO tracks on 48 of 48.

## Gap to the fair protocol (50 M, class-median d)

| class | truth lambda / fair lambda, median [range] | truth d (median) | fair d |
|---|---|---|---|
| narrow histone (12) | 1.764 [1.520-2.063] | 211.5 | 150 |
| broad histone (33) | 1.281 [0.809-1.584] | 180.5 | 178 |
| DNase-seq | 0.97 | 73 | 150 |
| ATAC-seq | 1.03 | 73 | 150 |

The depth ratio is 60/50 = 1.20. For narrow marks the longer fragments add a further factor of about 1.4. At fixed fold enrichment, -log10 p scales about linearly with lambda, so fair ChIP peaks are about 1.3-1.8x too low: the direction of the measured height deficit. For DNase-seq and ATAC-seq lambda matches within 3 %, but the 73 bp window at double depth makes truth peaks at sharp sites higher (inference, not measured).

## Methods

1. Documents. The paper (Genome Biology 24:79, pp. 18-19) and wiki pages 588650 and 588653 say "maximum of 50 million reads", a 150 bp window, and pipeline v1.9.0. Zenodo 14736608 and 14736610 hold one tarball each, with a one-line description and an ATAC README; no depth or parameters.
2. Pipeline code. chip-seq-pipeline2 through v1.3.6 (2020-01-28): `subsample_ta_pe` keeps `subsample` pairs; from v1.4.0 it keeps `subsample/2` pairs. So "50 M" was read as 30 M pairs = 60 M tags in the 2019 run (matches the measured N). atac-seq-pipeline v1.4.2 and v1.5.4 default `smooth_win = 73`; v1.1.7 and v1.7.0+ use 150.
3. First method: background rate lambda from the ladder of floor values, fit on chr20-22 at base resolution. Matches the PI's independent ladder (sprint 23) to at most 1.7e-4 relative.
4. Second method: fragment length d from the lag between up-steps and down-steps (no metadata), then N = lambda x 2.7e9 / d. Explains the PI's 0.17 log2 scatter as wrong cross-correlation d (e.g. C19M29: xcor 180 bp, true 120 bp).
5. Positive controls: on the 48 EIC_REPRO tracks, d recovered exactly on 48 of 48 and N within 0.0002 log2.

Confidence: 37 high, 13 medium (weak step peak; the PI's cross-correlation d used), 1 low. `treatment_files` lists today's ENCODE4 alignments, not the challenge's unpublished files.

Not checked: the 2019 control pairing; the exact 2019 pipeline version (inferred from matching code defaults); whether chrM reads were excluded before the cap; the training tracks with the second method.
