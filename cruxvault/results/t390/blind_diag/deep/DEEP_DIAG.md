# Deep diagnosis of miniCANDI on the EIC blind board (issue 72), 2026-12-02

Six parallel investigations, light compute only (decision D36). Shared brief: `COMMON_BRIEF.md`. One report per aspect in this folder: `error_anatomy.md`, `hotspot_loci.md`, `entrants_compare.md`, `max_candi_vs_eic.md`, `inputs_shift.md`, `conversion_audit.md`. The earlier pass is `../BLIND_DIAG.md`. The 40 M-read capped board is in `../frag20m/`.

## Answer

miniCANDI's blind predictions keep the bin order (genome-wide Spearman ranks 1st on 6 of 8 assays) but get the values wrong. The scorer and the count-to-p conversion have no silent error. The error is in the predicted counts, and it has two parts:

1. **The background is too low and is crushed to zero by the conversion.** The predicted genome total is a median 0.58 of the observed total (validation: 0.77-1.33). Most bins then fall below the conversion's background rate, so the p-value track is near 0 in 90 % of bins (chr21 median 0.00001-0.002, against 0.01-0.03 for the truth and 0.10-0.29 for the top entrants). On broad marks (H3K27me3, H3K9me3, H3K4me1, H3K36me3) this monotone distortion is the main Pearson loss: a monotone map fitted on held-out chromosomes raised the median Pearson from 0.044 to 0.230 (`error_anatomy.md`), and a truth-free quantile map onto the Average's value distribution raised Pearson 0.50 to 0.60 on H3K36me3 and 0.42 to 0.49 on H3K27me3 (`entrants_compare.md`, 4 experiments, chr21).
2. **The peaks are too low.** On H3K4me3, H3K27ac and DNase-seq, Pearson is good (0.52-0.84) but the top 1 % of truth bins are 3-10 times under-predicted; they carry 97-100 % of the squared error on H3K4me3 and H3K27ac. Blind targets live in a count range the model never saw as a target: 100 bp paired-end, about 214 M reads, peaks near 1,000 counts per 25 bp bin, against training targets that peak at about 250 (`inputs_shift.md`).

## Ruled out or minor

| candidate | ruling | evidence |
|---|---|---|
| scorer error | ruled out | independent rescore without repo code matched to 3e-10 (`conversion_audit.md`) |
| conversion form, PE counting, frag length, bin offset, control | ruled out | observed reads at truth depth reach Pearson 0.84-0.99 (`conversion_audit.md`) |
| conversion depth | real but small | at truth depth (~60 M reads) prediction Pearson median 0.38 to 0.44; the 40 M-read capped board is 21 of 26 (`../frag20m/board_stats.tsv`), same as the 20 M cap |
| silent input error | none found | 44 blind input tracks checked (`inputs_shift.md`) |
| few inputs per blind cell | lowers absolute Pearson, not the rank | median 2 inputs vs 11 on validation; gwcorr rank 19.7 with DNase-seq only, 19.0 with 5-12 inputs (`inputs_shift.md`) |
| false high-signal loci | small, except H3K9me3 | masking loci, blacklist v2 and top false bins moved median Pearson 0.329 to 0.331; v2 regions hold 10-38 % of H3K9me3 error (`hotspot_loci.md`) |
| depth or run-type prompt | rescales only | re-prompt probe (`../BLIND_DIAG.md`) and Max's covariate arm |

## Against the field and Max's work

- No entrant has miniCANDI's profile: its Spearman rank is 15.2 places better than its Pearson rank; the next largest gap is 6.8 (`entrants_compare.md`).
- The round-1 Average beats miniCANDI on gwcorr in 38 of 51 experiments and on mse in 39 of 51, but on gwspear in only 9.
- Old CANDI ranked 12.0 on gwspear, 17.3 on gwcorr, 12.0 on mse (of 26). miniCANDI's bin order is new; its Pearson deficit is smaller than old CANDI's (median gwcorr 0.345 against 0.251) (`max_candi_vs_eic.md`).
- Max's tcfloor (per assay: max(0, intercept + weight · CANDI + weight · Average), fitted on the 133 training experiments) put old CANDI 1st of 26 on MOESM2 and MOESM4. Its fitted values use no blind truth; its form was chosen after blind-side tries.

## Next tests, by cost

1. CPU only, no new predictions: a per-assay monotone or quantile map fitted on training or validation tracks, plus the ladder depth (~60 M ChIP-seq, own ladder depth for DNase-seq and ATAC-seq), applied to all 51 scored tracks; rescore the board.
2. GPU, moderate: predict the training tracks (held out), fit tcfloor as Max did, apply to blind, rescore.
3. GPU, large: retrain for robustness to the blind count regime (deep paired-end 100 bp targets, high peak counts, single-input cells).
