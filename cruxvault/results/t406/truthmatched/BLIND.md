# Truth-matched render of the fair blind predictions: one blind score (t406 E5)

PI choice 2026-12-10 (`DECISIONS.md`, "one blind score of the truth-matched render"). Re-scoring only: no training and no new prediction. Code: `tools/t406/truthmatched.py`. Rebuild: `bash runall.sh`. New Nibi entry: `/scratch/mforooz/t406/entry/blind_t401_seed0_cap50M_truthmatched`. The fair entry `/scratch/mforooz/t406/entry/blind_t401_seed0_cap50M_fair` is read only.

## Setting (class level only)

The input is the fair entry's own predicted counts and predicted control (`/scratch/mforooz/t406/FP_blind/pred`, t401 seed 0, class-typical covariates, 50 M). The conversion is the frozen MACS2-style conversion (`pconv.signal`), with these changes:

| class | treatment tags T | fragment length d / window | treatment pileup | control |
|---|---|---|---|---|
| narrow histone (12) | 60 M | 210 bp | x (60/50) x (210/150) | mixed, x 60/50 |
| broad histone (33) | 60 M | 180 bp | x (60/50) x (180/178) | mixed, x 60/50 |
| DNase-seq (3), ATAC-seq (3) | 100 M | 73 bp window | x (100/50) x (73/150) | none |

- The pileup rescale is the validated `tm_D60M_dtm_rescaled` and `tm_D100M_w73` settings of `../pconv` (an extended pileup is proportional to depth and extension). The brief named only the 60/50 factor; the d/extsize factor is also in the pconv setting it cited.
- Mixed control = 0.5 x predicted control (x 150 / fair control_extsize) + 0.5 x class-average EIC training control, at extension 150 bp and in 50 M units (`pconv` mixC). The average is over all 54 training controls (`../pconv/avg_controls.tsv`), with no cell left out. None of the 11 blind-target control experiments (`../blindtruth/truth_depth.tsv`, today's portal pairing) is among them. Control depth 60 M, so the treatment-to-control ratio is 1.
- d = 210 and 180 bp are the PI-chosen class values (= `pconv.TM_D`). The class medians of `d_step_truth` in `truth_depth.tsv` are 220.5 bp (narrow) and 183.0 bp (broad). The report's 211.5 and 180.5 are not the median of any one column there.
- No shrink and no other change. No target's own depth, d or metadata is read (tests: `tests/test_t406_truthmatched.py`).
- These settings came from a diagnosis of the blind truth (`../blindtruth/REPORT.md`). Validation cannot test them, because the truth-matched setting ties 50 M there (`../pconv/REPORT.md`). Any paper use must say so.

## Pre-registration (written before any score; not changed after)

- The fix "helps" if the board position (scope `all_published`, `board_stats.tsv`) improves on at least one of MOESM2 and MOESM4 and gets worse on neither. Otherwise it "does not help".
- Reference: the fair entry, at position 16 of 26 (MOESM2) and 15 of 26 (MOESM4) (`../fair/blind/board_stats.tsv`).
- The comparison also reports the fair + shrink entry (`../shrink_blind`), the median rank per measure, median nMSE, mse1obs and gwcorr. gwcorr can move a little, because the control and d change.
- One blind score only. It is never rescored with changed settings. The result is reported either way.

## Gates before the render

1. The fair conversion recomputed by this code equals the stored fair raw track (max abs <= 1e-4) on 4 targets (one each: broad, narrow, DNase-seq, ATAC-seq). Result: `checks_fair_reconvert.jsonl`.
2. The sum-only average control (`/scratch/mforooz/t406/E5/avg_sum.h5`, built on Fir from F3's `avg_control.h5`) is on Nibi with the same md5.

## Result

Verdict by the pre-registered rule: **helps** (verdict.txt). Cost 31.6 CPU-h on Nibi (render 30059309, collect 30059311 failed on a missing metadata key, collect2 30069116; never resubmit).

| board | fair | fair + shrink | truth-matched | teams |
|---|---|---|---|---|
| MOESM2 position | 16 | 16 | **11** | 26 |
| MOESM4 position | 15 | 15 | **9** | 26 |
| MOESM2 median gwcorr | 0.427 | 0.427 | 0.440 | |
| MOESM4 median gwcorr | 0.416 | 0.416 | 0.443 | |
| MOESM2 median nMSE | 0.926 | 0.943 | 0.927 | |
| MOESM4 median nMSE | 0.949 | 0.904 | 1.020 | |

Median per-target rank, fair -> truth-matched (compare_measures.tsv): mse1obs 12 -> 8 (MOESM2) and 16 -> 7 (MOESM4); gwcorr 9 -> 7 and 6 -> 4; gwspear 3 -> 2 and 5 -> 3; msevar 17 -> 14 (MOESM4). The background squared errors (mse, mseprom, msegene, mseenh, mse1imp) stayed within one rank place. Combined rank 13.3 -> 11.2 (MOESM2), 15.1 -> 14.0 (MOESM4).

Reading: the taller render fixed the peak error (top 1 % observed bins), as the depth diagnosis predicted, and the mixed control and longer fragments raised correlation by +0.013 and +0.027. Background error did not improve, so the shrink's background gain and this peak gain are separate levers. The setting was chosen from a diagnosis of the blind truth (blindtruth/REPORT.md); it uses class-level settings only and no per-target metadata.
