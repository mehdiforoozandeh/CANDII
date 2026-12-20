# QC calibration options (2026-12-20). No rule is changed or frozen. Table: calibration_options.tsv (tools/epi4d_build/qc_calibration.py).
1. The foreman's reading holds. Each spent main pair's track 3 was scored against its own exact ENCODE copy, with the production background definition and depth match. The ratio was in 0.8 to 1.4 for 22 of 22 pairs (range 0.867 to 1.250).
2. The current QC rule divides by the median of other experiments of the same assay. Under that rule, 8 of 22 tracks fell in the band, so between-experiment spread decides the fails.
3. The exact ENCODE tracks were scored leave-one-out against the other exact tracks. 8 of 38 (21%) were in 0.8 to 1.4.
4. The 95% band of these exact tracks (2.5th to 97.5th percentile) is wide in every assay: CTCF 0.71-3.02 (n 6), H3K27ac 0.42-6.93 (n 9), H3K4me3 0.49-8.25 (n 5), POLR2A 0.47-7.00 (n 5), H3K9me3 0.22-4.20 (n 4), H3K36me3 0.47-6.23 (n 3), control 0.56-1.94 (n 3), broad class 0.22-6.01 (n 10), all tracks 0.25-7.83 (n 38).
5. The per-assay n is 3 to 10, so these percentile bands rest on very few tracks.
6. The source-detection score was above the frozen 0.55142 for 4 of 38 exact tracks (10.5%) and 2 of 22 exact main tracks (9.1%). It was above for 8 of 22 converted track-3 tracks (36.4%).
7. The fail fraction on the 22 spent track 3 tracks is 18 of 22 (81.8%) under the current rule: 14 background, 8 source detection.
8. Under option (a), the per-assay leave-one-out band, the fail fraction is 9 of 22 (40.9%): 2 background, 8 source detection.
9. The background test then catches almost nothing, and the source-detection score alone exceeds pilot stop rule 2 (10%).
10. Raw scores are stored per track, so a PI ruling on either threshold can be applied in the report without a rerun.
