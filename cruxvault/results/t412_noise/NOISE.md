# t412 noise model and count-model reference (plan v6, chunk C14)

Code: `tools/t412/noisefit.py` at git d4677f96cbcf; Slurm jobs 513306, 513324 on Solar (`tools/t412/noisefit_job.sh`). Table `eic_v1_3_2_c3`, layer `uniform`, 15 paired-end fold experiments excluded. The noise fit used chr1, chr8 at 25 bp; the count model used chr21. `runall.sh` rebuilds this folder.

## Method

1. The dispersion phi (var = mu + phi mu^2) was estimated on replicate pairs (`br` units of one experiment with the same antibody, donor, read length and run type). Bins were split into 16 log-spaced strata of a mean proxy that holds no noise of the pair (the assay Average times the pair's mean count at the common depth). Per stratum, phi = (sum D^2 - sum x1 - c^2 sum x2) / (2 c sum x1 x2), with D = x1 - c x2 and c the depth ratio. Pairs pooled by summed numerator and denominator. The 5-95 % intervals came from a bootstrap of experiments (200 draws).
2. The trend phi(mu) = a0 + a1/mu (a0, a1 >= 0) was fitted by weighted least squares on the stratum estimates. An assay with fewer than 5 train pairs or fewer than 10 training cells took the fit of its class (A5).
3. Negative control: the same estimator on the pseudoreplicate halves pr1/pr2 of one track. The halves are binomial given the total, so the control must be near 0.
4. Library control: the 1 kb least-squares line x1 ~ alpha + beta x2 was removed before the estimate. `lib remaining` is the median over strata of phi_libadj / phi, i.e. the share of phi that is not a global affine difference between the replicates.
5. Zero test: on held-out (val) pairs, the observed zero fraction per stratum against the zero fraction of the NB with the stratum's mean and variance. The verdict is `zinb` when the excess of observed zeros is above 0.02 in any stratum. An assay with fewer than 3 held-out pairs took the zero test of its class.
6. Count model (single track, no replicate): bins were split by the local mean (bins +/- 500 bp, the centre +/- 200 bp left out). Per stratum, the variance-to-mean ratio (Fano factor) and the zero fraction were computed. The reference is the 5th-95th percentile over real training pooled tracks per assay (per class below 10 tracks). A track, or a synthetic assay (per-point median over its tracks), passes when at least 80 % of the grid points with data lie inside.

## Dispersion per assay

| assay | source | train pairs | cells | a0 | a1 | phi at mu=1 | pooled phi | pr control (pooled) | lib remaining | zero test max gap (source, pairs) | zero verdict |
|---|---|---|---|---|---|---|---|---|---|---|---|
| DNase-seq | assay | 6 | 16 | 0.02 | 0.00863 | 0.0287 | 0.0315 | -3.8e-05 | 0.997 | n/a (class, 0) | nb |
| H2AFZ | class | 3 | 6 | 0.103 | 0.0588 | 0.162 | 0.141 | -4e-06 | 0.504 | 0.098 (class, 8) | nb |
| H2AK5ac | class | 4 | 4 | 0.103 | 0.0588 | 0.162 | 0.141 | -4e-06 | 0.504 | 0.098 (class, 8) | nb |
| H2AK9ac | class | 1 | 1 | 0.103 | 0.0588 | 0.162 | 0.141 | -4e-06 | 0.504 | 0.098 (class, 8) | nb |
| H2BK120ac | class | 4 | 5 | 0.103 | 0.0588 | 0.162 | 0.141 | -4e-06 | 0.504 | 0.098 (class, 8) | nb |
| H2BK12ac | class | 2 | 4 | 0.103 | 0.0588 | 0.162 | 0.141 | -4e-06 | 0.504 | 0.098 (class, 8) | nb |
| H2BK15ac | class | 2 | 3 | 0.103 | 0.0588 | 0.162 | 0.141 | -4e-06 | 0.504 | 0.098 (class, 8) | nb |
| H2BK20ac | class | 2 | 2 | 0.103 | 0.0588 | 0.162 | 0.141 | -4e-06 | 0.504 | 0.098 (class, 8) | nb |
| H2BK5ac | class | 1 | 4 | 0.103 | 0.0588 | 0.162 | 0.141 | -4e-06 | 0.504 | 0.098 (class, 8) | nb |
| H3K14ac | class | 2 | 4 | 0.103 | 0.0588 | 0.162 | 0.141 | -4e-06 | 0.504 | 0.098 (class, 8) | nb |
| H3K18ac | class | 4 | 5 | 0.103 | 0.0588 | 0.162 | 0.141 | -4e-06 | 0.504 | 0.098 (class, 8) | nb |
| H3K23ac | class | 2 | 3 | 0.103 | 0.0588 | 0.162 | 0.141 | -4e-06 | 0.504 | 0.098 (class, 8) | nb |
| H3K23me2 | class | 2 | 2 | 0.103 | 0.0588 | 0.162 | 0.141 | -4e-06 | 0.504 | 0.098 (class, 8) | nb |
| H3K27ac | assay | 11 | 17 | 0.126 | 0.0392 | 0.165 | 0.114 | 7e-05 | 0.697 | 0.098 (class, 8) | nb |
| H3K27me3 | class | 4 | 10 | 0.0559 | 0.0223 | 0.0783 | 0.0628 | -4.4e-05 | 0.909 | 0.029 (class, 10) | nb |
| H3K36me3 | assay | 10 | 15 | 0.0542 | 0.0148 | 0.0691 | 0.0469 | -0.00028 | 1.35 | 0.029 (class, 10) | nb |
| H3K4ac | class | 4 | 5 | 0.103 | 0.0588 | 0.162 | 0.141 | -4e-06 | 0.504 | 0.098 (class, 8) | nb |
| H3K4me1 | assay | 10 | 13 | 0.0165 | 0.0179 | 0.0344 | 0.0513 | -0.00012 | 1.08 | 0.029 (class, 10) | nb |
| H3K4me2 | class | 6 | 7 | 0.103 | 0.0588 | 0.162 | 0.141 | -4e-06 | 0.504 | 0.098 (class, 8) | nb |
| H3K4me3 | assay | 14 | 23 | 0.0609 | 0.00792 | 0.0688 | 0.0788 | -8e-05 | 1.12 | 0.098 (class, 8) | nb |
| H3K56ac | class | 3 | 3 | 0.103 | 0.0588 | 0.162 | 0.141 | -4e-06 | 0.504 | 0.098 (class, 8) | nb |
| H3K79me1 | class | 1 | 5 | 0.0559 | 0.0223 | 0.0783 | 0.0628 | -4.4e-05 | 0.909 | 0.029 (class, 10) | nb |
| H3K79me2 | class | 5 | 5 | 0.0559 | 0.0223 | 0.0783 | 0.0628 | -4.4e-05 | 0.909 | 0.029 (class, 10) | nb |
| H3K9ac | class | 6 | 7 | 0.103 | 0.0588 | 0.162 | 0.141 | -4e-06 | 0.504 | 0.098 (class, 8) | nb |
| H3K9me1 | class | 1 | 2 | 0.0559 | 0.0223 | 0.0783 | 0.0628 | -4.4e-05 | 0.909 | 0.029 (class, 10) | nb |
| H3K9me2 | class | 1 | 1 | 0.0559 | 0.0223 | 0.0783 | 0.0628 | -4.4e-05 | 0.909 | 0.029 (class, 10) | nb |
| H3K9me3 | assay | 10 | 13 | 0.0721 | 0.0281 | 0.1 | 0.0767 | -0.00019 | 0.992 | 0.029 (class, 10) | nb |
| H3T11ph | class | 0 | 1 | 0.103 | 0.0588 | 0.162 | 0.141 | -4e-06 | 0.504 | 0.098 (class, 8) | nb |
| H4K12ac | class | 1 | 1 | 0.103 | 0.0588 | 0.162 | 0.141 | -4e-06 | 0.504 | 0.098 (class, 8) | nb |
| H4K20me1 | class | 2 | 2 | 0.0559 | 0.0223 | 0.0783 | 0.0628 | -4.4e-05 | 0.909 | 0.029 (class, 10) | nb |
| H4K5ac | class | 1 | 3 | 0.103 | 0.0588 | 0.162 | 0.141 | -4e-06 | 0.504 | 0.098 (class, 8) | nb |
| H4K8ac | class | 3 | 5 | 0.103 | 0.0588 | 0.162 | 0.141 | -4e-06 | 0.504 | 0.098 (class, 8) | nb |
| H4K91ac | class | 2 | 4 | 0.103 | 0.0588 | 0.162 | 0.141 | -4e-06 | 0.504 | 0.098 (class, 8) | nb |
| chipseq-control | assay | 10 | 31 | 0.0398 | 0.0293 | 0.0691 | 0.0794 | 0.08 | 1.92 | n/a (class, 0) | nb |

| class | train pairs | experiments | a0 | a1 | pooled phi | pr control (pooled) | lib remaining | zero verdict |
|---|---|---|---|---|---|---|---|---|
| accessibility_dnase | 6 | 6 | 0.0204 | 0.00858 | 0.0315 | -3.8e-05 | 0.997 | nb |
| broad_histone | 44 | 42 | 0.0559 | 0.0223 | 0.0628 | -4.4e-05 | 0.909 | nb |
| control | 10 | 10 | 0.0463 | 0.0265 | 0.0794 | 0.08 | 1.92 | nb |
| narrow_histone | 80 | 78 | 0.103 | 0.0588 | 0.141 | -4e-06 | 0.504 | nb |

![phi against mu](fig_phi.svg)

Figure: stratum estimates (dots, bootstrap 5-95 % bars), the fitted trend (line) and the pr1/pr2 control (open squares) for 4 assays.

## Count-model verdict of the old sets

The reference covered 35 assays. The calibration scored held-out (val) real tracks with the statistic of `check` (the per-assay median curve; `assay_event`).

- Exact: the median over all val tracks of each assay with >= 3 val tracks: 3 events, pass rate 1.000.
- Resampled: every subset of 2 val tracks per assay (the median number of tracks per assay in the two checked sets), pass share per assay, mean over 10 assays: 0.967.
- The status uses the resampled rate: exact has 3 assay events (< 10); the resampled rate uses 10 assays. Band 0.8 to 0.97: calibrated.

- `v4_small`: 16 of 27 assays passed. Failed (share of grid points inside): ATAC-seq (n/a), H2AFZ (0.57), H2AK5ac (0.63), H2AK9ac (0.47), H2BK12ac (0.34), H3K23ac (0.34), H3K27me3 (0.77), H3K79me2 (0.77), H3K9me2 (0.30), H4K20me1 (0.27), H4K8ac (0.22).
- `v5_small`: 6 of 27 assays passed. Failed (share of grid points inside): ATAC-seq (n/a), H2AFZ (0.53), H2AK5ac (0.57), H2AK9ac (0.58), H2BK12ac (0.63), H2BK5ac (0.78), H3K14ac (0.50), H3K23ac (0.69), H3K27ac (0.75), H3K27me3 (0.65), H3K36me3 (0.73), H3K4ac (0.57), H3K4me1 (0.64), H3K4me2 (0.66), H3K79me1 (0.71), H3K79me2 (0.43), H3K9me1 (0.33), H3K9me2 (0.30), H3K9me3 (0.75), H4K20me1 (0.43), chipseq-control (0.67).

The approximate binomial standard error of that rate, with 10 independent assays as the unit, was 0.057.

## Notes

- The noise floor of each phi is its bootstrap 5-95 % interval over experiments (`phi_lo`, `phi_hi` in noise_params.json).
- The pr1/pr2 control failed (|pooled phi| > 0.01) for: chipseq-control. The cause was not checked; there the control does not validate the estimator.

Count-model calibration: calibrated (0.967)
Noise model: nb
