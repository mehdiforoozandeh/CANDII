# Library variation around the Average (t412 plan v6, chunk C16)

Fit: `tools/t412/libvar.py fit` at git df426f3046, Slurm job(s) 513322; table `eic_v1_3_2_c3`, layer `uniform`, pooled training base rows, 15 fold experiments excluded, chromosome(s) chr8; 232 tracks, 232 with a leave-one-out Average (own row = the fitted row in 232); skipped: 4. Validation: chromosome(s) chr21, job(s) 513322.

## Step 0: the Average's table

The fold-free training base rows (measurement_id, sha256) of `eic_v1_3_1_c3` (the table behind the Average) and `eic_v1_3_2_c3`: 616 and 616 rows, identical = True. The fit uses the existing Average `eic_v1_3_1_c3_xpe_average.h5`.

## Method

A library of assay a has rate eta_a x m, with eta_a the training Average (mean 1) and m a log-normal multiplier with mean 1: log m = field_logsd x F + peak_logsd x w x G. F and G are standardized Gaussian fields with exponential autocorrelation (scales field_scale_bp in [1e4, 1e5] and peak_scale_bp in [1e3, 2e4]). w is the peak weight (the 1 kb Average over its 95th percentile, clipped to 1). Parameters are per assay; every library draws its own m, so no cell type is encoded.

Each fitted track is compared with its leave-one-out Average (the Average file holds the sum of counts x 1e6 / depth_reads over training cells; the row of the track's own cell is subtracted and the sum divided by n_cells - 1). Its global enrichment k is removed first (fit x ~ b + k (A - b) at 1 kb, b = control Average). The residual r = log(x + 0.01) - log(pred + 0.01) on mean-1 blocks gives two sets of moments: at 1 kb over peak blocks (top 5 % of the Average), the variance and the covariance at 1-8 kb; at 10 kb over all valid blocks, the variance and the covariance at 10 kb-1 Mb. The SD across cells at peak blocks is computed as the pooled per-track variance of the centered residual. The sampling-noise floor is var(log(pr1 + c) - log(pr2 + c)) / 4 at the same blocks and is subtracted from the lag-0 variance. The field is the least-squares block-averaged exponential covariance over lag 0 and the lags; the peak term is fitted the same way at 1 kb after the field's share is removed. An assay with fewer than 10 training cells takes its class parameters (A5).

## Per-assay parameters

| assay | source | cells | tracks | peak_logsd | peak_scale_bp | field_logsd | field_scale_bp | floor (1 kb peak) | resid SD 1 kb peak | resid SD 10 kb | real ACF 10k/100k/1M | fit ACF 10k/100k/1M |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| ATAC-seq | class | 4 | 4 | 0.448 | 1767 | 0.194 | 9.441e+04 | 0.219 | 0.515 | 0.246 | 0.53/0.3/0.09 | 0.93/0.36/2.6e-05 |
| DNase-seq | assay | 16 | 16 | 0.743 | 3967 | 0.363 | 1e+05 | 0.257 | 0.879 | 0.418 | 0.58/0.37/0.14 | 0.94/0.38/4.7e-05 |
| H2AFZ | class | 6 | 6 | 0.759 | 4748 | 0.547 | 1e+05 | 0.445 | 1.01 | 0.589 | 0.73/0.5/0.15 | 0.94/0.38/4.7e-05 |
| H2AK5ac | class | 4 | 4 | 0.759 | 4748 | 0.547 | 1e+05 | 0.445 | 1.01 | 0.589 | 0.73/0.5/0.15 | 0.94/0.38/4.7e-05 |
| H2AK9ac | class | 1 | 0 | 0.759 | 4748 | 0.547 | 1e+05 | 0.445 | 1.01 | 0.589 | 0.73/0.5/0.15 | 0.94/0.38/4.7e-05 |
| H2BK120ac | class | 5 | 5 | 0.759 | 4748 | 0.547 | 1e+05 | 0.445 | 1.01 | 0.589 | 0.73/0.5/0.15 | 0.94/0.38/4.7e-05 |
| H2BK12ac | class | 4 | 4 | 0.759 | 4748 | 0.547 | 1e+05 | 0.445 | 1.01 | 0.589 | 0.73/0.5/0.15 | 0.94/0.38/4.7e-05 |
| H2BK15ac | class | 3 | 3 | 0.759 | 4748 | 0.547 | 1e+05 | 0.445 | 1.01 | 0.589 | 0.73/0.5/0.15 | 0.94/0.38/4.7e-05 |
| H2BK20ac | class | 2 | 2 | 0.759 | 4748 | 0.547 | 1e+05 | 0.445 | 1.01 | 0.589 | 0.73/0.5/0.15 | 0.94/0.38/4.7e-05 |
| H2BK5ac | class | 4 | 4 | 0.759 | 4748 | 0.547 | 1e+05 | 0.445 | 1.01 | 0.589 | 0.73/0.5/0.15 | 0.94/0.38/4.7e-05 |
| H3K14ac | class | 4 | 4 | 0.759 | 4748 | 0.547 | 1e+05 | 0.445 | 1.01 | 0.589 | 0.73/0.5/0.15 | 0.94/0.38/4.7e-05 |
| H3K18ac | class | 5 | 5 | 0.759 | 4748 | 0.547 | 1e+05 | 0.445 | 1.01 | 0.589 | 0.73/0.5/0.15 | 0.94/0.38/4.7e-05 |
| H3K23ac | class | 3 | 3 | 0.759 | 4748 | 0.547 | 1e+05 | 0.445 | 1.01 | 0.589 | 0.73/0.5/0.15 | 0.94/0.38/4.7e-05 |
| H3K23me2 | class | 2 | 2 | 0.759 | 4748 | 0.547 | 1e+05 | 0.445 | 1.01 | 0.589 | 0.73/0.5/0.15 | 0.94/0.38/4.7e-05 |
| H3K27ac | assay | 17 | 17 | 0.861 | 7554 | 0.455 | 1e+05 | 0.342 | 1.02 | 0.533 | 0.6/0.32/0.059 | 0.94/0.38/4.7e-05 |
| H3K27me3 | assay | 10 | 10 | 0.49 | 6602 | 0.445 | 1e+05 | 0.257 | 0.694 | 0.46 | 0.81/0.53/0.19 | 0.94/0.38/4.7e-05 |
| H3K36me3 | assay | 15 | 15 | 0.339 | 7442 | 0.382 | 1e+05 | 0.231 | 0.576 | 0.413 | 0.81/0.44/0.074 | 0.94/0.38/4.7e-05 |
| H3K4ac | class | 5 | 5 | 0.759 | 4748 | 0.547 | 1e+05 | 0.445 | 1.01 | 0.589 | 0.73/0.5/0.15 | 0.94/0.38/4.7e-05 |
| H3K4me1 | assay | 13 | 13 | 0.787 | 4967 | 0.548 | 1e+05 | 0.335 | 1.01 | 0.611 | 0.65/0.4/0.11 | 0.94/0.38/4.7e-05 |
| H3K4me2 | class | 7 | 7 | 0.759 | 4748 | 0.547 | 1e+05 | 0.445 | 1.01 | 0.589 | 0.73/0.5/0.15 | 0.94/0.38/4.7e-05 |
| H3K4me3 | assay | 23 | 23 | 0.947 | 4820 | 0.4 | 1e+05 | 0.59 | 1.15 | 0.5 | 0.52/0.33/0.17 | 0.94/0.38/4.7e-05 |
| H3K56ac | class | 3 | 3 | 0.759 | 4748 | 0.547 | 1e+05 | 0.445 | 1.01 | 0.589 | 0.73/0.5/0.15 | 0.94/0.38/4.7e-05 |
| H3K79me1 | class | 5 | 5 | 0.536 | 9317 | 0.463 | 1e+05 | 0.285 | 0.774 | 0.493 | 0.76/0.48/0.13 | 0.94/0.38/4.7e-05 |
| H3K79me2 | class | 5 | 5 | 0.536 | 9317 | 0.463 | 1e+05 | 0.285 | 0.774 | 0.493 | 0.76/0.48/0.13 | 0.94/0.38/4.7e-05 |
| H3K9ac | class | 7 | 7 | 0.759 | 4748 | 0.547 | 1e+05 | 0.445 | 1.01 | 0.589 | 0.73/0.5/0.15 | 0.94/0.38/4.7e-05 |
| H3K9me1 | class | 2 | 2 | 0.536 | 9317 | 0.463 | 1e+05 | 0.285 | 0.774 | 0.493 | 0.76/0.48/0.13 | 0.94/0.38/4.7e-05 |
| H3K9me2 | class | 1 | 0 | 0.536 | 9317 | 0.463 | 1e+05 | 0.285 | 0.774 | 0.493 | 0.76/0.48/0.13 | 0.94/0.38/4.7e-05 |
| H3K9me3 | assay | 13 | 13 | 0.399 | 2e+04 | 0.342 | 1e+05 | 0.256 | 0.585 | 0.365 | 0.73/0.55/0.27 | 0.94/0.38/4.7e-05 |
| H3T11ph | class | 1 | 0 | 0.759 | 4748 | 0.547 | 1e+05 | 0.445 | 1.01 | 0.589 | 0.73/0.5/0.15 | 0.94/0.38/4.7e-05 |
| H4K12ac | class | 1 | 0 | 0.759 | 4748 | 0.547 | 1e+05 | 0.445 | 1.01 | 0.589 | 0.73/0.5/0.15 | 0.94/0.38/4.7e-05 |
| H4K20me1 | class | 2 | 2 | 0.536 | 9317 | 0.463 | 1e+05 | 0.285 | 0.774 | 0.493 | 0.76/0.48/0.13 | 0.94/0.38/4.7e-05 |
| H4K5ac | class | 3 | 3 | 0.759 | 4748 | 0.547 | 1e+05 | 0.445 | 1.01 | 0.589 | 0.73/0.5/0.15 | 0.94/0.38/4.7e-05 |
| H4K8ac | class | 5 | 5 | 0.759 | 4748 | 0.547 | 1e+05 | 0.445 | 1.01 | 0.589 | 0.73/0.5/0.15 | 0.94/0.38/4.7e-05 |
| H4K91ac | class | 4 | 4 | 0.759 | 4748 | 0.547 | 1e+05 | 0.445 | 1.01 | 0.589 | 0.73/0.5/0.15 | 0.94/0.38/4.7e-05 |
| chipseq-control | assay | 31 | 31 | 0.122 | 2e+04 | 0.203 | 1e+05 | 0.356 | 0.374 | 0.223 | 0.8/0.61/0.36 | 0.94/0.38/4.7e-05 |

Field scale with the upper bound lifted to 1e7 bp (reported only; the plan bounds field_scale_bp to [1e4, 1e5]):

| assay | field_logsd | field_scale_bp |
|---|---|---|
| DNase-seq | 0.344 | 1.82e+05 |
| H3K27ac | 0.451 | 1.084e+05 |
| H3K27me3 | 0.405 | 3.508e+05 |
| H3K36me3 | 0.366 | 1.641e+05 |
| H3K4me1 | 0.518 | 1.884e+05 |
| H3K4me3 | 0.382 | 1.641e+05 |
| H3K9me3 | 0.302 | 6.998e+05 |
| chipseq-control | 0.178 | 9.226e+05 |

Class fits (used by assays with source = class):

| class | cells | tracks | peak_logsd | peak_scale_bp | field_logsd | field_scale_bp |
|---|---|---|---|---|---|---|
| accessibility_atac | 4 | 4 | 0.448 | 1767 | 0.194 | 9.441e+04 |
| accessibility_dnase | 16 | 16 | 0.743 | 3967 | 0.363 | 1e+05 |
| broad_histone | 18 | 65 | 0.536 | 9317 | 0.463 | 1e+05 |
| control | 31 | 31 | 0.122 | 2e+04 | 0.203 | 1e+05 |
| narrow_histone | 29 | 116 | 0.759 | 4748 | 0.547 | 1e+05 |

## Validation on held-out (val) cells

Per assay with a val track and an Average track: 8 synthetic tracks per arm on the validation chromosome(s), each eta x m scaled to a val track's total coverage, as Poisson fragments covering frag_len / 25 bins (200 bp when frag_len is empty). Arms: `average` (m = 1), `fitted` (m = draw with the fitted parameters), `null` (one field with the same total log SD, sqrt(peak^2 + field^2), at the unfitted version-4 scale 2000 bp). The arms share their random numbers. Statistics: acf_10kb, acf_100kb (log1p CPM, 25 bp; `realism.track_stats`) and the Pearson of log1p CPM at 1 kb with each val track. Real range: 10th to 90th percentile over uniform pooled base rows (train and val) outside the fold; pearson_1kb pairs a val track with a real track of another cell. An assay is inside when the synthetic median of all three statistics is inside the real range.

| assay | val | real | stat | real 10-90 | average | fitted | null |
|---|---|---|---|---|---|---|---|
| DNase-seq | 1 | 17 | acf_10kb | 0.0863 to 0.237 | 0.167 in | 0.199 in | 0.0983 in |
| DNase-seq | 1 | 17 | acf_100kb | 0.0457 to 0.154 | 0.115 in | 0.109 in | 0.0702 in |
| DNase-seq | 1 | 17 | pearson_1kb | 0.611 to 0.775 | 0.729 in | 0.617 in | 0.519 out |
| H2AFZ | 2 | 8 | acf_10kb | 0.0893 to 0.243 | 0.11 in | 0.202 in | 0.0628 out |
| H2AFZ | 2 | 8 | acf_100kb | 0.055 to 0.184 | 0.0684 in | 0.0927 in | 0.0371 out |
| H2AFZ | 2 | 8 | pearson_1kb | 0.345 to 0.833 | 0.553 in | 0.434 in | 0.374 in |
| H2AK5ac | 1 | 5 | acf_10kb | 0.263 to 0.402 | 0.338 in | 0.363 in | 0.192 out |
| H2AK5ac | 1 | 5 | acf_100kb | 0.188 to 0.278 | 0.253 in | 0.223 in | 0.142 out |
| H2AK5ac | 1 | 5 | pearson_1kb | 0.61 to 0.811 | 0.768 in | 0.665 in | 0.605 out |
| H2BK12ac | 1 | 5 | acf_10kb | 0.201 to 0.37 | 0.231 in | 0.278 in | 0.14 out |
| H2BK12ac | 1 | 5 | acf_100kb | 0.143 to 0.235 | 0.167 in | 0.162 in | 0.102 out |
| H2BK12ac | 1 | 5 | pearson_1kb | 0.455 to 0.599 | 0.518 in | 0.465 in | 0.408 out |
| H2BK15ac | 1 | 4 | acf_10kb | 0.163 to 0.427 | 0.371 in | 0.408 in | 0.212 in |
| H2BK15ac | 1 | 4 | acf_100kb | 0.116 to 0.29 | 0.256 in | 0.233 in | 0.144 in |
| H2BK15ac | 1 | 4 | pearson_1kb | 0.57 to 0.799 | 0.757 in | 0.645 in | 0.583 in |
| H2BK5ac | 1 | 5 | acf_10kb | 0.161 to 0.314 | 0.192 in | 0.254 in | 0.114 out |
| H2BK5ac | 1 | 5 | acf_100kb | 0.11 to 0.216 | 0.141 in | 0.148 in | 0.077 out |
| H2BK5ac | 1 | 5 | pearson_1kb | 0.552 to 0.798 | 0.712 in | 0.59 in | 0.53 out |
| H3K14ac | 1 | 5 | acf_10kb | 0.206 to 0.358 | 0.249 in | 0.282 in | 0.156 out |
| H3K14ac | 1 | 5 | acf_100kb | 0.162 to 0.265 | 0.195 in | 0.18 in | 0.121 out |
| H3K14ac | 1 | 5 | pearson_1kb | 0.597 to 0.856 | 0.8 in | 0.704 in | 0.646 in |
| H3K18ac | 1 | 6 | acf_10kb | 0.167 to 0.361 | 0.167 in | 0.209 in | 0.108 out |
| H3K18ac | 1 | 6 | acf_100kb | 0.116 to 0.243 | 0.12 in | 0.117 in | 0.0767 out |
| H3K18ac | 1 | 6 | pearson_1kb | 0.581 to 0.805 | 0.715 in | 0.628 in | 0.569 out |
| H3K27ac | 2 | 19 | acf_10kb | 0.131 to 0.308 | 0.175 in | 0.258 in | 0.0848 out |
| H3K27ac | 2 | 19 | acf_100kb | 0.0742 to 0.198 | 0.108 in | 0.11 in | 0.0519 out |
| H3K27ac | 2 | 19 | pearson_1kb | 0.482 to 0.651 | 0.658 out | 0.515 in | 0.42 out |
| H3K27me3 | 2 | 12 | acf_10kb | 0.138 to 0.535 | 0.264 in | 0.356 in | 0.168 in |
| H3K27me3 | 2 | 12 | acf_100kb | 0.085 to 0.328 | 0.166 in | 0.167 in | 0.103 in |
| H3K27me3 | 2 | 12 | pearson_1kb | 0.528 to 0.716 | 0.638 in | 0.53 in | 0.509 out |
| H3K36me3 | 2 | 17 | acf_10kb | 0.191 to 0.557 | 0.439 in | 0.491 in | 0.347 in |
| H3K36me3 | 2 | 17 | acf_100kb | 0.108 to 0.25 | 0.22 in | 0.231 in | 0.177 in |
| H3K36me3 | 2 | 17 | pearson_1kb | 0.583 to 0.79 | 0.787 in | 0.716 in | 0.684 in |
| H3K4ac | 1 | 6 | acf_10kb | 0.179 to 0.365 | 0.274 in | 0.332 in | 0.153 out |
| H3K4ac | 1 | 6 | acf_100kb | 0.13 to 0.25 | 0.203 in | 0.191 in | 0.115 out |
| H3K4ac | 1 | 6 | pearson_1kb | 0.593 to 0.858 | 0.801 in | 0.679 in | 0.605 in |
| H3K4me1 | 1 | 14 | acf_10kb | 0.147 to 0.333 | 0.337 out | 0.407 out | 0.151 in |
| H3K4me1 | 1 | 14 | acf_100kb | 0.0914 to 0.213 | 0.219 out | 0.201 in | 0.0929 in |
| H3K4me1 | 1 | 14 | pearson_1kb | 0.446 to 0.817 | 0.758 in | 0.605 in | 0.513 in |
| H3K4me2 | 2 | 9 | acf_10kb | 0.109 to 0.186 | 0.177 in | 0.214 out | 0.117 in |
| H3K4me2 | 2 | 9 | acf_100kb | 0.063 to 0.127 | 0.125 in | 0.12 in | 0.0835 in |
| H3K4me2 | 2 | 9 | pearson_1kb | 0.487 to 0.803 | 0.715 in | 0.606 in | 0.552 in |
| H3K4me3 | 3 | 26 | acf_10kb | 0.0343 to 0.135 | 0.0887 in | 0.16 out | 0.0428 in |
| H3K4me3 | 3 | 26 | acf_100kb | 0.0345 to 0.1 | 0.0654 in | 0.0634 in | 0.0279 out |
| H3K4me3 | 3 | 26 | pearson_1kb | 0.377 to 0.78 | 0.686 in | 0.465 in | 0.4 in |
| H3K79me1 | 1 | 6 | acf_10kb | 0.195 to 0.5 | 0.393 in | 0.441 in | 0.266 in |
| H3K79me1 | 1 | 6 | acf_100kb | 0.134 to 0.283 | 0.268 in | 0.247 in | 0.177 in |
| H3K79me1 | 1 | 6 | pearson_1kb | 0.698 to 0.778 | 0.834 out | 0.748 in | 0.705 in |
| H3K79me2 | 3 | 8 | acf_10kb | 0.234 to 0.565 | 0.432 in | 0.477 in | 0.304 in |
| H3K79me2 | 3 | 8 | acf_100kb | 0.103 to 0.206 | 0.196 in | 0.19 in | 0.131 in |
| H3K79me2 | 3 | 8 | pearson_1kb | 0.46 to 0.73 | 0.69 in | 0.603 in | 0.558 in |
| H3K9ac | 2 | 9 | acf_10kb | 0.0836 to 0.263 | 0.144 in | 0.208 in | 0.0852 in |
| H3K9ac | 2 | 9 | acf_100kb | 0.0602 to 0.207 | 0.113 in | 0.114 in | 0.0681 in |
| H3K9ac | 2 | 9 | pearson_1kb | 0.484 to 0.665 | 0.564 in | 0.464 out | 0.409 out |
| H3K9me3 | 2 | 15 | acf_10kb | 0.121 to 0.268 | 0.16 in | 0.32 out | 0.0999 out |
| H3K9me3 | 2 | 15 | acf_100kb | 0.0649 to 0.164 | 0.0694 in | 0.115 in | 0.0385 out |
| H3K9me3 | 2 | 15 | pearson_1kb | 0.387 to 0.776 | 0.692 in | 0.582 in | 0.551 in |
| H4K20me1 | 3 | 5 | acf_10kb | 0.311 to 0.456 | 0.44 in | 0.474 out | 0.302 out |
| H4K20me1 | 3 | 5 | acf_100kb | 0.168 to 0.28 | 0.294 out | 0.268 in | 0.196 in |
| H4K20me1 | 3 | 5 | pearson_1kb | 0.68 to 0.79 | 0.747 in | 0.667 out | 0.631 out |
| H4K8ac | 1 | 6 | acf_10kb | 0.148 to 0.318 | 0.22 in | 0.267 in | 0.134 out |
| H4K8ac | 1 | 6 | acf_100kb | 0.119 to 0.22 | 0.175 in | 0.163 in | 0.103 out |
| H4K8ac | 1 | 6 | pearson_1kb | 0.386 to 0.529 | 0.467 in | 0.409 in | 0.375 out |
| H4K91ac | 1 | 5 | acf_10kb | 0.187 to 0.304 | 0.153 out | 0.209 in | 0.105 out |
| H4K91ac | 1 | 5 | acf_100kb | 0.133 to 0.195 | 0.11 out | 0.122 out | 0.0736 out |
| H4K91ac | 1 | 5 | pearson_1kb | 0.575 to 0.722 | 0.649 in | 0.567 out | 0.514 out |
| chipseq-control | 1 | 31 | acf_10kb | 0.0571 to 0.287 | 0.11 in | 0.168 in | 0.0997 in |
| chipseq-control | 1 | 31 | acf_100kb | 0.0369 to 0.158 | 0.059 in | 0.0725 in | 0.0545 in |
| chipseq-control | 1 | 31 | pearson_1kb | 0.432 to 0.74 | 0.573 in | 0.548 in | 0.542 in |

Assays inside the real range on all three statistics, per seed set (the second seed set is the noise floor of these counts):

| seed set | average | fitted | null |
|---|---|---|---|
| 0 | 18 of 23 | 16 of 23 | 7 of 23 |
| 1 | 17 of 23 | 15 of 23 | 6 of 23 |

Limits of this check. (1) The synthetic noise is Poisson fragments without overdispersion (the fitted NB of chunk C14 is not used here), so a synthetic track is less noisy than a real one at the same depth; this raises its acf_10kb. (2) Each assay has 1 to 3 val tracks, so the real ranges come mostly from training tracks. (3) The arms carry no library enrichment spread (k = 1). (4) An assay with one training cell has no leave-one-out Average; it takes its class fit (n_tracks = 0).

Assays with source = class have no fit of their own; for the others the unbounded scale above shows how far the plan's [1e4, 1e5] bound is from the data.

Library variation: fitted 16 of 23 assays inside the real range (Average alone 18, null field 7)
