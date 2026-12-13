# t406 B1: input clamp diagnostic

Rebuild: `bash runall.sh`. Tool: `tools/t406/clamp_diag.py`. Job body: `slurm/t406/submit_clamp.sh`. Unit: the 43 sparse validation targets, t401 seed 0, EIC-fair prediction (`val_t401_seed0_sparse_fair`), kept inputs with the control excluded (`n_inputs` counts those). A bin is clipped when z >= 30 in at least one kept input. The only noise estimate is the bootstrap over targets (10,000 resamples, seed 0); there is one seed.

## Gate

| row | value |
|---|---|
| median share of top-1 % bins clipped (G1 needs >= 0.10) | 1.31969e-05 |
| median share of all bins clipped | 5.82311e-06 |
| delta_ratio = ratio clipped - ratio unclipped (G2 needs hi < 0) | 0.299219 [0.0044967, 0.491282], n 27 |
| G1 | fail |
| G2 | fail |
| gate_retrain | no |

## Where clipping concentrates

Input assays, median share of the target's top-1 % bins that this input clips (n = (target, input) pairs):

| input assay | median share top-1 % | max | n |
|---|---|---|---|
| H3K4me2 | 0.0274429 | 0.0274429 | 1 |
| H3K9ac | 0.00749911 | 0.0217088 | 4 |
| H3K79me2 | 0.00436321 | 0.0100684 | 4 |
| H3K4me3 | 9.81516e-05 | 0.0700778 | 20 |
| H3K36me3 | 2.47441e-05 | 3.95906e-05 | 2 |
| ATAC-seq | 1.97953e-05 | 0.000260638 | 3 |
| H3K14ac | 6.18603e-06 | 1.23721e-05 | 2 |
| H2BK20ac | 2.47441e-06 | 2.47441e-06 | 1 |
| H3K4ac | 2.47441e-06 | 4.94882e-06 | 2 |
| H2AFZ | 2.06201e-06 | 4.12402e-06 | 2 |
| H3K27ac | 1.64961e-06 | 0.0017692 | 6 |
| H3K23me2 | 8.24803e-07 | 8.24803e-07 | 1 |
| H3K9me3 | 0 | 8.24803e-07 | 7 |
| H3K4me1 | 0 | 0.0729143 | 13 |
| H3K27me3 | 0 | 0 | 5 |
| DNase-seq | 0 | 0.00054602 | 16 |
| H2BK15ac | 0 | 0 | 2 |
| H2BK12ac | 0 | 0 | 2 |
| H2BK5ac | 0 | 0 | 2 |
| H4K91ac | 0 | 0 | 2 |
| H3K79me1 | 0 | 7.58819e-05 | 4 |
| H3K9me1 | 0 | 0 | 3 |
| H3K23ac | 0 | 0 | 1 |
| H2AK5ac | 0 | 0 | 1 |
| H4K8ac | 0 | 0 | 1 |
| H3F3A | 0 | 0 | 1 |

Cells, median share_clipped_top1 over the cell's targets:

| cell | median share top-1 % | n targets |
|---|---|---|
| C03 | 0.0700778 | 1 |
| C12 | 0.0589875 | 2 |
| C34 | 0.0372803 | 1 |
| C24 | 0.0297531 | 2 |
| C18 | 0.0190942 | 2 |
| C31 | 0.0150279 | 1 |
| C09 | 0.0017692 | 1 |
| C23 | 0.00154238 | 4 |
| C48 | 0.00054602 | 1 |
| C02 | 0.000260638 | 1 |
| C13 | 0.000150114 | 1 |
| C29 | 9.6502e-05 | 1 |
| C16 | 7.34075e-05 | 1 |
| C17 | 5.31998e-05 | 4 |
| C20 | 1.97953e-05 | 1 |
| C36 | 1.89705e-05 | 1 |
| C10 | 1.31969e-05 | 1 |
| C45 | 1.15472e-05 | 1 |
| C37 | 8.24803e-06 | 1 |
| C25 | 1.64961e-06 | 2 |
| C04 | 0 | 1 |
| C27 | 0 | 4 |
| C32 | 0 | 3 |
| C46 | 0 | 4 |
| C47 | 0 | 1 |

## Effects by group (delta_ratio, median [95 % interval], n)

| group | effect |
|---|---|
| assay_class:accessibility_dnase | 0.327472, n 1 (no interval) |
| assay_class:broad_histone | 0.354552 [-0.0566343, 0.72171], n 15 |
| assay_class:narrow_histone | 0.0600498 [-0.0871191, 0.662271], n 11 |
| cell:C02 | 6.36946, n 1 (no interval) |
| cell:C03 | 0.327472, n 1 (no interval) |
| cell:C04 | nan, n 0 (no interval) |
| cell:C09 | 0.304409, n 1 (no interval) |
| cell:C10 | -0.241282, n 1 (no interval) |
| cell:C12 | 0.318576, n 2 (no interval) |
| cell:C13 | 0.491282, n 1 (no interval) |
| cell:C16 | 0.72171, n 1 (no interval) |
| cell:C17 | 0.367736, n 2 (no interval) |
| cell:C18 | 1.04347, n 1 (no interval) |
| cell:C20 | 0.662271, n 1 (no interval) |
| cell:C23 | 0.0725764, n 2 (no interval) |
| cell:C24 | 0.0525165, n 2 (no interval) |
| cell:C25 | -0.0375566, n 2 (no interval) |
| cell:C27 | 1.95395, n 1 (no interval) |
| cell:C29 | -0.163835, n 1 (no interval) |
| cell:C31 | -0.0566343, n 1 (no interval) |
| cell:C32 | nan, n 0 (no interval) |
| cell:C34 | 1.52849, n 1 (no interval) |
| cell:C36 | 0.354552, n 1 (no interval) |
| cell:C37 | -0.170481, n 1 (no interval) |
| cell:C45 | -0.437935, n 1 (no interval) |
| cell:C46 | -0.139267, n 1 (no interval) |
| cell:C47 | nan, n 0 (no interval) |
| cell:C48 | 2.75647, n 1 (no interval) |
| input_assay:ATAC-seq | 0.662271, n 3 (no interval) |
| input_assay:DNase-seq | 2.75647, n 1 (no interval) |
| input_assay:H2AFZ | -0.152162, n 1 (no interval) |
| input_assay:H2BK20ac | -0.218332, n 1 (no interval) |
| input_assay:H3K14ac | -0.190053, n 1 (no interval) |
| input_assay:H3K23me2 | -0.218665, n 1 (no interval) |
| input_assay:H3K27ac | 0.304409, n 3 (no interval) |
| input_assay:H3K36me3 | 0.00190644, n 2 (no interval) |
| input_assay:H3K4ac | -0.00384327, n 1 (no interval) |
| input_assay:H3K4me1 | 0.00646338 [-0.0820335, 0.215307], n 6 |
| input_assay:H3K4me2 | 0.766687, n 1 (no interval) |
| input_assay:H3K4me3 | 0.313345 [0.0044967, 0.524591], n 16 |
| input_assay:H3K79me1 | -0.199673, n 1 (no interval) |
| input_assay:H3K79me2 | 0.0728889, n 4 (no interval) |
| input_assay:H3K9ac | -0.0711622, n 4 (no interval) |
| input_assay:H3K9me3 | -1.42177, n 2 (no interval) |

## Top 5 targets by share of clipped top-1 % bins

| track | assay | share top-1 % | ratio clipped | ratio unclipped |
|---|---|---|---|---|
| C12M16 | H3K27ac | 0.0729143 | 0.119697 | 0.196645 |
| C03M02 | DNase-seq | 0.0700778 | 0.53464 | 0.207168 |
| C24M25 | H3K79me2 | 0.0594947 | 0.25102 | 0.246523 |
| C12M32 | H4K20me1 | 0.0450607 | 1.16813 | 0.454024 |
| C18M25 | H3K79me2 | 0.0381884 | 2.05969 | 1.01621 |

## What this tells us

27 of 43 targets have at least one clipped top-1 % bin, and the median target has 1.31969e-05 of its top-1 % bins clipped.
Clipping concentrates in the input assays H3K4me2, H3K9ac, H3K79me2 and the cells C03, C12, C34.
In clipped top-1 % bins the prediction-to-truth ratio differs from the unclipped ones by 0.299219 [0.0044967, 0.491282], n 27; the interval reads gain.
The gate reads gate_retrain = no, so the log1p input-channel retrain (B2) stays closed.
The next lead: the low peak height on blind is not explained by the input clamp; look at the output side (conversion, the PE fold).
