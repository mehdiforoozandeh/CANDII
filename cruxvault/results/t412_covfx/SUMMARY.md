# Covariate transforms (covfx): summary

Each covariate part has one transform that replicates its mechanism. Each transform was scored
on held-out real experiments against no transform (identity) and against a random transform. The
15 paired-end fold experiments (`tools/t412/pefold_exclude.txt`) never entered. Numbers come
from `<name>/result.json`; the reasoning is in `<name>/REPORT.md`. A gain is the drop of the
part's pinned metric (lower is better), as the mean over held-out experiments with its 95 %
bootstrap interval, i.e. mean [lo, hi]. The depth-matched null is the parent track binomially
thinned to the view's read count (see "Systemic finding" below).

| covariate part | mechanism (one line) | metric | verdict | gain over identity | gain over random | gain over depth-matched null | n held-out |
|---|---|---|---|---|---|---|---|
| depth 0.50 | a lower depth keeps a random subset of the deduplicated fragments: Binomial(c, q) per bin | m_ks25_raw | pass, wired | 0.220 [0.190, 0.250] | 0.138 [0.119, 0.157] | not applicable (the transform is the null) | 42 |
| depth 0.25 | as above | m_ks25_raw | pass, wired | 0.370 [0.327, 0.416] | 0.198 [0.170, 0.229] | not applicable | 42 |
| depth 0.125 | as above | m_ks25_raw | pass, wired | 0.476 [0.425, 0.527] | 0.289 [0.251, 0.330] | not applicable | 42 |
| dedup (nodedup) | dedup removes PCR copies and saturates strong bins (few distinct 5' positions per bin) | m_lr_signal | pass, wired | 0.030 [0.020, 0.041] | 0.077 [0.048, 0.107] | not measured; equals identity under CPM (dedup review) | 42 |
| mapq 0 | the MAPQ filter drops multi-mappers (spread over repeat copies) and near-unique reads, per map stratum | m_lr_rmse | pass, wired | 0.563 [0.499, 0.615] | 0.243 [0.217, 0.269] | 0.564 [0.500, 0.616] | 42 |
| read length crop 36 | a shorter read loses reads that start in low-mappability bins; the mate rescues most of them for paired-end | m_lr_rmse | pass, wired | 0.077 [0.055, 0.094] | 0.212 [0.145, 0.252] | 0.076 [0.053, 0.093]; 6 of 6 better | 6 |
| read length crop 50 | as above | m_lr_rmse | pass, wired | 0.043 [0.038, 0.049] | 0.121 [0.113, 0.129] | 0.043 [0.038, 0.049]; 5 of 5 better | 5 |
| run type se (accessibility) | read 1 only: half the cuts, and no mate rescue in repeats | m_lr_rmse | fail (ruled), not wired | 0.024 [0.016, 0.032] | 0.041 [0.030, 0.052] | 0.008 [-0.007, 0.020] | 7 (leave-one-out) |
| run type ext (ChIP extension) | the pileup extends each read by `ext_extsize`; a new extension rescales and blurs | m_one_minus_r25 | pass on the metric, not wired (the gain is denoising) | 0.024 [0.008, 0.041] | 0.012 [0.009, 0.016] | not measured; a wrong-direction blur gained 0.022 [0.016, 0.029] | 10 |
| lab and platform | PCR and the sequencer scale each fragment by a smooth GC curve per lab | m_gc_curve | fail, not wired | 0.063 [-0.009, 0.133] | 0.115 [0.049, 0.178] | not measured | 39 |
| library (replicates) | a second library has signal fraction f' = k f (latent enrichment) | m_lr_signal | fail, not wired (only the spread per class is used) | 0.060 [0.016, 0.119] | 0.018 [-0.023, 0.073] | noise null instead: real minus Poisson null 0.049 [0.005, 0.104] | 26 |
| antibody, donor | no pair isolates them | none | not testable | none | none | none | 0 |
| pipeline, pipeline version | no pair isolates them | none | not testable | none | none | none | 0 |

The random arm is only as fair as each chunk's parameter ranges. For depth 0.50 to 0.125 the
random arm beats identity; for dedup and read length it is worse than identity, so there the
gain over identity is the binding test. Run type se has 7 held-out experiments, all
accessibility; every histone se pair is in the fold. The read-length parts have 6 and 5.

Wired: depth (thin the deduplicated base units, so the arms are nested), read length (`map.se_beta.*`, `map.pe_beta.*`), MAPQ (kept fraction and MAPQ-0 reads per map stratum, `map.mapq_param_set` "calibrated"), dedup (synthgen `_dedup` with P = 40, pe_mult = 100, `dup.<class>.rate`), library enrichment spread per class (a measured prior, not a transform); all in `tools/t412/priors_covfx_v5.json`.

Not wired: lab and platform (GC-curve gain inside the null; the version-4 nuisance draws stay); library transform (no gain over a fair random arm); run type se (no gain over the depth-matched null); run type ext (the gain is denoising: a wrong-direction blur gained almost as much); `dup.<class>.signal_exp` (fitted with a weighting that `_dedup` does not use; version-4 values kept); antibody and donor (not testable: no isolating pair); pipeline and pipeline version (not testable: label only).

## Systemic finding

Three chunks (mapq, read length, run type se) scored their transforms with `m_lr_rmse`. That
metric compares log ratios of CPM with a pseudocount of 0.1 CPM. A view with fewer reads than
its parent has more bins at or near zero, and the pseudocount lifts those bins by a different
amount. So the log ratio moves with depth alone, and a transform that only removes reads can
gain without the right mechanism. The foreman added a depth-matched null to each of these
chunks: the parent binomially thinned to the view's read count, i.e. the same depth with no
mechanism. A part passes only if it also beats this null with an interval above 0. MAPQ and
both read-length crops passed. For them the null was within 0.001 of identity, because those
views keep 94 to 98 % of the reads. Run type se failed: a read-1-only view keeps about half the
reads, and the null explained most of its gain. The library chunk got the same kind of control
(two noise draws of one truth). The dedup metric is under CPM, so its depth-matched null equals
identity. Any later chunk that uses a log-ratio metric with a CPM pseudocount needs the
depth-matched null by default.

## Realism of the wired generator

Three 8-cell average-mode sets on Solar (`realism/REALISM.md`, `realism/realism.json`). All
three gates were warn. Assays passing realism checks 1-3: version 4 8 of 27, version 5
"calibrated" 3 of 27, version 5 "least_squares" 2 of 27. Version 5 lost long-range
autocorrelation (acf_100kb below the real range in 16 assays, against 7 for version 4) and
moved map_slope above the range. So each wired transform passed on its own held-out pairs, but
together they made the base tracks less realistic on this check. The mapq set "calibrated" was
the more realistic of the two.
