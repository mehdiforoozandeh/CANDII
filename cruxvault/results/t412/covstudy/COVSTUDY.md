# t412 covariate study: how sequencing covariates change the binned count signal

Tool: `tools/t412/covstudy.py` (job script `tools/t412/covstudy_job.sh`). Big intermediates are on Fir under `/scratch/mforooz/t412/covstudy/`: `features.h5` holds the GC and mappability tracks, `tracks/` and `pairs/` hold one JSON per row, and `arrays/` holds the 1 kb and 200 bp arrays. The files in this folder are the `agg/` outputs: `priors.json` (the generator prior), `results.json` (all measurements), and `crop_pairs.tsv`, `knob_pairs.tsv`, `track_stats.tsv` and `verify_chr12.tsv`.

## Rows used

- Source: Fir `tables/eic_v1_3_1/measurements.tsv`, in_eic = train only. No validation or blind row was opened.
- Prior rows are the training rows minus 2 sets. First, the shifted-setup holdout: the narrow-histone Snyder / paired-end 100 bp experiment ENCSR987PNT (H3K27ac, cell C38), with all its units and views. Second, ChIP controls that no EIC row cites, and controls without a cell (PI ruling). This leaves 42 pooled control tracks.
- The 4 Snyder ATAC-seq experiments are prior rows.
- Loci: chr1, chr8 and chr21, at 25 bp bins, with the genome mask (N bases and blacklist) applied. chr12 is used only for the verification.
- Units: base statistics use the pooled unit of each experiment. There were 678 base tracks computed and 807 view-base pairs. Depth views were subsampled to 156 pairs.

## Counting rule (this sets what each covariate can change)

Counts are the MACS2 fragment pileup at the bin centre (`counting_rule` attribute of each counts.h5).

- Each tagAlign line is extended by `extsize`. For ChIP, `extsize` is the cross-correlation fragment length. For DNase-seq and ATAC-seq, the shift is -75 and the extension is 150 bp.
- A paired-end base row counts both mates as lines (provenance `lines_per_fragment = 2`). The `se` view counts read 1 only.
- Crop views were re-aligned from FASTQ files that were cropped with Trimmomatic (`tools/onion_data/fastq_uniform.py`). Thus a crop view changes the mappability, and a paired-end crop view keeps the mate pairing.

## Mappability proxy

There is no Umap track on Fir; the only `k36.umap` file there is a 113-byte test fixture. I built an empirical proxy from 257 prior MAPQ-0 view / base pairs whose experiments have no crop arm. Call this proxy the "multi-mapping excess": log((mean normalised MAPQ-0 view + 0.1) / (mean normalised base + 0.1)), per bin.

- The bins are split into 9 strata at the quantiles 0.5, 0.75, 0.9, 0.95, 0.98, 0.99, 0.995 and 0.999. The cut points are -0.12, 0.016, 0.59, 1.10, 1.87, 2.25, 2.54 and 3.09. Stratum 0 is the most mappable half of the bins.
- All map-stratum effects below are log ratios relative to stratum 0, after depth normalisation.
- Check: the proxy's rank correlation with an independent crop-36 sensitivity track is -0.55 (from 24 pairs; `results.json` `proxy_check`). That track was built before the ATAC rows returned to the prior set.
- The crop-36 loss is largest in the strata from q0.95 to q0.99 (-0.23). In the extreme strata it returns to about 0. Those bins have few unique reads at any read length, so cropping changes little there.

## A. Within-experiment effects (augmented view vs its own base)

### Read length (crop views)

The effect depends on the parent's run type. Values are means per map stratum, in the order q0-0.5 ... q0.999-1 (`results.json` `read_length_by_run_type.direct_means`).

| parent run type, class | crop | n | strata q0.9-0.95, q0.95-0.98, q0.98-0.99, q0.99-0.995 |
|---|---|---|---|
| single-end, histone | 36 vs 76 | 8 | -0.53, -0.76, -0.99, -0.93 |
| single-end, histone | 50 vs 76 | 12 | -0.22, -0.39, -0.56, -0.54 |
| paired-end, histone | 36 vs 76 | 4 | -0.01, -0.06, -0.16, +0.02 (the 2 top strata are +0.42 and +0.59) |
| paired-end, ATAC-seq (Snyder) | 36 vs 100 | 3 | -0.02, +0.01, +0.03, +0.02 |
| paired-end, held-out ENCSR987PNT | 36 vs 100 | 1 | +0.03, +0.10, +0.22, +0.43 |

- Single-end crops lose up to 63% of the relative signal in low-mappability bins (exp(-0.99) = 0.37). Paired-end crops lose almost nothing, because the mate rescues the alignment.
- Genome-wide coverage per read does not change (`crop_pairs.tsv`, `cov_per_read_ratio` 0.997 to 1.007).
- The GC effect of crop 36 vs 76 is small: from +0.02 (GC < 0.30) to +0.05 (GC > 0.65) (`gc_effect_36vs76_mean`).
- Noise floor: the one 36 vs 37 bp single-end pair (a 1 bp crop) moved the tail strata by +0.17 to +0.30. A single crop pair is therefore not trustworthy below about 0.3 in the tail strata.
- Fit: log(rate_L / rate_Lref) = beta[stratum] x (h(L) - h(Lref)), with h in {1/L, log L, exp(-(L-36)/20), exp(-(L-36)/40)}. The fit is done separately for single-end parents (25 pairs) and paired-end parents (13 pairs).
  - The single-end fit (form 1/L) predicts a gain from 76 to 100 bp of +0.12 to +0.23 in strata q0.9 to q0.995. The forms disagree by a factor of 3 (exp(-(L-36)/20): +0.06 to +0.12; log L: +0.19 to +0.38). This step is extrapolated, because no single-end parent is longer than 76 bp.
  - The paired-end fit predicts a change from 76 to 100 bp between -0.05 and +0.02 in every stratum, i.e. read length barely matters under paired-end alignment.
- Out-of-sample check on the held-out ENCSR987PNT (paired-end 100 bp parent, not in the fit):
  - Crop 50 vs 100: the paired-end fit gives Pearson 0.98 over the strata and RMSE 0.013.
  - Crop 36 vs 100: Pearson 0.71 and RMSE 0.31. The fit predicts +0.26 in the top stratum; the observed value is +0.72.
  - The pooled fit (both run types together, `read_length.forms`) fails both checks: it has the wrong sign, with Pearson about -0.3 on 36 vs 100. This pooled fit is in `priors.json` only for the record.

### Run type (se view = read 1 of a paired-end base)

From `knob_effects`, key `se|1|prior|<class>`. The table gives medians of view minus base. The depth halves, as expected (log coverage ratio -0.39 to -0.74).

| class | n | Pearson(log1p) | log acf-length ratio | map strata q0.98-0.99, q0.99-0.995, q0.999-1 |
|---|---|---|---|---|
| narrow histone | 4 | 0.957 | -0.10 | -0.26, -0.25, -0.10 |
| broad histone | 7 | 0.953 | 0.00 | -0.29, -0.31, -0.21 |
| DNase-seq (36 bp PE base) | 3 | 0.865 | -0.68 | -0.78, -1.16, -1.74 |
| ATAC-seq (100 bp PE base) | 4 | 0.875 | -0.69 | -0.05, -0.02, -0.15 |
| held-out ENCSR987PNT | 1 | 0.988 | -0.02 | -0.57, -0.58, -0.50 |

- For DNase-seq and ATAC-seq, dropping mate 2 halves the autocorrelation length. Each mate marks one cut site, so the two ends of a fragment are no longer both counted.
- At 36 bp (DNase-seq), mate rescue is large in low-mappability bins. At 100 bp (ATAC-seq), it is small.

### MAPQ 0 and no dedup

- MAPQ 0 (n = 286 prior pairs) adds reads in low-mappability bins: +1.0 at stratum q0.9-0.95, +3.4 at q0.98-0.99, and +5.5 to +7.0 at the top stratum (all classes). It lowers Pearson(log1p) to 0.86 to 0.91.
- No dedup (n = 290) has almost no mappability effect (< 0.04). It raises the relative signal in the top signal stratum (relative signal > 16): +0.06 (histone, control), +0.50 (DNase-seq). The held-out Snyder track has the largest duplicate share: log coverage ratio +0.50, against +0.07 to +0.18 in the prior classes.

### Depth (binomial thinning)

156 depth views were checked. No bin exceeds its base. The coverage ratio divided by the thinning fraction is from 0.997 to 1.004. The variance ratio to a binomial thinning of the bin counts has median 1.00 and range 0.99 to 1.38. The values above 1 are expected for paired-end rows, because both mates of a fragment drop together. The thinning is confirmed (`depth_thinning`).

### Verification by a second method (chr12, other loci)

The crop and MAPQ-0 map-stratum effects were recomputed on chr12 (`verify_chr12.tsv`; `results.json` `verify_chr12`).

- Per pair and per stratum, the Pearson correlation between the main loci (chr1, chr8, chr21) and chr12 is 0.86 for crop 36 (27 pairs), 0.93 for crop 50 (25 pairs) and 0.98 for MAPQ 0 (286 pairs).
- The means agree within 0.05 up to stratum q0.95-0.98. In the tail strata they diverge: crop 36 at q0.99-0.995 is -0.40 on the main loci and -0.72 on chr12. These are pooled means over run types. The tail strata are therefore uncertain by about ±0.3.
- A between-experiment cross-check agrees in sign: across prior tracks, `map_slope` rises by +0.39 ± 0.12 per 10 bp of read length (assay fixed effects).

## B. Between-experiment effects (confounded with cell type)

Data: 244 prior non-control, non-ATAC base tracks (`track_stats.tsv`). Each statistic was fitted with OLS on these covariates: log2 depth - 24, (read length - 36)/10, paired end, and lab dummies (reference lab: Bing Ren, UCSD). There are 2 models: one with assay fixed effects, and one with assay plus cell fixed effects. Standard errors come from a cell-cluster bootstrap. All of it is in `results.json` `between.models`.

- ATAC-seq is left out of the regression. All 4 ATAC rows are Snyder lab, so lab and assay cannot be separated.
- No prior cell has the same assay from 2 labs, so there is no direct cross-lab comparison (`same_cell_assay_across_labs` is empty).
- Paired-end coefficients are not distinguishable from 0 for any signal statistic. Example: log top-1% fraction -0.12 ± 0.14.
- Depth is the clearest covariate. Per doubling of depth: log top-1% fraction -0.18 ± 0.04, log autocorrelation length +0.56 ± 0.11, GC slope -0.88 ± 0.21.
- Lab effects are large. The SD of the lab coefficients is 0.24 for the log top-1% fraction and 2.6 for the GC slope (a GC slope is d log(rel) / d GC).
- The QC columns (nsc, rsc, frip and others) are filled for only 40 prior tracks, so those fits are weak.
- `nb_phi_local` is noisy; its log fit has residual SD 3.7. Do not rely on it.

Held-out ENCSR987PNT against the assay-fixed-effect model, with the lab set to the reference: it is far outside the prior distribution.

| statistic | residual (in residual SDs) |
|---|---|
| log top-1% fraction | +4.1 (observed 39% of counts in the top 1% of bins; predicted 6.6%) |
| log mean peak length | +4.6 |
| log 0.999 quantile of the relative signal | +3.7 |
| log zero fraction at coverage 1 | +3.5 |
| log mean domain length | +3.0 |
| log enriched fraction | +2.2 |
| autocorrelation length, GC slope, map slope | +0.7, +0.7, -0.1 |

Its extsize is 402 bp; the median over prior H3K27ac tracks is 191 bp. I take the long cross-correlation fragment length, together with a high duplicate share and a high signal-to-noise ratio, to be the likely cause. This cause is not tested. The regression has no extsize term.

Snyder lab and platform OBI:0002049:
- They are estimable only for ATAC-seq, and only descriptively. Three rows have OBI:0002049 (cells C20, C35, C45). One row has OBI:0002001 (cell C02).
- Top-1% fraction: 0.12, 0.12 and 0.06 on OBI:0002049, against 0.21 on OBI:0002001. Autocorrelation length: 10, 39 and 13 bins, against 55 bins.
- This is one row against three, with cell and depth confounded, so it is not an effect estimate.
- This contrast must not be transferred to the histone classes. No prior histone or DNase-seq row has the Snyder lab or OBI:0002049.
- Nearest histone platforms in the prior rows: OBI:0002001 (145 narrow-histone and 49 broad-histone rows) and OBI:0002002.

## C. Biology priors (prior base tracks, `priors.json` `biology`)

- Per assay (`biology.per_assay`):
  - Signal concentration: the top-1% fraction is 0.28 for H3K4me3, 0.18 for H3K27ac, 0.21 for DNase-seq, 0.07 for H3K27me3, 0.06 for H3K9me3 and 0.04 for the control.
  - Peak length (mean run of enriched bins): 24.7 bins for H3K4me3, 12.9 for H3K27ac, 11.9 for DNase-seq and 5.2 for H3K27me3.
  - Autocorrelation length: 27 bins for H3K4me3, 53 for H3K27ac, 56 for H3K36me3, 8 for H3K27me3 and 6 for the control.
  - Also given per assay: the autocorrelation at 18 lags up to 400 bins, quantiles of the relative signal, GC and mappability curves, and the extsize median.
- Cross-assay correlation: 19 cells have 6 or more assays. Medians of Pearson(log1p relative signal) at 1 kb / 200 bp: H3K27ac with H3K4me1 0.73 / 0.59; H3K27ac with H3K4me3 0.64 / 0.50; DNase-seq with H3K27ac 0.72 / 0.58 (4 cells); H3K27me3 with H3K4me3 0.25 / 0.22; H3K27ac with the control 0.44 / 0.32 (`biology.cross_assay_corr`).
- Same assay across cells at 1 kb: H3K4me3 0.61, H3K36me3 0.60, DNase-seq 0.55, H3K27ac 0.49, H3K27me3 0.48, H3K4me1 0.43, H3K9me3 0.39, control 0.39 (`biology.same_assay_across_cells`).
- Control shape: top-1% fraction 0.04, enriched fraction 0.001, autocorrelation length 6 bins, GC slope -0.16.

## Blind-setup prior (`priors.json` `blind_setup_path`)

This is the predicted per-bin log multiplier (relative to map stratum 0) for moving a track from its class-typical prior setup to the blind setup. It is a sum of measured steps.

Histone: the typical setup is 36 bp single-end (Ren / Bernstein, OBI:0002001); the blind setup is 100 bp paired-end, Snyder, OBI:0002049.
- Step 1, 36 SE to 76 SE: measured, 8 pairs.
- Step 2, 76 SE to 76 PE: measured, 11 se views.
- Step 3, 76 PE to 100 PE: the paired-end fit, inside the 76 to 100 bp range of the paired-end parents.
- Total by stratum q0-0.5 ... q0.999-1: 0, +0.04, +0.27, +0.58, +0.85, +1.29, +1.23, +0.78, +0.72. The standard errors are 0 to 0.10.
- Step 1 dominates. Step 3 is between -0.05 and +0.02.
- So about 10% of bins (q > 0.9) gain 1.8x to 3.6x in relative signal.
- The chr12 check and the 36 vs 37 noise floor put about ±0.3 on the tail strata.

DNase-seq: the typical setup is 36 bp single-end UW; the blind setup is 76 bp paired-end UW.
- Step 1, 36 SE to 36 PE: measured, 3 se views.
- Step 2, 36 PE to 76 PE: the paired-end fit, transferred from histone and ATAC parents.
- Total: 0, -0.03, +0.09, +0.37, +0.54, +0.87, +1.20, +1.25, +1.53. The standard errors are 0.02 to 0.27.
- Dropping mate 2 also halves the autocorrelation length, so going to PE doubles it: log ratio +0.68.

ATAC-seq: the typical prior setup is already 100 bp PE Snyder, and 3 of 4 rows are OBI:0002049. The predicted change is 0.

Lab and platform: not estimable for histone or DNase-seq. `blind_setup.<class>.lab_platform.lab_effect_sd` gives the between-lab SD per statistic, to draw a zero-mean offset. The held-out Snyder H3K27ac track is +3 to +5 residual SDs on concentration and peak length. Thus the true Snyder offset can be much larger than that SD.

## What is measured, extrapolated or not checked

- Measured: the crop effects for single-end 76 / 50 / 41 bp parents and paired-end 76 / 100 bp parents; the se, MAPQ-0, no-dedup and depth effects; all biology statistics.
- Extrapolated: the single-end read-length gain from 76 to 100 bp. Its 3 forms differ by a factor of 3. The blind path does not use it. The DNase-seq paired-end read-length step is transferred from other classes.
- Not checked:
  - No Umap track was used.
  - The blind rows' extsize and fragment length were not read, because blind data are not opened.
  - The regression has no extsize term.
  - `nb_phi_local` is a coverage-level statistic, not a read-level NB dispersion.
  - The crop-36 check track was built before the ATAC rows returned to the prior set (24 pairs instead of 27). The MAPQ-0 proxy is not affected.
  - The files are not in a MANIFEST.tsv, and there is no runall.sh.

## Jobs (Fir, account def-maxwl, CPU)

- 9296887: features and mapproxy.
- 9296888 to 9296895: 8 shards running tracks, pairs and verify, each 4 to 6 min on 8 cores.
- 9296896: first aggregate, under the old holdout rule.
- 9299856 and 9302010: aggregates under the final holdout rule.
- 9296623 was cancelled before it started.
- Total use is about 6 CPU-h.
