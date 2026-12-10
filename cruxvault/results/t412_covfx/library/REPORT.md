# Library enrichment strength, antibody and donor (t412 covariate chunk C7)

Code: `tools/t412/covfx/library.py`, `tools/t412/covfx/validate_library.py` (commit f92362d4).
Runs: Solar Slurm jobs 513083 (score, seed 0), 513084 (score, seed 1), 513085 (measurements),
then the write step (srun, under 1 min). Result: `result.json` in this folder.

## Sources

- Landt et al. 2012, "ChIP-seq guidelines and practices of the ENCODE and modENCODE consortia",
  Genome Research 22:1813. ChIP quality depends on the specificity of the antibody and on the
  enrichment that the immunoprecipitation (IP) reaches. https://genome.cshlp.org/content/22/9/1813
- ENCODE 3 antibody characterization standards (February 2014). A lot is approved only after a
  primary and a secondary characterization. So characterization is per lot, and lots differ.
  https://gwips.ucc.ie/ENCODE/protocols/dataStandards/Antibody_Characterization_ENCODE3_February2014.pdf
- ENCODE standards for histone-modification antibodies (2008): peptide-competition and mass-spec
  tests for cross-reactivity.
  https://gwips.ucc.ie/ENCODE/protocols/dataStandards/Standards_for_characterizing_histone_modification_antibodies_2008_Nov.pdf
- ENCODE histone ChIP-seq standards and pipeline: https://encodeproject.org/chip-seq/histone-encode4
- Egelhofer et al. 2011, Nat Struct Mol Biol 18:91. Of over 200 histone-modification antibodies,
  more than a quarter failed specificity tests, and over 20% of the specific ones failed in ChIP.
  https://www.nature.com/articles/nsmb.1972 (author manuscript https://pmc.ncbi.nlm.nih.gov/articles/PMC3017233)
- Busby et al. 2016, Epigenetics & Chromatin 9:49. Polyclonal antibodies vary between lots and
  each lot must be validated again. Monoclonal and polyclonal antibodies gave similar ChIP-seq
  results, and so did two lots of one monoclonal antibody. H3K27ac was the exception.
  https://pmc.ncbi.nlm.nih.gov/articles/PMC5097419
- Shah et al. 2018, Mol Cell, 52 H3K4-methyl antibodies. Many do not tell me1, me2 and me3
  apart. ChIP-seq "replicates" made with different antibodies can differ strongly, even under
  ENCODE protocols. https://pmc.ncbi.nlm.nih.gov/articles/PMC6173622
- Kasowski et al. 2013, Science 342:750. Histone-mark chromatin states differ between 19 human
  donors (lymphoblastoid lines), with enhancers the most variable.
  https://dspace.mit.edu/handle/1721.1/100726
- Max Libbrecht, sprint 27 report (`report_details.md`, section "Can a library's enrichment be
  predicted from its cell type?"). Library strength (read density over the Average's top 1% of
  regions) differs by a factor of 2.5 within an assay, i.e. one SD of log strength = ln 2.5 = 0.92.
  The 10th to 90th percentile is 0.42 to 2.57 times typical. Without one near-empty library the
  factor is 2.0 (log SD 0.69). n = 286 libraries.
  https://github.com/mlibbrecht/01_2026-10-19_research/blob/HEAD/projects/03_2026-10-20_epi_imputation/sprints/27_2026-12-05_eic_recipe/report_details.md
  The brief named the Fir notes mirror (`/project/def-maxwl/maxwl/epi_imputation/notes_mirror/`).
  That path does not exist on Fir (checked 2026-12-10), so I read the same report from GitHub.

## Mechanism

A library is a mixture of signal and background reads: `a = f S + (1 - f) b`. Here S is the
signal shape, b is the background shape (both mean 1), and f is the signal fraction, a quantity
like FRiP (fraction of reads in peaks). Antibody affinity and specificity, the lot, IP efficiency,
chromatin input and fixation set f. ENCODE records the antibody lot as `antibody` and the donor
as `donor`. Neither records f. So f is latent, and a second library of the same biology has
`f' = k f`. A donor change acts differently: it changes S locally (Kasowski 2013). It does not
change the overall enrichment.

## Formula

    a' = max(b + k (a - b), 0.02 * mean b),  renormalized to the total of a over valid bins
       = k f S + (1 - k f) b   (when k f <= 1)

The formula has one parameter, `log_k`. `b` is the control Average (`ctx["bg"]`) scaled to the
total of `a`. DNase-seq and ATAC-seq have no control, so `b` is flat. This is GENERATOR.md
version 4 (`S_l = max(b + k_l (eta z_l - b), 0.02)`) applied to a track. When both rows carry
the latent float `log_enrich`, `k = exp(log_enrich_to - log_enrich_from)`. `rng` gives a Poisson
draw. The per-pair fit is a bounded scalar search over log k in [-4, 3]. It minimizes the pinned
metric `m_lr_signal` on chr1, with signal strata taken from replicate A.

## Measured parameters

All values are on chr1. Intervals are 95% bootstrap intervals over experiments (or tracks).

| quantity | value [95% CI] | n | how |
|---|---|---|---|
| between-experiment sigma of log k, all classes | **0.647** [0.570, 0.725] | 232 tracks | log k of each training pooled base track against its assay Average, at 1 kb; centred per assay; pooled within-assay SD |
| sigma, broad histone | 0.750 [0.599, 0.905] | 83 | same |
| sigma, narrow histone | 0.621 [0.536, 0.699] | 129 | same |
| sigma, DNase-seq | 0.120 [0.081, 0.158] | 16 | same |
| sigma, ATAC-seq | 0.124 [0.076, 0.159] | 4 | same |
| replicate spread RMS(d), neither antibody nor donor differs | 0.315 [0.247, 0.380] | 151 experiments | d = (log k_AB - log k_BA)/2 at 1 kb; the noise attenuation cancels in the difference |
| replicate spread RMS(d), antibody differs | 0.425 [0.311, 0.528] | 36 experiments | same |
| replicate spread RMS(d), donor differs | 0.209 [0.135, 0.263] | 4 experiments | same |
| replicate spread, read length or run type differs (dropped) | 0.054 | 2 experiments | not used |
| per-library replicate jitter (`view_snr_sd`) | 0.223 | 151 | RMS(d) of the neither group / sqrt 2 |
| sigma_z: 2 kb residual log SD, Poisson part removed | median 0.463 [0.448, 0.492]; p10 to p90 0.29 to 0.69 | 203 pairs | upper bound; it also holds overdispersion |
| fitted per-pair log k at 25 bp (the scored estimator) | median -0.60, p10 -1.72, p90 0.44 | 203 pairs (28 held-out pairs: median -0.56) | fit A to B on chr1 |

Spread of the enrichment strength s_l: sigma = 0.65 (all classes), i.e. a factor of 1.9 per SD.
Max's top-1% strength gives 0.92 with the near-empty library and 0.69 without it. My 0.65 agrees
with the second value. The classes differ: histone marks are 0.62 to 0.75 and accessibility
assays are 0.12. One pooled `library.enrich_logsd` overstates the spread for DNase-seq and
ATAC-seq about fivefold.

Spread of z_l: about 0.46 log SD at 2 kb. This is an upper bound. The residual also holds PCR
overdispersion and any GC or mappability difference between the replicates.

The fitted 25 bp log k values are mostly negative (median k = 0.55). At 25 bp, replicate A is a
noisy estimate of the shape, so its highest bins regress toward the mean in B. The per-pair k
corrects for this attenuation as well as for any true enrichment difference. The symmetric 1 kb
measure d removes the attenuation, and its spread (0.32) is the true within-experiment difference.

Antibody and donor parts. The antibody point estimate (0.425) lies above the upper end of the
neither interval (0.380). By the rule in the brief, the antibody part is therefore testable. The
two-sample bootstrap of the difference RMS(d) antibody - RMS(d) neither is +0.109
[-0.025, +0.233]. The interval includes 0, so `result.json` records the antibody part as `fail`.
This means an antibody change shows no enrichment spread beyond replicate noise that this data
can establish. The donor spread (0.209, 4 experiments) lies below the neither interval, so the
donor part is `not testable`. Neither part is pinned, so neither changes the chunk verdict.

## Validation table

Part `replicates`: 26 held-out (`in_eic = val`) experiments, 28 pairs. The fit is per pair on
chr1 and the score is on chr8 + chr21. Metric `m_lr_signal`; lower is better. Identity =
replicate A unchanged. Random = log k drawn uniformly in [-1.8, 1.8], mean of 20 draws.

| part | mode | n_fit | n_held | transform | identity | random | gain vs identity [95% CI] | gain vs random [95% CI] | verdict |
|---|---|---|---|---|---|---|---|---|---|
| replicates | val | 1 | 26 | 0.2283 | 0.4603 | 0.4408 | 0.2321 [0.1637, 0.3203] | 0.2126 [0.1676, 0.2729] | pass |
| antibody | measured | - | 0 | - | - | - | 0.1094 [-0.02546, 0.2331] (RMS(d) difference, not a score) | same | fail |
| donor | measured | - | 0 | - | - | - | - | - | not testable |

Seed noise. With random-arm seed 1 (job 513084), the random arm scored 0.4600 and the gain vs
random was 0.2317 [0.1764, 0.3035]. The seed-to-seed change (0.019) is less than a tenth of the
gain. The transform and identity arms are deterministic. The transform beat identity on 26 of 26
experiments.

Secondary metrics (`common.metrics`, mean over held-out pairs; transform / identity / random):

| metric | transform | identity | random |
|---|---|---|---|
| lr_rmse (map strata) | 0.133 | 0.067 | 0.112 |
| r25 | 0.569 | 0.533 | 0.532 |
| r1k | 0.716 | 0.684 | 0.675 |
| top1_err | 0.473 | 0.323 | 0.541 |
| ks25 | 0.537 | 0.197 | 0.541 |
| zero_frac_err | 0.516 | 0.131 | 0.516 |

The transform improves the correlations and the pinned signal-stratum metric. It worsens the
map-stratum bias, the top-1% share, ks25 and the zero fraction. ks25 and the zero fraction get
worse because the scored prediction is an expected value with no zeros (`rng=None`) and the
observation is a count track. The worse map-stratum and top-1% errors are real. Shrinking A
toward the control Average moves reads into low-mappability bins and flattens the tallest peaks
more than B has them. The pinned pass therefore shows that one enrichment parameter fixes the
signal-stratum level error between replicates. It does not show that the shrunk track matches
B in every respect.

## Wiring note for C9a

- Stage `rate`. In `_gen_view`, the average mode already applies
  `S = max(b + k (eta z - b), 0.02)` with `k = s_l x lab snr x view jitter`. No change to the
  form is needed.
- `to_priors`: `library.enrich_logsd` = 0.6466 (was 0.9) and `view.snr_sd` = 0.2230 (was 0.1).
- Recommendation (not wired): use a per-class enrichment SD. The measured values are
  `library.enrich_logsd.<class>` = broad 0.75, narrow 0.62, dnase 0.12, atac 0.12. This needs a
  small change where `_gen_cell_average` draws `cell.lib_s`, to read the class key and fall back
  to the pooled key.
- No antibody effect beyond replicate noise was found, so `antibody_id` stays a nuisance label.
  The donor test has only 4 experiments, so `donor_id` stays a label as well.
- `z_logsd` = 0.46 is an upper bound for the existing smooth-field SD. I did not map it to a key,
  because the existing z-field key belongs to the generator's realism tuning (C8).

Verdict: pass
