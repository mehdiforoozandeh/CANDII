# Library enrichment strength, antibody and donor (t412 covariate chunk C7)

Code: `tools/t412/covfx/library.py`, `tools/t412/covfx/validate_library.py` (commit 4fb47147).
Runs (Solar Slurm): first round 513083-513085 (directional fit; superseded, see "Revision").
Second round 513130 (pinned score, seed 0), 513131 (seed 1), 513132 (strata from the Average),
513133 (Poisson null), 513134 (negative-binomial null), 513135 (measurements), then the write
step (srun). Result: `result.json` in this folder.

## Revision (retry 1)

The first round fitted log k by minimizing `m_lr_signal` on the scored pair itself, at 25 bp,
from replicate A to B. That estimator is biased toward a shrink. A's noise selects its own top
strata, so B regresses toward the mean there, and a smaller k fits better. On chr1 training pairs
the median of the directional 25 bp log k was -0.60 (k = 0.55). Any shrink would have passed the
first round's test. The fit is now the symmetric 1 kb estimate
`d = (log k_AB - log k_BA) / 2`, in which the attenuation of the two directions cancels.
`tests/test_t412_covfx_library.py::test_two_poisson_replicates_of_one_truth_fit_zero` checks
this: on two Poisson draws of one truth the fitted |log k| is below 0.1, and the directional fit
is below -0.2. The random arm now draws log k from Normal(0, sqrt(2) x view_snr_sd), the
replicate spread of log k. All measured values now use `in_eic = train` rows only. The
between-experiment k is fitted against a leave-one-out Average. All 232 tracks were inside the
Average, so the leave-one-out step mattered. The first-round pass is withdrawn.

## Sources

- Landt et al. 2012, "ChIP-seq guidelines and practices of the ENCODE and modENCODE consortia",
  Genome Research 22:1813. ChIP quality depends on antibody specificity and on the enrichment
  that the immunoprecipitation (IP) reaches. https://genome.cshlp.org/content/22/9/1813
- ENCODE 3 antibody characterization standards (February 2014). A lot is approved only after a
  primary and a secondary characterization, so each lot is characterized on its own.
  https://gwips.ucc.ie/ENCODE/protocols/dataStandards/Antibody_Characterization_ENCODE3_February2014.pdf
- ENCODE standards for histone-modification antibodies (2008): peptide-competition and mass-spec
  tests for cross-reactivity.
  https://gwips.ucc.ie/ENCODE/protocols/dataStandards/Standards_for_characterizing_histone_modification_antibodies_2008_Nov.pdf
- ENCODE histone ChIP-seq standards and pipeline: https://encodeproject.org/chip-seq/histone-encode4
- Egelhofer et al. 2011, Nat Struct Mol Biol 18:91. Of over 200 histone-modification antibodies,
  more than a quarter failed specificity tests, and over 20% of the specific ones failed in ChIP.
  https://www.nature.com/articles/nsmb.1972 (author manuscript https://pmc.ncbi.nlm.nih.gov/articles/PMC3017233)
- Busby et al. 2016, Epigenetics & Chromatin 9:49. Polyclonal lots vary and need validation per
  lot. Monoclonal and polyclonal antibodies, and two lots of one monoclonal antibody, gave similar
  ChIP-seq, except for H3K27ac. https://pmc.ncbi.nlm.nih.gov/articles/PMC5097419
- Shah et al. 2018, Mol Cell, 52 H3K4-methyl antibodies. Many do not tell me1, me2 and me3 apart,
  and ChIP-seq replicates made with different antibodies can differ strongly.
  https://pmc.ncbi.nlm.nih.gov/articles/PMC6173622
- Kasowski et al. 2013, Science 342:750. Chromatin states differ between 19 human donors, with
  enhancers the most variable. https://dspace.mit.edu/handle/1721.1/100726
- Max Libbrecht, sprint 27 `report_details.md` (section "Can a library's enrichment be predicted
  from its cell type?"). Library strength (read density over the Average's top 1% of regions)
  differs by a factor of 2.5 within an assay, i.e. one SD of log strength = ln 2.5 = 0.92. The
  factor is 2.0 (log SD 0.69) without one near-empty library. n = 286 libraries.
  https://github.com/mlibbrecht/01_2026-10-19_research/blob/HEAD/projects/03_2026-10-20_epi_imputation/sprints/27_2026-12-05_eic_recipe/report_details.md
  The Fir notes mirror named in the brief (`/project/def-maxwl/maxwl/epi_imputation/notes_mirror/`)
  does not exist (checked 2026-12-10), so I read the report from GitHub.

## Mechanism

A library is a mixture `a = f S + (1 - f) b`. S is the signal shape and b the background shape,
both with mean 1. f is the signal fraction, a quantity like FRiP (fraction of reads in peaks).
Antibody affinity and specificity, the lot, IP efficiency, chromatin input and fixation set f. The
table records the antibody lot (`antibody`) and the donor (`donor`), but not f. So f is latent,
and a second library of the same biology has `f' = k f`. A donor change acts on S locally
(Kasowski 2013), not on the overall enrichment.

## Formula

    a' = max(b + k (a - b), 0.02 * mean b),  renormalized to the total of a over valid bins
       = k f S + (1 - k f) b   (when k f <= 1)

The formula has one parameter, `log_k`. `b` is the control Average (`ctx["bg"]`) scaled to the
total of `a`. DNase-seq and ATAC-seq have no control, so `b` is flat. The formula is GENERATOR.md
version 4. When both rows carry the latent `log_enrich`, `k = exp(log_enrich_to - log_enrich_from)`.
The fit is `d = (log k_AB - log k_BA) / 2`. Each directional log k minimizes `m_lr_signal` on 1 kb
sums of chr1 (bounded search over [-4, 3]).

## Measured parameters (in_eic = train only)

All values are on chr1. Intervals are 95% bootstrap intervals over experiments or tracks.

| quantity | value [95% CI] | n | how |
|---|---|---|---|
| between-experiment sigma of log k, all classes | **0.713** [0.631, 0.792] | 232 tracks, 30 assays | each training pooled base track against its leave-one-out assay Average, 1 kb; centred per assay; pooled within-assay SD |
| sigma, histone (broad + narrow) | **0.745** [0.660, 0.827] | 212 tracks, 28 assays | same |
| sigma, broad histone / narrow histone | 0.829 [0.670, 0.980] / 0.682 [0.599, 0.756] | 83 / 129 | same |
| sigma, accessibility (DNase + ATAC), weak | **0.157** [0.100, 0.208] | 20 tracks, 2 assays (16 DNase, 4 ATAC) | same; only 2 assays, so this estimate is weak |
| sigma, DNase-seq / ATAC-seq | 0.121 [0.082, 0.160] / 0.274 [0.084, 0.390] | 16 / 4 | same |
| replicate spread RMS(d), neither differs (train) | 0.302 [0.237, 0.365] | 134 experiments | d at 1 kb |
| replicate spread RMS(d), antibody differs (train) | 0.440 [0.310, 0.556] | 28 | same |
| replicate spread RMS(d), donor differs (train) | 0.221 [0.091, 0.266] | 3 | same |
| `view_snr_sd` (per-library replicate jitter) | 0.213 | 134 | 0.302 / sqrt 2 |
| symmetric d over training pairs | median -0.008, RMS 0.335, p10 to p90 -0.33 to 0.36 | 175 pairs | the fit's estimator |
| directional 25 bp log k (the first-round estimator) | median -0.60, p10 -1.76, p90 0.45 | 175 pairs | biased toward a shrink |
| sigma_z: 2 kb residual log SD, Poisson part removed | median 0.474 [0.450, 0.503]; p10 to p90 0.32 to 0.69 | 175 pairs | upper bound; also holds overdispersion |

Spread of s_l: sigma = 0.71 overall. Histone marks are 0.75 (a factor of 2.1 per SD). This agrees
with Max's 0.69 to 0.92. Accessibility is 0.16, but it rests on 2 assays and 20 tracks, so it is a
weak estimate. Caveat: k against the Average mixes two effects. One is library strength. The
other is how strong this cell type's peaks are against the mean over cell types. So sigma is an
upper bound for library strength alone. The replicate spread (0.30 between two libraries of one
experiment, 0.21 per library) has no cell-type part and is a lower bound.

Antibody and donor (all experiments, the brief's groups 36 / 4 / 151). Antibody RMS(d) is 0.425,
above the upper end of the neither interval (0.380). The difference antibody - neither is +0.109
[-0.025, +0.233] (two-sample bootstrap), so it is not established. Donor RMS(d) is 0.209, below
the neither interval, and rests on 4 experiments. No transform is scored for these parts. Both
parts are `not testable`, with the difference stored only as `rms_d_minus_neither`.

## Validation

Part `replicates`: 26 held-out (`in_eic = val`) experiments, 28 pairs. The fit is per pair on
chr1 and the score is on chr8 + chr21. Pinned metric `m_lr_signal` (strata from replicate A);
lower is better. Identity = replicate A. Random = log k ~ Normal(0, 0.302), 20 draws.

| part | mode | n_fit | n_held | transform | identity | random | gain vs identity [95% CI] | gain vs random [95% CI] | verdict |
|---|---|---|---|---|---|---|---|---|---|
| replicates | val | 1 | 26 | 0.3999 | 0.4603 | 0.4179 | 0.0605 [0.0159, 0.1194] | 0.0181 [-0.0226, 0.0728] | fail |
| antibody | measured | - | 0 | - | - | - | - | - | not testable |
| donor | measured | - | 0 | - | - | - | - | - | not testable |

Seed noise. With random seed 1, the random arm scored 0.4304 and the gain vs random was 0.0305
[-0.0113, 0.0849]. Both seeds put 0 inside the interval. The transform and identity arms are
deterministic.

Fitted log k on the 28 held-out pairs: median 0.026, RMS 0.378.

Null control. Each held-out pair was replaced by two independent draws of one truth `T = A + B`
at the real per-chromosome depths of A and B. The true log k of these pairs is 0. They were
fitted and scored exactly as the real pairs. The rule was fixed before the null was scored: the
evidence is void if the Poisson null's gain vs identity has its lower end above 0 and is at least
half the real gain.

| arm | gain vs identity [95% CI] | gain vs random [95% CI] | fitted log k RMS |
|---|---|---|---|
| real pairs | 0.0605 [0.0159, 0.1194] | 0.0181 [-0.0226, 0.0728] | 0.378 |
| Poisson null | 0.0112 [0.0089, 0.0133] | -0.0115 [-0.0210, -0.0020] | 0.017 |
| negative-binomial null (size 5) | 0.0099 [0.0075, 0.0121] | -0.0286 [-0.0378, -0.0195] | 0.017 |
| real minus Poisson null (paired over experiments) | 0.0493 [0.0054, 0.1037] | - | - |

The null gain is 18% of the real gain, so it is not similar under the rule. The real gain over
identity exceeds the null by 0.049 [0.005, 0.104]. The small null gain (0.011) comes from the
expected-value prediction. It is a smooth float track, and the pinned per-stratum mean log ratio
favors a smooth prediction slightly.

Secondary: the same pairs scored with strata from the assay Average (unpinned; the fit is
unchanged). Transform 0.1531, identity 0.1759, random 0.1919. Gain vs identity 0.0228
[0.0104, 0.0363]. Gain vs random 0.0388 [0.0278, 0.0481]. Both intervals lie above 0 under the
independent stratifier.

Secondary: map-stratum `lr_rmse` was transform 0.0623, identity 0.0666 and random 0.0800. The
mean log ratio per map stratum, transform / identity:

| map stratum | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---|---|---|---|---|---|---|---|---|
| transform | 0.037 | 0.067 | 0.060 | 0.061 | 0.043 | 0.030 | 0.029 | 0.029 | 0.029 |
| identity | -0.004 | 0.017 | 0.025 | 0.026 | 0.011 | 0.003 | 0.003 | 0.003 | 0.002 |

The transform is worse in strata 0 to 3 for two reasons. First, the prediction is an expected
value with no zeros, so log((pred + 0.1)/(obs + 0.1)) is positive in every bin where B has 0.
This gives a floor of about 0.03 in every stratum. The null shows the same floor (transform
0.028 to 0.031 in all strata, identity 0.000 to 0.023). Second, strata 0 to 3 are the most
mappable bins, where the peaks are. Changing k moves reads between peaks and background, and a
wrong k (the per-pair d has noise of about 0.3) shows up as level error there. Identity is
biased there too (0.017 to 0.026), from replicate differences. Overall `lr_rmse` is lower for the
transform. Other secondary metrics (transform / identity / random): r25 0.539 / 0.533 / 0.538;
r1k 0.700 / 0.684 / 0.694; top1_err 0.204 / 0.323 / 0.319. ks25 (0.526 / 0.197) and
zero_frac_err (0.516 / 0.131) are worse only because the expected value has no zeros.

Reading. Under the pinned metric, the transform beats identity, and that gain exceeds the null.
It does not beat the random arm, a draw of log k from the replicate spread itself. The per-pair
fit of k is as noisy (RMS 0.38) as the spread it estimates (0.30 between replicates). So on
held-out replicate pairs, a fitted k is not better than a random k of the right size. Under the
Average stratifier the transform beats both arms. That result is secondary and unpinned, and the
pinned verdict stands.

## Wiring note for C9a

- Stage `rate`. In average mode, `_gen_view` already applies `S = max(b + k (eta z - b), 0.02)`
  with `k = s_l x lab snr x view jitter`. The form needs no change.
- `to_priors`: `library.enrich_logsd` = 0.7127 (was 0.9) and `view.snr_sd` = 0.2133 (was 0.1).
  The pinned verdict is fail, so these are measured spreads, not a validated transform. Whether
  to wire them is C9a's call under the plan's rule.
- Per-class SD, if wired: histone 0.745 (212 tracks). Accessibility 0.157 is weak (2 assays,
  20 tracks). It needs a change where `_gen_cell_average` draws `cell.lib_s`.
- `antibody_id` and `donor_id` stay labels. No antibody effect beyond replicate spread is
  established, and the donor test has 4 experiments.
- `z_logsd` = 0.47 is an upper bound and is not mapped to a key.

Verdict: fail
