# Read length (`read_length`) via mappability: transform and validation

Code: `tools/t412/covfx/readlen.py` (transform), `tools/t412/covfx/validate_readlen.py`
(Solar validation), `tests/test_t412_covfx_readlen.py`. Result: `result.json` in this folder.
Solar jobs: 513078 (form choice on the fit pairs), 513099 (default fit and held-out scoring),
513146 (depth-matched null, added later).
Job 513078 was added to `slurm_job_ids` by hand; the result.json written on Solar lists only 513099.

## Sources

1. Karimzadeh, Ernst, Kundaje, Hoffman 2018, Umap and Bismap, NAR,
   <https://pmc.ncbi.nlm.nih.gov/articles/PMC6237805>. Umap maps every k-mer of the genome
   back to the genome; a position is uniquely mappable when its k-mer occurs once. Released
   for k = 24, 36, 50, 100. 18.7% of 24-mers do not map uniquely; the mean single-read
   mappability at 100 bp is 92%. Non-unique regions lie mostly in repeats (SINEs, LINEs).
2. Derrien et al. 2012, Fast computation and applications of genome mappability (GEM),
   PLoS One, <https://pmc.ncbi.nlm.nih.gov/articles/PMC3261895>. Mappability varies strongly
   by region; paired-end reads are named as one remedy for low-mappability regions.
3. ENCODE ChIP-seq pipeline filter code, `chip-seq-pipeline2/src/encode_task_filter.py`,
   <https://github.com/ENCODE-DCC/chip-seq-pipeline2/blob/master/src/encode_task_filter.py>.
   Single-end: `samtools view -F 1804 -q 30`. Paired-end: `-F 1804 -f 2 -q 30`, then
   `samtools fixmate`; a pair is kept as a unit. The default aligner is Bowtie2 and the default
   `mapq_thresh` is 30 (`chip.wdl`,
   <https://github.com/ENCODE-DCC/chip-seq-pipeline2/blob/master/chip.wdl>). The same file
   documents `crop_length`: FASTQs cropped before mapping, as in our crop views.
4. Li 2013, BWA-MEM, <https://arxiv.org/abs/1303.3997>, section "Rescuing missing hits":
   under paired-end alignment, a mate in a repeat is placed by its uniquely aligned partner
   and the insert-size model. Bowtie2 scores a pair as one alignment in the same way.
5. Amemiya, Kundaje, Boyle 2019, The ENCODE Blacklist, Sci Rep,
   <https://pmc.ncbi.nlm.nih.gov/articles/PMC6597582>. Multi-copy regions collect anomalous
   signal and are masked. Our `valid` mask already removes them, so the top map strata here
   are repeats that are not blacklisted.
6. Covariate study, `cruxvault/results/t412/covstudy/COVSTUDY.md` section A: the map strata
   (an empirical multi-mapping proxy from 257 training MAPQ-0 pairs), the crop effects per
   stratum, and the candidate forms of h.

## Mechanism

A read of length L aligns with MAPQ >= 30 only where its L-mer, with a few mismatches, is
unique in the genome (sources 1, 2). The ENCODE filter then drops the other reads (source 3).
A shorter read loses the reads that start in repeat copies. So a crop from L_from to a shorter
L_to removes reads in low-mappability bins and leaves the unique bins nearly unchanged. In the
fit pairs, stratum 0 (the most mappable half of the bins) changed by -0.02 to +0.02 in log
count sum. Under paired-end alignment the mate rescues the read (source 4), so the effect of L
almost disappears. The fit confirms this (below).

## Formula

Per 25 bp bin i in map stratum s(i) (`ctx["mapcls"]`, 0..8) and run type r of the target row
(paired-ended, else single-end):

    rate_to(i) = rate_from(i) * exp( beta_r[s(i)] * (1/L_to - 1/L_from) )

- `rng=None`: the expected value above. With `rng`: binomial thinning of the parent counts
  where the multiplier is below 1 (read loss), and added Poisson reads where it is above 1.
- `beta_r[s]` are absolute (stratum 0 included). Each is the least-squares slope through the
  origin of the per-stratum log ratio of count sums (view over parent) on dh = 1/L_to - 1/L_from.
- A blank read length, or equal lengths, returns x unchanged. A run-type change is not modeled
  here; that is the runtype transform.

Form choice, on the fit pairs only (job 513078). Each training experiment was left out in turn
(31 pairs, 20 experiments): fit on chr1 of the others, score `m_lr_rmse` on chr8 + chr21 of the
left-out pairs. Identity scored 0.0557.

| estimator | h = 1/L | log L | exp(-(L-36)/20) | exp(-(L-36)/40) |
|---|---|---|---|---|
| log ratio of count sums | **0.0141** | 0.0150 | 0.0143 | 0.0146 |
| mean per-bin log CPM ratio | 0.0431 | 0.0430 | 0.0433 | 0.0430 |

The count-sum estimator was 3x better than the per-bin estimator. The four forms of h differed
by less than 7%. 1/L was best, and it is the form that `synthgen.map_logmult` already uses. The
form was frozen (`H_FORM = "inv"`, `ESTIMATOR = "sum"`) before the held-out scoring.

## Measured parameters

`default_params()`: fit on all 31 training crop pairs (crop 36 and crop 50 together, 20
experiments, chr1), job 513099. SD = bootstrap over experiments (200 draws).

| stratum | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---|---|---|---|---|---|---|---|---|
| se_beta | -0.33 | -2.50 | -16.6 | -38.1 | -54.3 | -68.2 | -64.7 | -54.8 | -48.7 |
| se_beta_sd | 0.06 | 0.11 | 0.65 | 1.53 | 1.73 | 2.90 | 3.54 | 4.83 | 5.34 |
| pe_beta | -0.20 | 0.54 | 0.48 | -0.72 | 0.72 | 2.20 | 1.33 | 0.89 | 1.70 |
| pe_beta_sd | 0.17 | 0.16 | 0.16 | 0.19 | 0.28 | 0.12 | 0.16 | 0.13 | 0.21 |

- n: single-end 25 pairs (20 of them from 76 bp parents: 8 crop 36 and 12 crop 50; 17
  experiments; histone, parents 37, 41, 50 and 76 bp). Paired-end 6 pairs (3 experiments; Snyder ATAC-seq, parent 100 bp).
- Implied log multiplier, stratum 0 ... 8:
  - single-end 76 -> 36: -0.00, -0.04, -0.24, -0.56, -0.79, -1.00, -0.95, -0.80, -0.71.
  - single-end 76 -> 50: -0.00, -0.02, -0.11, -0.26, -0.37, -0.47, -0.44, -0.37, -0.33.
  - paired-end 100 -> 36: between -0.01 and +0.04 in every stratum (mate rescue).
- The largest loss is in strata 4 to 6 (q0.95 to q0.995 of the multi-mapping proxy). The top
  strata lose less, because those bins have few unique reads at any read length.
- Misfit. The three 50 bp Ren-lab parents (50 -> 36) lost more in strata 6 to 8 (-0.94 to
  -1.16 at stratum 7) than 1/L predicts (-0.43). One h for all parents does not capture this.
- Noise floor. The 37 -> 36 pair (a 1 bp crop) moved strata 2 to 8 by +0.12 to +0.30, with the
  wrong sign. This gives a per-pair floor of about 0.3 in the tail strata, as in COVSTUDY.md.
  Its weight in the fit is small, because the fit weights each pair by dh squared.
- Extrapolation. Single-end lengths above 76 bp have no pair: 76 -> 100 bp gives +0.05 to
  +0.22 (strata 2 to 8) by the 1/L form only. Every paired-end histone length is extrapolated
  from the 3 ATAC-seq experiments; no paired-end histone crop pair exists outside the fold.

## Validation table

Held-out = the in_eic = val crop pairs outside the fold. All are single-end histone: Bernstein
76 bp parents, plus one Ren-lab 50 bp parent in crop 36. Pinned metric `m_lr_rmse` (lower is
better), identity = parent unchanged, random = 20 uniform draws of the 18 betas in [-150, 50].
Each part is fit on that part's training pairs only (chr1) and scored on chr8 + chr21.
Intervals are 95% bootstrap intervals over experiments.

| part | mode | n_fit | n_held | transform | identity | random | gain vs identity [95% CI] | gain vs random [95% CI] | verdict |
|---|---|---|---|---|---|---|---|---|---|
| crop36 | val | 16 | 6 | 0.01486 | 0.0918 | 0.2264 | 0.07693 [0.05471, 0.09368] | 0.2116 [0.145, 0.2523] | pass |
| crop50 | val | 15 | 5 | 0.008959 | 0.05217 | 0.13 | 0.04321 [0.03827, 0.04893] | 0.121 [0.1125, 0.1292] | pass |

- Every held-out experiment improved over identity (6 of 6 and 5 of 5). The weakest was the
  Ren-lab 50 -> 36 pair (ENCSR054BKO: 0.032 against identity 0.059), as the misfit predicts.
- Per stratum, the crop-36 identity error in strata 3 and 4 (+0.18, +0.16) fell to +0.008 and
  +0.017 under the transform.
- Seed noise. The transform arm is deterministic (`rng=None`). The fit uses every training
  experiment (n_fit 16 and 15 are below `max_fit` 60), so no seed enters it. Only the random
  arm is random, and its gain interval lies far from 0.
- The random arm is weak by design. It draws all 9 betas per run type, stratum 0 included,
  uniformly from (-150, 50), so it moves even the unique bins. It scored worse than identity
  (crop 36: random 0.226, identity 0.092; crop 50: 0.130 and 0.052). The gain vs random is
  therefore close to automatic. The gain vs identity is the binding test for this chunk.
- Run time: 12.8 s per held-out pair (8 cores). The result.json `git_sha` is the label
  `442f8e43+C4`: the run used the uncommitted chunk code; the committed transform differs only
  in `default_params()`, which the scorer does not use.

## Depth-matched null (post-hoc control)

A sibling review found that `m_lr_rmse` rewards any consistent depth difference between two
tracks. With a 0.1 CPM pseudocount, a sparser track has more negative log ratios in low-count
bins. So part of the identity error can come from depth alone. This control is post hoc; the
pinned numbers and the verdict above are unchanged.

- Null: for each held-out pair, the parent is binomially thinned with p = view total / parent
  total (valid bins, chr8 + chr21). The null has the view's depth and no per-stratum change.
  It is scored with the pinned `m_lr_rmse` on the same 11 held-out pairs, as the mean of 20
  draws. Slurm job 513146 (`validate_readlen.py --null`). The job refit the transform with the
  same seed and pairs; all 11 per-experiment transform scores equal the stored ones.
- The crops removed little depth: p was 0.94 to 0.96 (crop 36) and 0.97 to 0.98 (crop 50).
- Seed noise: the SD of the null score over the 20 draws was 2e-5 to 6e-5 per pair. This is
  below 0.2% of every gain below.
- Gain vs depth null = null - transform. Triples are [lo, med, hi] of the bootstrap mean over
  held-out experiments (2000 draws), result.json key `gain_vs_depth_null`.

| part | n_held | transform | identity | depth null | null - identity [lo, med, hi] | gain vs depth null [lo, med, hi] | experiments better than null |
|---|---|---|---|---|---|---|---|
| crop36 | 6 | 0.0149 | 0.0918 | 0.0909 | [-0.0013, -0.0009, -0.0006] | [0.0533, 0.0760, 0.0929] | 6 of 6 |
| crop50 | 5 | 0.0090 | 0.0522 | 0.0519 | [-0.0003, -0.0003, -0.0002] | [0.0380, 0.0429, 0.0486] | 5 of 5 |

- The depth null removed only about 1% of the identity error (crop 36: 0.0918 to 0.0909;
  crop 50: 0.0522 to 0.0519). The identity error is a per-stratum effect: the null kept the
  stratum 3 and 4 excess of +0.13 to +0.22 (crop 36) that the transform removes.
- The transform beats the depth-matched null in both parts. The interval lower bounds lie far
  above 0, and every held-out experiment improved.
- Limit: the counts are MACS2 pileup per 25 bp bin. Thinning per pileup unit is not the same
  as thinning whole reads; it gives less spatially correlated noise. At p >= 0.94 this changes
  the null by far less than the gains above.

## Wiring note for C9a

- Stage `rate`. `to_priors` gives `map.se_beta.<s>`, `map.se_beta_sd.<s>`, `map.pe_beta.<s>`
  and `map.pe_beta_sd.<s>`. The convention matches `synthgen.map_logmult` (a log multiplier per
  unit of 1/L), so no change of form is needed in `ViewSim` or `_gen_view`.
- These betas are absolute: stratum 0 is -0.33 (SE) and -0.20 (PE), i.e. below 0.01 in log for
  any 36 to 100 bp step. `map_logmult` documents stratum 0 = 0; the difference is negligible.
- The SE-to-PE step (`map.sepe.*`) is not fitted here; it belongs to the runtype transform.
- This chunk did not read the version-4 priors file. Compare before replacing its values.

## Not checked

- No Umap track was used; the map strata are the empirical proxy of the covariate study.
- No validation pair exists for paired-end histone crops, single-end lengths above 76 bp, or
  DNase-seq crops.
- The validation has 11 held-out pairs from 6 experiments, 5 of them from one lab (Bernstein).

Verdict: pass
