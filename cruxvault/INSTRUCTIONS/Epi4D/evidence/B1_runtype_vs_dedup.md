# B1: is the "run type" effect a duplicate-removal effect?

Date: 2026-12-16. Read-only audit. No cluster job ran. Fir and Nibi tunnels were down, so no file on those clusters was checked.
Repo paths are on branch `data-acquisition/t399-epi4d-spec` unless a ref is given. "L" = line number. Max's sprints: `/private/tmp/claude-501/s/873877945596/scratchpad/max_sprints/`.
Terms: SE = single-end, PE = paired-end. "SE rule" = duplicate removal that keys on strand and 5' position. "PE rule" = duplicate removal that keys on both mate positions.

## 0. Verdict

- Histone ChIP-seq: **the effect is duplicate removal.** Six tracks, two independent lines of evidence.
- DNase-seq and ATAC-seq: **existing evidence cannot separate them.** One DNase-seq track leaves 0.70 log2 unassigned. No ATAC-seq track has the arms.
- The cell "PE, duplicate removal off" does not exist for any track of the counterfactual testbed. No existing arm pair isolates run type with duplicate removal off on both sides.

## 1. What each existing measurement compared

### 1.1 The counterfactual testbed (7 tracks; the source of the ranking and of Max's ratios)

- All 7 libraries are PE libraries. The base is a SE **view** of a PE library. Code: `tools/t112/arms.py` L52-54 (`read_length 101, run_type "single-ended"`), L60-76. DNase-seq base: all 8 FASTQs (both mates) "read as 8 single-end runs", `tools/t112/fastq_arms.py` L111-113. ChIP base: the SE JSON's FASTQ list is on Nibi; whether it holds both mates was not checked ("the EIC single-end reprocessing treated both ends as single-end reads", `cruxvault/INSTRUCTIONS/BigDataSet-Dec01/DESIGN.md` L69).
- Arms that exist per track (`cruxvault/results/t112/COUNTERFACTUAL_ARMS.md` L16-22; file names in each `products/<pid>/provenance.json`):

| cell | arm | filter output it was binned from | status |
|---|---|---|---|
| SE view, SE rule on | `base__base` (BAM route), also `mapq__10` (FASTQ re-run, MAPQ 10 in place of 30) | `*.srt.nodup.30M.tagAlign` | exists, 7 tracks (MAPQ 10: 6 ChIP in the ranking tables) |
| SE view, removal off | `dedup__off` | `*.srt.filt.30M.tagAlign` | exists, 7 tracks |
| PE, PE rule on | `pe__pe` | `*.nodup.30M.tagAlign` | exists, 7 tracks |
| PE, removal off | none | | **missing** |

- Every arm was subsampled to the same tag count after the filter: 30 M (ChIP) and 50 M (DNase-seq) (`products/*/covariates.json` `depth`; `arms.py` L38). Duplicate removal ran before the subsample, on 174 M to 240 M reads (sprint 19 L183; `arms.py` L60-70).
- Counting rule for all arms: every tagAlign line adds 1 to each 25 bp bin that the read touches; no extension; both mates are separate lines (`covariates.json` `count_rule`). The run-type comparison therefore holds no fragment-length or extension term.
- **So "run type" in the ranking = (SE view + SE rule) against (PE + PE rule).** Both sides were duplicate-removed, each by its own rule. Max's ratios 0.53 (H3K4me3), 0.42 (DNase-seq), 0.81 (H3K27ac) are this same pair (sprint 19 L161, L173).

### 1.2 The 2 x 2 table, filled from the vault

Metric: log2 of the mean count in the top-1% 25 bp bins, arm over base, counts space, chr19 + chr21. Two peak sets: the base's own top 1% (`cruxvault/results/t133/pairs.tsv`) and one shared set per track (`cruxvault/results/t139/pairs.tsv`). The shared set removes the regression to the mean that the base set has (t133 `DIGEST.md` L23-24). Inside one file all arms of a track use the same bins and the same base, so a difference of two rows is the exact log2 ratio of the two arms.

Shared peak set (t139 `pairs.tsv`, line in brackets):

| track | SE rule on, FASTQ route (MAPQ 10) | SE, removal off | PE, PE rule on | PE, removal off | PE-on minus SE-off |
|---|---|---|---|---|---|
| H3K4me3 C19M22 | -0.059 (L113) | +1.275 (L108) | +1.272 (L114) | not measured | -0.003 |
| H3K27ac C19M16 | -0.127 (L83) | +0.248 (L78) | +0.258 (L84) | not measured | +0.009 |
| H3K4me1 C07M20 | -0.196 (L11) | -0.052 (L6) | -0.069 (L12) | not measured | -0.016 |
| H3K9me3 C07M29 | -0.334 (L41) | -0.266 (L36) | -0.288 (L42) | not measured | -0.022 |
| H3K27me3 C40M17 | -0.314 (L143) | -0.273 (L138) | -0.234 (L144) | not measured | +0.039 |
| H3K36me3 C40M18 | -0.243 (L173) | -0.096 (L168) | -0.118 (L174) | not measured | -0.022 |
| DNase-seq C12M02 | not in table | +2.552 (L62) | +1.856 (L66) | not measured | -0.696 |

Base peak set (t133 `pairs.tsv`): SE-off / PE-on = H3K4me3 1.3063 / 1.3052 (L108, L114); H3K27ac 0.051 / 0.062 (L78, L84); H3K4me1 -0.335 / -0.354 (L6, L12); H3K9me3 -0.984 / -1.004 (L36, L42); H3K27me3 -0.892 / -0.869 (L138, L144); H3K36me3 -0.430 / -0.451 (L168, L174); DNase-seq 2.569 / 1.870 (L62, L66). Differences: -0.001, +0.010, -0.019, -0.020, +0.023, -0.021, -0.699.

Two readings of this table:

1. On all 6 ChIP tracks, PE with the PE rule equals the SE view with removal off within 0.04 log2 (3%). The resampling floor of this metric is 0.003 to 0.009 (t139 `DIGEST.md` L53-79).
2. The ranking medians "paired-end 0.35 narrow / 0.87 broad" and "duplicate removal off 0.34 / 0.89" (t133 `ranking.tsv`) are mostly an artifact of the base peak set. The MAPQ 10 arm, a FASTQ re-run that is close to the base, moved the same tracks by -0.476 (H3K4me1, t133 L11) and -0.924 (H3K27me3, t133 L143). On the shared set the broad-mark values of PE, removal off and MAPQ 10 are 0.234, 0.266, 0.314 (t139 `DIGEST.md` L68, L62, L67). For broad marks neither knob has an effect above the near-identity arm.

### 1.3 Duplicate removal inside one run type (other libraries)

`origin/main:cruxvault/results/t412/covstudy/knob_pairs.tsv`, rows `knob = nodedup`, column `sig_16-1e+18` (natural-log change of the relative signal in bins above 16x the mean; view minus base), grouped by `base_run_type`. Medians computed for this audit:

| class | SE parent | PE parent |
|---|---|---|
| narrow histone | +0.073 (n=132) | -0.004 (n=3) |
| broad histone | +0.050 (n=74) | -0.002 (n=1) |
| DNase-seq | +0.475 (n=13) | +0.028 (n=2) |
| ATAC-seq | none | +0.025 (n=4) |

The PE rule changed peak height by 0.03 or less on 10 PE libraries. The SE rule changed it by +0.05 to +0.48. These are different libraries at lower read density than the testbed, and the PE groups are small.

### 1.4 Other run-type measurements

| measurement | what it compared | result | source |
|---|---|---|---|
| mate-1-only views of 20 PE training experiments | (mate 1 + SE rule, rho 0.03-0.6) vs (PE + PE rule) | peak ratio median 0.99 for histone marks | sprint 19 L173, L181 |
| same views, relative signal in top stratum | as above | narrow -0.063 (n=3), broad -0.05 (n=1), DNase-seq -0.122 (n=2), ATAC-seq -0.314 (n=4) natural log | `knob_pairs.tsv`, `knob = se`, computed for this audit |
| same views, shape | as above | autocorrelation length halves for DNase-seq (-0.68) and ATAC-seq (-0.69); cause: mate 2 dropped | `origin/main:.../covstudy/COVSTUDY.md` L60-67 |
| between-experiment regression, 244 tracks | PE flag, with depth, read length, lab | log top-1% fraction -0.12 +- 0.14 | same file L94 |
| 31 natural pairs that differ in run type | different experiments, 24 of 31 also differ in lab | no detectable effect; up to 0.08 in level not excluded | sprint 10 L85, L1148 |
| Epi4D pilot, both mates as SE + SE rule | kept lines against PE + PE rule, replicate 1 | 48,852,672 / 50,422,850 = 0.969 (H3K4me1 ENCSR011CSR); 26,991,054 / 27,820,436 = 0.970 (H3K4me3 ENCSR975GZA) | `cruxvault/results/t399/pilot/closeout/collect/views.tsv` rows `pe2se` |
| Epi4D pilot, peak height or Pearson r of that view | | not measured (the `h5` column of those rows is empty) | same file |

## 2. Decomposition of the SE vs PE peak-height difference

Reference for "SE rule on" is the MAPQ 10 arm (same FASTQ route), shared peak set. Caveat: MAPQ 10 is not MAPQ 30; this adds an unmeasured error, small for H3K4me3 (the arm sits 0.059 from the base).

| track | total SE-on to PE-on | from switching the SE rule off | remainder (PE rule + run type, not separated) |
|---|---|---|---|
| H3K4me3 | 1.272 + 0.059 = 1.331 | 1.275 + 0.059 = 1.334 (100.2%) | -0.003 |
| H3K27ac | 0.385 | 0.375 (97%) | +0.009 |
| H3K4me1 | 0.127 | 0.143 | -0.016 |
| H3K9me3, H3K27me3, H3K36me3 | 0.046, 0.080, 0.125 | 0.068, 0.041, 0.147 | -0.022, +0.039, -0.022 |
| DNase-seq (reference = base, BAM route) | 1.856 | 2.552 (137%) | -0.696 |

Saturation formula against the measured ratio (no fitted parameter): predicted 0.55 / 0.52 / 0.88, measured 0.53 / 0.43 / 0.85 for H3K4me3 / DNase-seq / H3K27ac, log-scale r = 0.99 over 7 pairs (sprint 19 L183). From the library's own PE counts: 98% of the H3K4me3 effect and 87% of the DNase-seq effect (sprint 23 L102).

Candidate run-type mechanisms:

| mechanism | size |
|---|---|
| all of them together, ChIP, peak height | at most 0.04 log2, if the PE rule itself is near 0 (supported by 1.3: -0.004, n=3). The two terms could cancel; not excluded without the missing arm. |
| all of them together, DNase-seq, peak height | 0.70 log2 unassigned between the PE rule and run type. Sprint 29 L178 gives a reason on the removal side: DNase I cuts at preferred positions, so removal takes more reads than random collision predicts. |
| MAPQ change from mate rescue | peak height: not measured. Low-mappability bins: mate-1-only views lose -0.26 to -1.74 natural log in the top mappability strata, largest for 36 bp DNase-seq (COVSTUDY.md L60-67). Both-mates-as-SE without realignment keeps the PE MAPQ (DESIGN.md L75): not measured. |
| `-f 2` proper-pair filter | not measured |
| fragment length, cross-correlation estimate vs observed | not measured in counts; the testbed counting rule has no extension |
| mate double counting when both mates are extended | not measured; same reason |
| 5' position coverage | not measured |
| 1 kb shape (1 - Spearman vs base) | PE arm is 0.05 to 0.07 above the removal-off arm on every ChIP track (for example H3K4me3 0.541 vs 0.476, t133 L114, L108). Confounded: 30 M PE tags are 15 M fragments. Genome-wide Pearson r between arms: not measured. |

## 3. Reasoning and second line

Line 1, arm algebra on one library. If run type had its own effect on peak height, PE with the PE rule would differ from the SE view with removal off. It did not on 6 ChIP tracks (0.04 log2 or less), although SE-on to SE-off moved H3K4me3 by 1.33.

Line 2, independent of line 1. (a) The collision formula predicts the size from read density alone, r = 0.99. (b) Where read density is low (rho 0.03-0.6), mate-1-only SE processing gives a ratio of 0.99. (c) On other libraries the PE rule moves peaks by 0.03 or less and the SE rule by +0.05 to +0.48. (d) Across experiments the PE coefficient is not different from 0, and 31 natural pairs show none.

Both lines agree for histone marks. Both lines leave a gap for DNase-seq: 0.70 log2 in line 1, and 0.52 predicted against 0.43 measured in line 2. ATAC-seq has no testbed track; its mate-1-only views show the largest top-stratum change (-0.314, n=4), cause not separated.

Limits: 6 ChIP tracks from 3 cell types and one production group; one DNase-seq track; chr19 + chr21 only; read-overlap counting, so nothing here speaks for the Epi4D fragment-pileup rule.

## 4. Smallest decisive experiment (complete the 2 x 2)

- Tracks, all in the testbed on Nibi: C19M22 (H3K4me3, ENCFF748TKZ), C19M16 (H3K27ac, ENCFF254LWX), C12M02 (DNase-seq, ENCFF211XVI). For ATAC-seq: ENCSR946MAI from the Epi4D pilot on Solar (PE; its PE-on and PE-off line counts exist: 15,935,134 and 17,628,496, `collect/experiments.tsv`).
- Arms: (1) SE view + SE rule = `base__base`, exists. (2) SE view, removal off = `dedup__off`, exists. (3) PE + PE rule = `pe__pe`, exists. (4) **PE, removal off: new**, one FASTQ re-run per track with `paired_end = true` and `no_dup_removal = true`, same 30 M / 50 M subsample. For ENCSR946MAI: both-mates-as-SE filter passes with and without Picard.
- Metric: the t133 quantity on the t139 shared peak set, i.e. log2 ratio of the mean count in the top-1% bins; plus genome-wide Pearson r of 25 bp counts between arms, read against the r of two half-libraries of one arm.
- Pass rule, fixed now. R = log2(arm 4 / arm 2) is run type with removal off. Per assay: "duplicate removal" if |R| <= 0.10 and r(arm 4, arm 2) is not below the half-library r. "Run type beyond duplicate removal" if |R| >= 0.25 or r is below that floor by more than the floor's seed spread. Otherwise add tracks. Prediction for DNase-seq under the removal reading: arm 3 minus arm 4 = about -0.70, R about 0.
- Cost: 3 FASTQ re-runs x 13.4 h median leader wall (max 30.6 h) = 40 h of leader wall time (R4_costs.md section 3). The CPU count of that unit is not stated, so job-h in 4-CPU units is not measured. ATAC-seq: 2 passes x 0.84 job-h per replicate = 1.7 job-h (R4_costs.md section 1; the cost of the pass without Picard is assumed equal).
- Not verified: the testbed FASTQ cache and products are on Nibi `/scratch`, whose purge date was 2026-11-20 (`cruxvault/results/t112/NIBI_PATH.txt`); `t133/config.json` reads products from `/project`. If the cache is gone, each experiment is about 22 GB of FASTQ to fetch again.

## 5. Consequence for the dataset design

**If it is duplicate removal (histone marks now).**
- The causal variables are (1) the removal rule and (2) the read density at the moment of removal. The run-type flag is a proxy for (1) and carries nothing of (2). Record `dedup_rule` (SE-position, PE-fragment, `samtools rmdup` for ChIP-Atlas, off) and the pre-removal read count as covariates. Keep run type as a recorded field.
- Storing counts without removal everywhere is not available: EpiATLAS `noseq.bam` is already filtered (19,695,990 base against 19,698,166 "nodedup" lines, `t399/PILOT.md` L66), ChIP-Atlas has no reads, and counts without removal hold PCR towers (753 tower blocks against 0, sprint 29 L177).
- Fixed rule: the kept-fraction formula restores histone peaks (0.76 to 0.93, sprint 29 L177) and needs a PCR duplication factor per library (sprint 23 L267). Inside the small model it reproduced 51% for H3K4me3 and 0% for DNase-seq (sprint 24 L606-607), because the predicted peaks were too low. The formula is therefore a rule for histone targets, and the both-mates-as-SE view remains the only way to give the model real examples of the SE rule at high read density. Its label must be the removal rule, at full depth, with no depth cap before the view.
- A second view that follows from this verdict: "removal off" for ENCODE rows with an unfiltered BAM gives the unsaturated target for SE libraries, where no PE counterpart exists (0.806 job-h per measurement, R4_costs.md section 1).

**If it is run type beyond duplicate removal (possible for DNase-seq and ATAC-seq).** Keep run type as a taught covariate for accessibility assays, keep the both-mates-as-SE view for them, and expect the formula to fail there (0.69 to 0.76, sprint 29 L178).

**While it is not separated.** The both-mates-as-SE view with the SE rule serves both readings, so the view list does not change. The label changes: record the removal rule and the pre-removal depth beside run type. The decision that waits on the experiment is whether accessibility assays get a fixed rule or stay taught.
