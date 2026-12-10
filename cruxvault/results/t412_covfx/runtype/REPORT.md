# Run type (single-end vs paired-end) and the pileup extension: transform and validation

Chunk C5 of the t412 covariate-transform run (2026-12-10). Code: `tools/t412/covfx/runtype.py`,
`tools/t412/covfx/validate_runtype.py`, tests `tests/test_t412_covfx_runtype.py`. First scoring:
commit 68aba551, Solar job 513116. Rescoring after review (retry 1): commit 3b28ce88, Solar job
513144 (8 cores, 32 min 20 s). Retry 1 added a depth-matched null, narrowed the random range,
scored the inverse direction and added `secondary.json`. The fitted values in `default_params()`
were copied from `params_full.json`; both jobs gave identical values.

## Sources

1. MACS3 `callpeak` documentation, `--shift` and `--extsize`. With `--nomodel`, each read's 5'
   end is moved by `shift` and extended by `extsize` in the 5'->3' direction. The doc gives
   `--shift -100 --extsize 200` as the cut-site recipe for DNase-seq.
   https://github.com/macs3-project/MACS/blob/master/docs/source/docs/callpeak.md
2. ENCODE ChIP-seq pipeline, signal track: `macs2 callpeak ... --nomodel --shift 0 --extsize
   {fraglen} --keep-dup all -B --SPMR`.
   https://github.com/ENCODE-DCC/chip-seq-pipeline2/blob/master/src/encode_task_macs2_signal_track_chip.py
3. ENCODE ATAC-seq signal track: `shiftsize = -round(smooth_win / 2)` with `smooth_win = 150`,
   i.e. shift -75 and extsize 150.
   https://github.com/ENCODE-DCC/chip-seq-pipeline2/blob/master/src/encode_task_macs2_signal_track_atac.py
   (the same file is in https://github.com/ENCODE-DCC/atac-seq-pipeline).
4. Paired-end tagAlign: `bedtools bamtobed -bedpe -mate1`, then one tagAlign line for each mate.
   A paired-end fragment thus gives 2 lines, and each line is extended on its own.
   https://github.com/ENCODE-DCC/chip-seq-pipeline2/blob/master/src/encode_task_bam2ta.py
5. Filters: single-end `samtools view -F 1804 -q 30`; paired-end also needs `-f 2` (properly
   paired) and `fixmate`. A single-end read 1 is kept when its mate did not map. A paired-end
   pair is dropped then.
   https://github.com/ENCODE-DCC/chip-seq-pipeline2/blob/master/src/encode_task_filter.py
6. Cross-correlation fragment length (`frag_len`). For paired-end data, `xcor` calls
   `subsample_ta_pe(..., r1_only=True)`, so the paired-end estimate also comes from read 1 only.
   https://github.com/ENCODE-DCC/chip-seq-pipeline2/blob/master/src/encode_task_xcor.py,
   https://github.com/ENCODE-DCC/chip-seq-pipeline2/blob/master/src/encode_lib_genomic.py
7. phantompeakqualtools `run_spp.R`. It estimates the fragment length as the strand-shift peak
   of the strand cross-correlation. The default shift grid is `-500:5:1500`, so estimates are
   multiples of 5 bp. All 415 `frag_len` values on Solar agree with this.
   https://github.com/kundajelab/phantompeakqualtools
8. Kharchenko, Tolstorukov, Park 2008 (SPP, strand cross-correlation),
   https://doi.org/10.1038/nbt.1508. Landt et al. 2012 (ENCODE ChIP-seq guidelines; NSC and
   RSC), https://doi.org/10.1101/gr.136184.111. Zhang et al. 2008 (MACS),
   https://doi.org/10.1186/gb-2008-9-9-r137.
9. Project data. `cruxvault/results/t412/covstudy/COVSTUDY.md` (se views, Fir) and
   `tools/onion_data/align_views.py`. The `se` view re-aligns the read-1 FASTQ as single-end.

## Mechanism

- Counts are the MACS2 pileup of tagAlign lines at 25 bp bin centers (sources 1 to 3).
  DNase-seq and ATAC-seq use a fixed 150 bp window centered on each cut. ChIP extends each
  read 5'->3' by `ext_extsize`. On Solar, `ext_extsize` equals `frag_len` in all 415 rows that
  have both.
- Paired-end to single-end, for accessibility. Both mates are lines, and each marks one cut. So
  the read-1-only view has the same expected shape at about half the lines, with 2 changes per
  mappability stratum. First, read 1 loses mate rescue in repeats. Second, the single-end
  filter keeps reads whose mate failed (sources 5, 9). The expected change is therefore a
  per-map-stratum multiplier. Dropping mate 2 also removes the paired cuts at fragment
  distance. This shortens the autocorrelation of the drawn track (COVSTUDY, log acf-length
  ratio -0.69), but the expected value does not change.
- Paired-end to single-end, for ChIP at a fixed extension: 1 line per fragment instead of 2,
  with the same kernel (source 4). The mate-rescue term is not testable outside the fold.
- Extension e -> e' (ChIP). Coverage is approximately the fragment-center density convolved
  with a box of width e (when e is close to the true fragment length). A change of extension
  therefore changes the box variance by (e'^2 - e^2) / 12.
- The paired-end `frag_len` is an xcor estimate on read 1 (source 6), not the true fragment
  length. Version 4 of the generator assumes a smaller error for paired-end (`xcor.err_pe_bp`
  20 vs `xcor.err_se_bp` 40). The pipeline code does not support that assumption.

## Formula

Let x be the coverage at `cov_from`, s(i) the map stratum (`ctx["mapcls"]`), and fam the
family (`dnase`, `atac` or `chip`).

- Accessibility, paired-end -> single-end: `y = x * exp(L_fam + d_fam[s(i)])`, with d[0] = 0.
  Single-end -> paired-end uses the inverse. "mixed" counts as paired-end.
- ChIP run-type change: `y = 2x` (to paired-end) or `x/2` (to single-end).
- ChIP extension e -> e': `y = x * e'/e`, then a Gaussian blur with variance
  `alpha (e'^2 - e^2) / 12` bp^2 when e' > e. When e' < e, the sharpening
  `y + g (y - blur(y))` uses the opposite variance, floored at 0.
- Draw (`rng` given): lines ~ Poisson(y / w) per bin, re-covered by a w-bin box (w = extension /
  25 bp). The draw thus keeps the pileup's bin-to-bin correlation.

## Measured parameters

| parameter | value | n, where from |
|---|---|---|
| `sepe.dnase.log_lines` (single-end / paired-end counts) | -0.700 (x0.50) | 3 DNase-seq se pairs, chr1 |
| `sepe.atac.log_lines` | -0.768 (x0.46) | 4 ATAC-seq se pairs, chr1 |
| `sepe.dnase.1..8` (map strata q0.5 ... q0.999) | -0.000, -0.117, -0.256, -0.167, -0.033, -0.009, -0.002, -0.032 (SE 0.01 to 0.09) | 3 pairs |
| `sepe.atac.1..8` | -0.001, -0.142, -0.387, -0.243, -0.072, -0.052, -0.051, -0.070 (SE 0.004 to 0.044) | 4 pairs |
| `ext.kernel_scale` alpha | 2.0 (the top of the grid 0 ... 2) | 54 train replicate pairs (51 experiments), both orientations, chr1 |
| `ext.sharpen_gain` g | 0.0 (every g > 0 was worse) | same |
| `ext.<class>.median_bp` | narrow 145, broad 178, control 176.5 | 258 in_eic = train pooled base ChIP rows (132 / 84 / 42) |
| `ext.between_lab_logsd`, `ext.within_lab_logsd` | 0.202, 0.172 | 12 lab-class groups with >= 5 rows |
| `ext.track_tail_frac`, `ext.lab_tail_frac`, `ext.tail_hi_bp` | 0.0078 (>= 300 bp), 0.0, 435 | same 258 rows |
| `xcor.err_se_bp` (upper bound) | 15.7 (robust: MAD x 1.4826 / sqrt 2; plain SD / sqrt 2 = 60.1, heavy tail) | 123 train replicate pairs, same antibody, single-end |
| `xcor.err_pe_bp` | 15.7, set equal to `xcor.err_se_bp` | 0 paired-end replicate pairs; same estimator (source 6) |
| `frag.sd_bp` | 50 (version-4 value; not measured) | none |

The sepe profiles are the fitted log CPM ratios that zero the per-stratum mean of
log((pred+0.1)/(obs+0.1)). The fitted profile differs from the COVSTUDY ratios of means. Here
the loss lies in strata q0.75-0.95 (up to -0.39) and is near 0 in the top strata. COVSTUDY
gave DNase-seq -0.78 to -1.74 in the top strata. The 0.1 CPM pseudocount dominates those
low-count tail bins in the pinned metric. I take the fitted profile to be what the metric
rewards. It is not the read-level mate-rescue loss. The 0.1 CPM pseudocount also biases the
metric against an expected-value prediction in low-count strata. The test
`test_m_lr_rmse_pseudocount_bias_at_low_rate` shows this: at 1 count per bin (0.1 CPM = 1 count),
the exact expected value scores 0.08 against a Poisson draw, and a second draw of the same rate
scores below 0.01.

## Validation table

Lower metric is better. Gains are identity - transform and random - transform. The brackets
give 95% bootstrap intervals over held-out experiments. Random = 20 uniform draws in
`PARAM_RANGES` per pair. Fit on chr1, score on chr8 + chr21. Retry 1 narrowed the per-stratum
random range from (-2, 0.5) to (-0.4, 0.4), i.e. about the largest fitted |sepe| (0.39).
The table is from job 513144. Only the se random column changed (it was 0.1543, with a gain of
0.117 [0.090, 0.141]).

| part | mode | n_fit | n_held | transform | identity | random | gain vs identity [95% CI] | gain vs random [95% CI] | verdict |
|---|---|---|---|---|---|---|---|---|---|
| se | loo | 6 | 7 | 0.03782 | 0.06188 | 0.07913 | 0.02405 [0.01617, 0.0319] | 0.04131 [0.03016, 0.05174] | pass by the pinned rule; **fail** by the null ruling |
| ext | val | 51 | 10 | 0.4643 | 0.4879 | 0.4764 | 0.02362 [0.007664, 0.04092] | 0.01213 [0.008702, 0.01589] | pass |
| ext_null_lt10 | val | 39 | 9 | 0.4932 | 0.4958 | 0.4952 | 0.002612 [0.0005878, 0.005368] | 0.001958 [0.0006846, 0.003466] | pass |
| se_histone | loo | - | 0 | - | - | - | - | - | not testable |

- se (pinned metric `m_lr_rmse`). The transform beat the identity in all 7 held-out
  experiments, with leave-one-out refits on the other 6. The per-experiment metric fell from
  0.017-0.075 to 0.009-0.061.
- se, depth-matched null (retry 1, the coordinator's ruling). The null is the paired-end base,
  binomially thinned per bin to the se view's line count (p = depth_reads of the se view /
  depth_reads of the base, 0.35 to 0.72). Per bin this is exact in distribution, because each
  bin's count is a sum of lines. Each experiment's null is the mean of 5 draws (SD over draws
  <= 0.0007). The null scored 0.0458 against 0.0619 for the identity. Thinning alone removed
  2/3 of the identity's error, so most of the se gain was a depth effect.
  Gain of the transform vs the null [lo, mean, hi] = [-0.0071, 0.0079, 0.0199]. The interval
  includes 0, so **part se fails** under the ruling. Per experiment, the transform beat the null
  in 5 of 7 (all 4 ATAC-seq, and DNase-seq ENCSR000FJH). It tied on ENCSR813CKU (0.0538 vs
  0.0533) and lost on ENCSR700ILE (0.061 vs 0.029). The map-stratum profile is therefore
  confounded with the depth halving in the pinned metric. ATAC-seq carries a possible map
  effect of its own, but with n = 4 it is not established.
- se, inverse direction (retry 1, secondary): se view -> paired-end base. Transform 0.0444,
  identity 0.0619, random 0.0747. Gain vs identity 0.0175 [0.0118, 0.0236]; gain vs random
  0.0304 [0.0217, 0.0387]. There is no depth-matched null for this direction (it would need
  reads that the se view does not have).
- se, secondary (`secondary.json`). The expected value does not change the autocorrelation
  length; the |log acf-length ratio| stays at 0.40 [0.18, 0.63]. The integer draw lowered it
  to 0.13 [0.05, 0.25], so the draw reproduces the shorter autocorrelation of read-1-only
  tracks. The draw also lowered the raw-count KS distance (gain 0.18 [0.06, 0.26]). The
  signal-strata metric `m_lr_signal` worsened slightly (-0.003 [-0.005, -0.001]). Read-1
  deduplication at strong peaks is not modeled; it belongs to the dedup chunk.
- ext (pinned metric `m_one_minus_r25`; reported, not pinned). The part passed the pass rule,
  but the mechanism checks do not support an extension effect:
  1. The fit chose alpha = 2.0, the top of the grid, and the training loss still fell at the
     top (0.440 at alpha 0, 0.371 at alpha 2). More blur always helped.
  2. Sharpening always hurt (g = 0), so the 5 held-out pairs going to a shorter extension were
     unchanged (gain 0.000).
  3. A wrong-direction control applies the same step with the sign reversed, i.e. a blur for
     the 5 shrink pairs. Its gain was 0.022 [0.016, 0.029]. The right-direction blur on the
     5 growth pairs gained 0.047 [0.030, 0.067]. The paired difference, right minus wrong, was
     0.012 [-0.011, 0.036] and includes 0.
  4. The null part (|frag_len difference| < 10 bp) also passed, at about 1/9 of the ext gain.
  I read this as follows: the two replicates are different libraries, and blurring replicate
  A removes its own counting noise, which raises its correlation with replicate B. The test
  cannot separate this from a kernel change. The extension mechanism is therefore not
  validated, although the pinned rule says pass.
- The noise level of the ext part is the replicate difference itself. The identity
  1 - Pearson was 0.488 for pairs >= 30 bp apart and 0.496 for pairs < 10 bp apart. The
  frag_len difference thus explains almost none of the replicate difference.

## Fir testbed layer

Not used. The plan records (Decisions needed, item 4) that its EIC-fair status is not stated,
and the brief allows it for validation only. I did not open Fir. All validation used Solar
`eic_v1_3_2_c3` rows outside the fold (`tools/t412/pefold_exclude.txt`, removed by
`common.load_rows`).

## Wiring note for C9a

- Stage `kernel`. Do not wire the se profile. Part se failed the depth-matched null, and
  `synthgen.map_table` reads `map.sepe.<fam>.<s>` as a read-level log kept-fraction step
  (mappability, capped at 1). The fitted profile is a metric-level CPM log ratio that holds
  the pseudocount and depth effects (see Measured parameters), so it is the wrong quantity for
  that key. `map.sepe.{dnase,atac}.*` should keep their version-4 values. `to_priors` still
  emits the keys (= -sepe) for the record only.
  `runtype.sepe.<fam>.log_lines` is informational, because synthgen draws depth on its own.
- ext: my recommendation is not to wire `runtype.ext.kernel_scale` / `sharpen_gain`, for the
  reasons above. The measured `ext.*` keys (`ext.empirical` = 1, class medians, lab SDs, tail
  fractions) and `xcor.err_*` keys are distribution priors for `draw_extension`, not track
  transforms. Wiring them is the foreman's call. `xcor.err_pe_bp` = `xcor.err_se_bp` follows
  the pipeline code (source 6).
- Histone single-end vs paired-end: not testable. `map.sepe.chip.*` keeps its version-4 value,
  and `to_priors` emits no chip map key.

## Not checked

- The histone run type (all 13 histone se pairs are in the fold).
- `frag.sd_bp` (no data isolates the within-library fragment spread).
- The paired-end xcor error (0 paired-end ChIP replicate pairs outside the fold).
- The draw's fragment-distance pairing for paired-end output (single-end -> paired-end
  draws do not add the mate at fragment distance).

## Verdict

Pinned rule (`common.write_result`, recomputed from the pinned gains): pass. The coordinator's
retry-1 ruling adds the depth-matched null to the se part, and part se fails it. The chunk
verdict below is therefore fail. `result.json` keeps `"verdict": "pass"`, because
`common.write_result` recomputes the verdict and cannot be overridden from this chunk. The
ruled verdict is in `verdict_ruled` and in `parts.se.verdict_ruled`. As a consequence,
`python -m t412.covfx.common check runtype` reports the REPORT/result.json verdict mismatch
until `common.py` honors a ruled verdict.

Verdict: fail
