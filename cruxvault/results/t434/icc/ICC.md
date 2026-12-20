# t434 C9: ICC scores of the base (train-only, 3 seeds)

> **The `cpu_h_cap` column of this folder's `JOBS.tsv` is written to a different convention
> than the other ledgers of this run, and it understates the reservation. Treat the scheduler
> as the authority for any cost taken from this folder.** Elsewhere in the run that column is
> tasks x CPUs x time limit. Here it is neither that nor the measured time. Worked example,
> checked against `sacct` on 2026-12-20: the prediction job `10527932` is recorded as 28, while
> the scheduler shows 8 CPUs against a 6 hour limit, which is 48 reserved, and 4 h 35 m elapsed,
> which is 36.7 used. The rows are left exactly as written, because rewriting them would be
> correcting history after the fact, and the note cannot go at the head of the TSV itself
> because `tools/t434/budget.py` requires the first line to be the column header. Forecasts made
> from this folder before 2026-12-20 are low by roughly a third.

Run `O/runs_t434/base_mm_nd_trainonly/seed{0,1,2}`, scored on the 256-region confirmation set, same-view pass (eval set sha256 `4ece1ab354f2aa2ef488a3be16094943158b7ddcc95aafffafe45be4005ab7cb`), by `slurm/t434/submit_icc.sh` (job ids: `JOBS.tsv`). The two reference arms are t408's 3 seeds each (`cruxvault/results/t408/summary.json`): miniCANDI head (t401) and Max's head (t408). Values are the scorer's `macro`, as t408's `summarize.py` reads them. Mean ± SD is over 3 seeds (sample SD).

Noise rule: a difference counts only when |base mean - arm mean| > 2 x the larger of the two seed SDs; else it is a tie. Direction `ge1` is a lower-bound check: >= 1 passes, and only pass against fail counts.

| metric | axis | direction | base | miniCANDI head | base - miniCANDI | Max head | base - Max head |
|---|---|---|---|---|---|---|---|
| correction_crps_model | correction | down | 0.803 ± 0.007221 | 0.8073 ± 0.01285 | -0.004275 (tie; 2 SD 0.0257) | 0.8001 ± 0.004135 | +0.002941 (tie; 2 SD 0.01444) |
| correction_crps_model_oracle_scaled | correction | down | 0.7861 ± 0.00244 | 0.7873 ± 0.009535 | -0.001152 (tie; 2 SD 0.01907) | 0.788 ± 0.008325 | -0.00188 (tie; 2 SD 0.01665) |
| correction_crps_model_scale_error | correction | down | 0.01689 ± 0.005231 | 0.02001 ± 0.003461 | -0.003123 (tie; 2 SD 0.01046) | 0.01207 ± 0.005063 | +0.00482 (tie; 2 SD 0.01046) |
| correction_gap_closed_vs_depth_only_never_trained | correction | up | 3.014 ± 0.05736 | 3.054 ± 0.1981 | -0.04033 (tie; 2 SD 0.3963) | 3.144 ± 0.09517 | -0.13 (tie; 2 SD 0.1903) |
| count_crps | imputation | down | 1.169 ± 0.0223 | 1.292 ± 0.04023 | -0.1226 (better; 2 SD 0.08046) | 1.239 ± 0.02226 | -0.06931 (better; 2 SD 0.0446) |
| count_crps_oracle_scaled | imputation | down | 1.149 ± 0.01522 | 1.21 ± 0.01076 | -0.06087 (better; 2 SD 0.03043) | 1.221 ± 0.01748 | -0.07198 (better; 2 SD 0.03497) |
| count_crps_scale_error | imputation | down | 0.02033 ± 0.008751 | 0.08211 ± 0.02967 | -0.06177 (better; 2 SD 0.05933) | 0.01767 ± 0.004778 | +0.002661 (tie; 2 SD 0.0175) |
| count_crps_skill_vs_position_average | imputation | up | 0.2911 ± 0.0223 | 0.2707 ± 0.04023 | +0.02041 (tie; 2 SD 0.08046) | 0.324 ± 0.02226 | -0.03292 (tie; 2 SD 0.0446) |
| depth_law_abs_log2_error_never_trained | correction | down | 0.1489 ± 0.01704 | 0.1951 ± 0.03459 | -0.04622 (tie; 2 SD 0.06917) | 0.124 ± 0.002824 | +0.02484 (tie; 2 SD 0.03407) |
| pit_deviation_pooled | calibration | down | 0.03016 ± 0.01035 | 0.04312 ± 0.007441 | -0.01296 (tie; 2 SD 0.0207) | 0.03216 ± 0.008681 | -0.001999 (tie; 2 SD 0.0207) |
| pit_deviation_worst_stratum | calibration | down | 0.08854 ± 0.004021 | 0.09905 ± 0.002031 | -0.01051 (better; 2 SD 0.008042) | 0.09238 ± 0.003887 | -0.003839 (tie; 2 SD 0.008042) |
| predicted_over_replicate_variance | calibration | ge1 | 2.451 ± 0.3216 | 4.24 ± 0.447 | -1.79 (both pass; 2 SD 0.8941) | 2.357 ± 0.193 | +0.09387 (both pass; 2 SD 0.6431) |
| r_spec | imputation | up | 0.3671 ± 0.005315 | 0.3707 ± 0.001809 | -0.003529 (tie; 2 SD 0.01063) | 0.3695 ± 0.004237 | -0.002334 (tie; 2 SD 0.01063) |
| specific_variance_recovered_above_noise | imputation | up | 0.4336 ± 0.02391 | 0.5082 ± 0.008663 | -0.07463 (worse; 2 SD 0.04783) | 0.5041 ± 0.01101 | -0.07049 (worse; 2 SD 0.04783) |
| subset_pairs_gap_closed | correction | up | 1.676 ± 0.01873 | 1.672 ± 0.03891 | +0.004572 (tie; 2 SD 0.07782) | 1.695 ± 0.02221 | -0.0194 (tie; 2 SD 0.04442) |

Above the noise: against the miniCANDI head, base better on 4 and worse on 1 of 15; against Max's head, better on 2 and worse on 1 of 15.

Per-seed values (seeds 0, 1, 2):

- correction_crps_model: 0.795913, 0.802834, 0.810351
- correction_crps_model_oracle_scaled: 0.784765, 0.784709, 0.788963
- correction_crps_model_scale_error: 0.0111484, 0.0181252, 0.0213884
- correction_gap_closed_vs_depth_only_never_trained: 3.0592, 3.0333, 2.94946
- count_crps: 1.19003, 1.1457, 1.17209
- count_crps_oracle_scaled: 1.15968, 1.13153, 1.15561
- count_crps_scale_error: 0.0303495, 0.0141703, 0.0164798
- count_crps_skill_vs_position_average: 0.270303, 0.314639, 0.288248
- depth_law_abs_log2_error_never_trained: 0.134374, 0.14458, 0.167629
- pit_deviation_pooled: 0.0419954, 0.0228054, 0.0256748
- pit_deviation_worst_stratum: 0.0931827, 0.0862991, 0.0861403
- predicted_over_replicate_variance: 2.76492, 2.46467, 2.12224
- r_spec: 0.36178, 0.367229, 0.372408
- specific_variance_recovered_above_noise: 0.406062, 0.449197, 0.445524
- subset_pairs_gap_closed: 1.67883, 1.6933, 1.65614

Blind looks so far: 30

## C27 (2026-12-15): scoring the frozen recipe on this board

PI ruling: score the frozen recipe here, and carry a second arm without the neighbour-cell ridge.
Worst case was put at 672 CPU-h (8 shards x 28 CPU-h cap x 3 seeds, from `JOBS.tsv`).

**That worst case does not apply.** C9 kept the prediction stores
(`ONION_KEEP_PRED_STORE=1`, `DECISIONS.md`), and all three survive:
`/scratch/mforooz/onion/pred_store/runs_t434/base_mm_nd_trainonly/same_view/seed{0,1,2}`, 50 GB and
1584 files each. A recipe arm is therefore a store-to-store transform plus one metrics job, which
C14 already measured (`sacct`, Fir): `icc_dist fit` 11:25 x 8 CPUs = 1.5 CPU-h, `write` 10:45 x 4 =
0.7 CPU-h, `metrics` 1:23:01 x 24 = 33.2 CPU-h. About 38 CPU-h an arm, measured, not 224 + 36.

### Three of the recipe's five steps carry over to this board; two do not

The recipe was frozen against the EIC validation and blind boards, which score a **-log10 p signal
track**. This board scores a **count distribution**, a Negative Binomial `(n, mu)` per bin. The
steps do not all survive the change of space.

| recipe step | carries over | why |
|---|---|---|
| `ensemble: arithmetic` over seeds 0-2 | yes | `onion_eval/ensemble_store.py combine` with no dispersion factors already does it (moment matching). No new code. |
| `cap: ceiling` per assay | yes | `recipe.counts` clips the core `v` at the ceiling *before* converting to counts (`mu0 = v T d / G_BP`, then single-end deduplication), so here it is a clip of `mu` at that ceiling's count value. `tools/t434/icc_recipe.py cap`, which calls `recipe.counts` itself rather than copying the conversion. Only H3K27me3 (5.0), H3K4me1 (10.0) and H4K20me1 (10.0) carry a ceiling; every other assay is `null`. |
| `cross_cell: {late, 0.625}` | in principle | the blend `v = expm1(w log1p(v_model) + (1-w) log1p(v_ridge))` is a per-bin map of the core, and `mu` is proportional to the core for a fixed track. But it needs a ridge at **this board's bins**, and no genome-wide ridge exists yet (below). |
| `height: rho` per class | **no** | `recipe.cmd_materialize` applies `shrink(render(...), m, rho)`, and `render` returns -log10 p, not counts. Shrinking a -log10 p track toward its mean is not a map of the count mean, so the recipe's rho values (0.7339 accessibility, 0.5602 broad active, 0.3123 repressive, 0.7010 sharp active), fitted on the validation grid in signal space, have no meaning for a count NB. |
| `icc_distribution: calibrated_nb` | n/a | this board's own step, already measured on seed 0 by C14 (fork 13). |

The count-space analogue of the rho step is not new either: it is fork 13's **measured and
rejected** arm `shrink_mu_keep_n` (`arms/fork13/ICC_DIST.md`), whose rho is a different rule
(per-assay mean of `max(Pearson(mu, y), 0)`) with different values. It lost to `calibrated_nb` on
`count_crps` (1.206 against 1.136) and on `pit_deviation_pooled` (0.0571 against 0.0214).

`tools/t434/icc_recipe.py` therefore **refuses** a recipe whose rho is not 1, and refuses late
fusion while no ridge exists, instead of inventing a count-space rho. Scoring "the frozen recipe"
here needs the PI to say which of two things the arm is: the recipe minus its rho step, or the
recipe with fork 13's count-space rho substituted. The second is a different method, not the
frozen recipe.

### `cross_cell.store` is not unresolved

The empty string is read as "take the store named on the command line":
`recipe.cmd_materialize` does `store = recipe["cross_cell"].get("store") or a.fused_store`. The
validation board passes `--fused-store /scratch/mforooz/t434/valboard/cores_late`, built by its own
`t434_vb_fusion` array, which has not been submitted -- stage A was still running on 2026-12-15
(54 of 129 core tasks COMPLETED, 12 RUNNING, 3 PENDING). The only ridge that exists is fork 8's, on
chr1, chr8 and chr21 only, and this board's 256 regions span all 23 chromosomes (chr1 22 regions,
chr2 21, chr3 24, ... chrX 11). A ridge for this board has to be built, and that cost is not in the
672 CPU-h figure either.

### Identity of anything produced here

The three C9 score files carry `evalset_sha256 4ece1ab354f2aa2ef488a3be16094943158b7ddcc95aafff
afe45be4005ab7cb` and `tables /project/def-maxwl/mforooz/ONION/tables/eic_v1_3`
(`tables_sha256 8a1b1b32...`, the eval set's own `tables_sha256`). Every store written by C27
descends from those same stores and is scored against the same `evalset.json`, so the pair is
carried unchanged; `icc_recipe.write_store` copies `STORE.json`'s identity keys and rewrites
`PREDICTED_0of1.json` from them, as `icc_dist.write_store` does.

The board's 43 `leave_one_assay_out` targets are the same 43 validation targets as the genome-wide
board (`valboard/targets.tsv`); the first is `ENCSR234YIU.pooled.uniform.base` = C02M22 in both.
There are also 20 `accessibility_only` targets, which the cap step treats the same way, the ceiling
being a property of the assay.

### The averaging step does not need the folder cleared (checked 2026-12-15, by reading the code)

`tools/t434/core.py:429` `cmd_mean` neither refuses a non-empty output directory nor overwrites
in place. It is additive: `have = set(file_chroms(dst))`, `todo = sorted(common - have)`, and
`write_chrom` opens the file with h5py mode `"a"`. So `t434_vb_coremean` will add the 20 missing
chromosomes to the existing pilot file and keep chr1, chr8 and chr21. **The valboard owner does
not need to clear `ens_arithmetic`.**

One guard could still refuse: `write_chrom` raises `CoreRefused` if any attribute it writes
differs from the one already in the file, and the attributes include `request_json` and `members`.
Both were read and both match:

| attribute | pilot `ens_arithmetic/val/C02M22.h5` | genome-wide `seed0/val/C02M22.h5` |
|---|---|---|
| `chroms` | `chr1, chr21, chr8` (3) | 23 |
| `request_json` sha256 (first 16) | `157fa1a0405e8f67` | `157fa1a0405e8f67` |
| seed-0 `ckpt_sha256` | `e2f702499fa9d865a841cf32673f01c1...` (in `members`) | `e2f702499fa9d865a841cf3...` |

`request_json` holds `c_out`, `own`, `stats_tables`, `measurement_id`, `inputs`, `evalset` and
`look` (`core.py:396-399`) -- no chromosome list -- which is why it is identical for a pilot and a
genome-wide prediction of the same track. The seed cores themselves were already extended from
pilot to genome-wide in place by this same code path, and seed 0 finished 42 of 42.

### Measured: the seed ensemble step

Fir 10895442, `ensemble_store.py combine` over the three kept seed stores: **25:31 elapsed on 4
CPUs = 1.70 CPU-h**, against the 12 CPU-h reserved at the 3 h limit. 1574 requests from 3 members,
0 recalibrated, to `/scratch/mforooz/t434/icc_recipe/ens3`. The store carries
`evalset_sha256 4ece1ab3...` and `tables_sha256 8a1b1b32...`, so it is comparable with the three
C9 base rows. Scored by Fir 10937665 (24 CPUs, 2:30:00, 60 CPU-h reserved).

### C27 (2026-12-16): the blend cannot be made cheap on this board, and the budget does not fit both

**The ridge is the cost, and it is not region-restrictable.** `fusion.cmd_ridge` delegates to
`tools/t409/late.py predict` with `--chroms <list>` (`fusion.py`, `argv = ["predict", ...,
"--chroms", *chrom_list(a.chroms)]`). Chromosome granularity only: there is no region argument.
This board's 256 regions are spread over **all 23 chromosomes** (chr1 22, chr2 21, chr3 24, chr4
17, chr5 15, chr6 17, chr7 11, chr8 9, chr9 10, chr10 15, chr11 8, chr12 6, chr13 17, chr14 9,
chr15 8, chr16 4, chr17 4, chr18 9, chr19 4, chr20 9, chr21 4, chr22 2, chrX 11). So a ridge that
covers this board is a **genome-wide** ridge -- the same artefact the validation board's stage B
builds. The 28.8x data saving is real for scoring and for the blend step; it does not apply to
ridge construction, which dominates.

Measured, from fork 8's pilot ridge (Fir 10647530, chr1+chr8+chr21, 6 CPUs a task): tasks ran
6:21 to 14:47, about 10 min mean = 1.0 CPU-h a task, 42 tasks ~ 42 CPU-h. chr1+chr8+chr21 is about
441 Mb of about 3,100 Mb, i.e. 7.03x, so genome-wide is about 7 CPU-h a task and **about 300 CPU-h
measured**. The validation board's own `plan.tsv` independently sets `fusion_time 1:15:00`, giving
43 x 6 x 1.25 = **323 CPU-h worst case**. The two agree.

**The blend also needs new code.** `fusion.cmd_blend` walks a core store (`<store>/<run>/<source>/
<split>/<track>.h5` with `.h5.done` markers); this board's artefact is a content-addressed npz
prediction store keyed by request. `blend_v` and `ridge_core` are reusable as they are, and
`ridge_core` returns a whole chromosome that a region slice `[start : start + 16384]` indexes.
One wrinkle to settle before writing it: the store holds **counts** at the track's own depth while
the frozen blend is defined on the **core**, and `recipe.counts` is not invertible in closed form
when single-end deduplication applies (`kept_share` depends on the bin's own value). For a track
with no SE deduplication the map is exactly linear and the inverse is trivial. Not improvised.

**Budget: the two items do not both fit.** Read with the merged limit (`LIMIT_CPU_H = 7000`, which
my branch was missing until this merge): **committed 6497.5 of 7000, headroom 502.5**.

| item | worst-case CPU-h |
|---|---|
| genome-wide ridge (valboard stage B fusion array) | 323 |
| this board's blend chain: rebuild `ens3` 12, blend 8, cap 2, `icc_dist` fit 10 + write 8, metrics 60 | 100 |
| **item 1 subtotal** | **423**, leaving 79.5 |
| validation board entry 169 + collect 2 | 171 |

Item 2 is short by about 92 CPU-h. Measured use frees some cap as jobs finish, but not that much.
The order is the PI's or the coordinator's to set; nothing was submitted.

**An error of mine, recorded.** The `ens3` metrics submission omitted `ONION_KEEP_PRED_STORE=1`,
so `score.sh` deleted the store after scoring it ("removed the prediction store ...
(KEEP_PRED_STORE unset)", `metrics_ens3_10937665.out`). The scores survived and are committed, so
no measurement was lost; the store costs 1.70 CPU-h to rebuild. The flag is now in the submitter
with that reason beside it.

### C27 (2026-12-16): the blend-to-board route, scoped before building

**The blocker is correctness, not cost.** The frozen blend is defined on the **core**
(`fusion.blend_v`: `v = expm1(w log1p(v_model) + (1-w) log1p(v_ridge))`). This board's prediction
store does not hold a core, and its `mu` cannot be converted into one, because the two come from
**forward passes at different output covariates**:

| artefact | what the model is asked | where |
|---|---|---|
| core store `v` | request C': the target's own `log2_depth`, `run_type_pe`, `read_length`, `dedup_on`; **every other covariate the class-typical training value** | `core.py:327` `fed = [own[i] if c in OWN else float(typ[cls][i]) ...]`, `OWN` at `core.py:72` |
| this board's store `mu` | the eval set's own request, i.e. the target's full recorded view | `predict_store.py:206` `scorer.ds.window(c, s, job["inputs"], [job["target"]])`, then `p["mu"]` |

So `mu_store != counts(v_core, n, proc)`, and no inverse of `recipe.counts` recovers the core:
the deduplication wrinkle I flagged earlier is the smaller problem, and this is the larger one.
Blending the ridge into `mu` directly would be a different operation from the frozen recipe's,
with an unquantified difference -- the same objection that stopped the rho step.

**The shortest correct route, and why it is not worth it.** Render the blended and unblended
genome-wide cores to NB `(n, mu)` at the board's 256 regions, writing two prediction stores, and
score both as a matched pair:

| step | worst-case CPU-h |
|---|---|
| rebuild `ens3` (deleted; needed for the pair and control requests the cores cannot render) | 12 |
| new code: core -> board-store renderer, x2 stores | 16 |
| metrics on each of the two stores | 120 |
| **total** | **148** of the 178.5 that remain after the ridge |

It fits, but the result would not be comparable with the base or `ens3` rows already on the board,
because those came from the model's direct same-view pass while these would come from a rendered
C' core. Only the blended-against-unblended pair would be internally valid. That is a new
rendering path, a new store shape and a new control row, to answer one question.

**Recommendation: take the blend's answer from the genome-wide validation board**, as offered.
One thing the coordinator should weigh: that board does not carry the two measures the eDICE gaps
live on. It scores `floored_mean_raw_r2`, `gwcorr_median`, `mse1obs_median`, `s_median` and
`raw_r2_mean`; the gaps are on `specific_variance_recovered_above_noise` and `r_spec`, which are
this board's. So the validation board can show whether the blend raises correlation-type measures
-- fork 8 measured +0.0108 on `floored_mean_raw_r2` against a seed SD of 0.0021, real but small,
on the pilot chromosomes -- and cannot show whether it closes the -0.0555 and -0.0304 gaps.
