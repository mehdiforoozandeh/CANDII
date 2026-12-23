# t434 recipe versions

A version is a file, never an edit. `recipe_v1.json` is frozen: a registration
(`../blind1/REGISTRATION.md`) and a freeze note name it by its sha256, so changing it would break
them. A new choice becomes the next numbered file. Version 2 is the PI's final recipe of
2026-12-19 and is **not registered**; the PI mints a registration, no one else.

## Version 2 (final recipe, 2026-12-19)

File: `recipe_v2.json`, sha256 `ebd720fae7342c740f71b26ae45797b8f84a3f640d977495132c217461f3a81f`.
Check: `P -m tools.t434.recipe validate recipe_v2.json`.

Version 2 is version 1 with the four choices the PI settled on 2026-12-19.

| setting | value | change from version 1 |
|---|---|---|
| seeds, ensemble | 0, 1, 2; arithmetic mean of the cores, pooled in count space (`tools/t434/core.py`) | none |
| tag cap (`tag_cap`) | rule `run_type`: 30 M tags for ChIP-seq that is not paired-end, 60 M for paired-end ChIP-seq, 50 M for DNase-seq and ATAC-seq | NEW. It caps the depth covariate the MACS2-style rendering is asked for, so a deeper library renders as if sequenced to the cap. It does not bound the rendered value |
| cross-cell (`cross_cell`) | late fusion, model share 0.25, mean-matched: `expm1(0.25 log1p(v_model) + 0.75 log1p(s v_ridge))`, `s = sum(v_model) / sum(v_ridge)` over the scored chromosomes | weight 0.625 to 0.25; `mean_match` added, true. One blend form for every target |
| height (`height`) | rule `none`: no shrinkage at any step | was rule `rho`. Dropped entirely (decision D144). The ruling holds only while the tag cap stays in the recipe |
| ceiling (`cap`) | rule `none`: no per-assay ceiling | was Max's ceiling rule. The board the final choice was made on rendered with no ceiling, and the tag cap now does the compression the ceiling and the shrinkage used to do |
| ICC distribution | `none` | was `calibrated_nb`, dropped by the PI's ruling of 2026-12-18 (no post-calibration on the experiments we are scored on). The imputation board row is the 3-seed ensemble alone |
| fits (`fits`) | empty | version 2 fits no recipe step, so it reads no validation rendering. Version 1's rho and ceiling fits no longer apply |
| arms (`arms`) | forks 4, 7, 8 | forks 5 (shrinkage) and 6 (ceiling) dropped with the steps they justified |

`materialize` refuses a recipe whose `height.rule` is not `none`, instead of rendering version 1
without its shrinkage step. Rebuilding a version 1 board needs the code that stamped it.

## Version 1 (frozen 2026-12-14, chunk C22)

File: `recipe_v1.json` (plan interface I4). A registration names it by its sha256
(`shasum -a 256 recipe_v1.json`). Check: `P -m tools.t434.recipe validate recipe_v1.json`.

Version 1 = the PI's defaults, plus the winner of each validation arm that needs no new model and
overturns no PI fork. Every such arm kept the default, so version 1 is the default recipe.

| setting | value | source |
|---|---|---|
| model | `runs_t434/base_mm_nd_trainonly` for validation choices and the validation board (D10); `runs_t434/base_mm_nd_trainval` for the blind entry | plan I10 |
| seeds, ensemble | 0, 1, 2; arithmetic mean of the cores | PI fork 9 |
| processing | validation and MOESM2 at the recorded processing; MOESM4 at the corrected processing; no quantile normalization (`moesm4_qn` false) | fork 4 keep (`../arms/fork4/ARM.tsv`) |
| height | rho shrink, x -> m + rho (x - m), rho per mark group | fork 5 keep (`../arms/fork5/ARM.tsv`) |
| cap | Max's ceiling rule on the core | fork 6 keep, fork 6 smooth keep (`../arms/fork6/ARM.tsv`, `../arms/fork6_smooth/ARM.tsv`) |
| control | mixed (0.5 predicted + 0.5 class-average training control) | fork 7 keep (`../arms/fork7/ARM.tsv`) |
| cross-cell | late fusion, w = 0.625 | PI fork 8; fork 8 keep (`../arms/fork8/ARM.tsv`) |
| ICC distribution | `calibrated_nb` (PI default) | fork 13 pending, see below |

**Fits.** rho and ceiling in `recipe_v1.json` are fitted on all 43 validation libraries with a
core, on chr1, chr8, chr21, on the fused (late-fusion) renderings of the 3-seed ensemble
(`../valboard/make_fits.py`, from `../arms/fork8/grid`). rho: accessibility 0.7339, broad active
0.5602, repressive 0.3123, sharp active 0.7010. Ceilings: H3K27me3 5, H3K4me1 10, H4K20me1 10; no
cap on the other 19 assays. These replace C15's unfused fits (`../arms/default/fit_*.tsv`), because
the recipe renders the fused core (`../valboard/DECISIONS.md` entry 1). The blind entry uses these
values. The validation board uses the leave-one-cell-type-out fits of the same grid
(`../valboard/fits/loco_late.json`). No fit reads a blind row.

**Fused store.** `cross_cell.store` is empty: each run names its fused store with
`recipe materialize --fused-store` (validation: Fir `/scratch/mforooz/t434/valboard/cores_late`).

**Blind 2019 pipeline constants.** `recipe materialize --truth moesm2` uses
`--pipeline-2019 inferred` by default (D15). This is a materialize argument, not a recipe key.

**Fork 13.** The ICC distribution arm (`calibrated_nb` against `shrink_mu_keep_n`) was still running
at freeze (Fir jobs 10662726, 10662779). Its future `ARM.tsv` path is under `arms_pending.13`. The
setting acts only on the ICC board; it does not touch the validation or blind boards. A `replace` verdict changes `icc_distribution` in a new recipe version; the EIC entries stay the same.

**Retrain arms.** A retrain arm that wins enters as version 2, with its own train+val trainings.

Blind looks so far: 30
