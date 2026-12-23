# t434 registration of blind looks

This file is append-only. Each look gets one dated section, written by
`python -m tools.t434.prereg register` before its score exists. A look is one scoring of one blind
board (MOESM2 or MOESM4). The protocol is the PI's "follow Max" choice: (1) each look is registered,
committed and pushed to `origin/exp/t434-final-recipe` before its jobs are submitted, (2) each
change of recipe is a dated amendment, (3) every look is disclosed. There is no cap on the number
of looks. `LOOKS.tsv` holds one row per look. `python -m tools.t434.prereg gate --look ID` must
exit 0 before any blind job is submitted. `python -m tools.t434.prereg count` gives the number of
looks spent.

## 2026-12-13 looks spent before this registry (t390, t399, t404, t406)

Before this registry, 15 entries were scored on both blind boards: 30 looks. Their
`prereg_commit` is `legacy`, and `check` requires only that they are `reported`. Their `date_utc`
is the time of the commit that first added the entry's `board_stats.tsv`
(`git log --diff-filter=A`), not the scoring time. Positions are of 26 entries, scope
`all_published`, from each `board_stats.tsv` (the `result_path` of the row). The search covered
every `board_stats.tsv` and `BLIND.md` under `cruxvault/results/{t390,t399,t404,t406}`. Two files
with identical `all_published` rows count as one look: `t390/blind_diag/calib/boards/raw` repeats
`t390/blind_boards/raw`, and `t390/blind_diag/calib/boards/frag20m` repeats
`t390/blind_diag/frag20m`. Looks scored only on Nibi and never pulled into `cruxvault/results` are
not covered.

| look id stem (`_moesm2`, `_moesm4`) | entry | MOESM2 | MOESM4 |
|---|---|---|---|
| `t390_raw` | first miniCANDI blind entry, raw scoring | 17 | 17 |
| `t390_depthcap20m` | same predictions, 20 M read depth cap | 21 | 16 |
| `t390_frag20m` | same predictions, 40 M read (20 M fragment) cap | 21 | 16 |
| `t390_selfdepth` | conversion at the prediction's own library size | 15 | 18 |
| `t390_calib_avgq` | Average quantile map of the raw tracks | 1 | 18 |
| `t390_calib_valiso` | validation isotonic map | 17 | 18 |
| `t390_calib_avgq_frag20m` | Average quantile map of the 40 M capped tracks | 8 | 19 |
| `t399_floor` | observed-read floor, uncapped blind reads | 17 | 2 |
| `t399_anchor_seed0` | anchored model, seed 0 | 17 | 20 |
| `t399_t401_seed0` | plain retrain (t401), seed 0 | 17 | 18 |
| `t404_floor_cap50M` | observed-read floor, 50 M read cap | 1 | 1 |
| `t399_t401_seed0_cap50M` | t401 seed 0 on 50 M capped inputs | 17 | 17 |
| `t406_fair` | fair protocol | 16 | 15 |
| `t406_fair_shrink` | fair protocol plus shrink | 16 | 15 |
| `t406_truthmatched` | truth-matched render | 11 | 9 |

The two observed-read floor entries (`t399_floor`, `t404_floor_cap50M`) score observed reads, not
a model. They are listed because each scored a blind board.

## 2026-12-15 look blind1_moesm2

<!-- look: blind1_moesm2 -->

- Registered (UTC): 2026-12-15T08:31:59Z
- Board: eic.challenge moesm2 (MOESM2, 2019 truth)
- Entry: miniCANDI recipe v1: base_mm_nd_trainval seeds 0-2 (blind-Average run copies), arithmetic core mean, late fusion w=0.625, recipe_v1 ceiling and rho (all-validation fits on fused renders), mixed control, 51 targets; processing recorded (PIPELINE_2019 constants, D15)
- Recipe sha256: 96a2e3d0dfc8901864bd0f7604fafc6be1163679a00ac4d760b844e4fd7feda5 (cruxvault/results/t434/recipe/recipe_v1.json)
- Reference: our earlier entry t406_truthmatched_moesm2: 11 of 26 (all_published)
- Reading rule: One score of this entry, never rescored with changed settings; reported either way. Measures: position of 26 under the organizers' ranking statistic (tools/t399/board_stats.py, scope all_published; scored_only also reported), mean combined rank, median gwcorr, median nMSE, median rank of mse1obs, median ranks of mse, mseprom, msegene, mseenh, mse1imp. Better than the reference means a position above 11 of 26.

## 2026-12-15 look blind1_moesm4

<!-- look: blind1_moesm4 -->

- Registered (UTC): 2026-12-15T08:31:59Z
- Board: eic.challenge moesm4 (MOESM4, normalized truth)
- Entry: miniCANDI recipe v1: base_mm_nd_trainval seeds 0-2 (blind-Average run copies), arithmetic core mean, late fusion w=0.625, recipe_v1 ceiling and rho (all-validation fits on fused renders), mixed control, 51 targets; processing corrected (single-end, deduplicated, 30 M ChIP-seq, 50 M DNase-seq), raw track, no quantile normalization (moesm4_qn false)
- Recipe sha256: 96a2e3d0dfc8901864bd0f7604fafc6be1163679a00ac4d760b844e4fd7feda5 (cruxvault/results/t434/recipe/recipe_v1.json)
- Reference: our earlier entry t406_truthmatched_moesm4: 9 of 26 (all_published)
- Reading rule: One score of this entry, never rescored with changed settings; reported either way. Measures: position of 26 under the organizers' ranking statistic (tools/t399/board_stats.py, scope all_published; scored_only also reported), mean combined rank, median gwcorr, median nMSE, median rank of mse1obs, median ranks of mse, mseprom, msegene, mseenh, mse1imp. Fork 4 skip rule (arms/RULES.md, D13), read over the MOESM4 arm this entry scores (D30): the raw track at corrected processing; the quantile-normalized arm lost on validation and is not entered. If this entry places worse than 9 of 26 on MOESM4, MOESM4 is reported and no longer optimized (arms/fork4/SKIP.md); at 9 of 26 or better it is pursued.

## 2026-12-23 look blind2_moesm2

<!-- look: blind2_moesm2 -->

- Registered (UTC): 2026-12-23T00:15:02Z
- Board: eic.challenge moesm2 (MOESM2, 2019 truth)
- Entry: miniCANDI recipe v2 on the train+val model of holiday entry 'final' (Fir /scratch/mforooz/t434/final/runs/final_mm_nd_trainval, seeds 0,1,2; complete EIC dataset, tables eic_v1_7_acc34of34), blind-Average run copies /scratch/mforooz/t434/holiday_blind/runs/final_blindavg/seed<k>, arithmetic core mean in count space, run-type tag cap (30 M ChIP-seq not paired-end, 60 M paired-end ChIP-seq, 50 M DNase-seq and ATAC-seq), mean-matched late blend with the neighbour-cell ridge at model share 0.25, no shrinkage, no ceiling, mixed control, 51 targets; blind tables eic_v1_7_acc34of34_blind_t434_cap50M (65c3dc36), blind evaluation set d7dc4355; processing recorded (PIPELINE_2019 constants)
- Recipe sha256: ebd720fae7342c740f71b26ae45797b8f84a3f640d977495132c217461f3a81f (cruxvault/results/t434/recipe/recipe_v2.json)
- Reference: our earlier entry t406_truthmatched_moesm2: 11 of 26 (all_published)
- Reading rule: One score of this entry, never rescored with changed settings; reported either way. Measures: position of 26 under the organizers' ranking statistic (tools/t399/board_stats.py, scope all_published; scored_only also reported), mean combined rank, median gwcorr, median nMSE, median rank of mse1obs, median ranks of mse, mseprom, msegene, mseenh, mse1imp. Better than the reference means a position above 11 of 26.

## 2026-12-23 look blind2_moesm4

<!-- look: blind2_moesm4 -->

- Registered (UTC): 2026-12-23T00:15:02Z
- Board: eic.challenge moesm4 (MOESM4, normalized truth)
- Entry: miniCANDI recipe v2 on the train+val model of holiday entry 'final' (Fir /scratch/mforooz/t434/final/runs/final_mm_nd_trainval, seeds 0,1,2; complete EIC dataset, tables eic_v1_7_acc34of34), blind-Average run copies /scratch/mforooz/t434/holiday_blind/runs/final_blindavg/seed<k>, arithmetic core mean in count space, run-type tag cap (30 M ChIP-seq not paired-end, 60 M paired-end ChIP-seq, 50 M DNase-seq and ATAC-seq), mean-matched late blend with the neighbour-cell ridge at model share 0.25, no shrinkage, no ceiling, mixed control, 51 targets; blind tables eic_v1_7_acc34of34_blind_t434_cap50M (65c3dc36), blind evaluation set d7dc4355; processing corrected, raw track, no quantile normalization (moesm4_qn false)
- Recipe sha256: ebd720fae7342c740f71b26ae45797b8f84a3f640d977495132c217461f3a81f (cruxvault/results/t434/recipe/recipe_v2.json)
- Reference: our earlier entry t406_truthmatched_moesm4: 9 of 26 (all_published)
- Reading rule: One score of this entry, never rescored with changed settings; reported either way. Measures: position of 26 under the organizers' ranking statistic (tools/t399/board_stats.py, scope all_published; scored_only also reported), mean combined rank, median gwcorr, median nMSE, median rank of mse1obs, median ranks of mse, mseprom, msegene, mseenh, mse1imp. Better than the reference means a position above 9 of 26.

## 2026-12-23 look hol_peakw_moesm2

<!-- look: hol_peakw_moesm2 -->

- Registered (UTC): 2026-12-23T00:15:02Z
- Board: eic.challenge moesm2 (MOESM2, 2019 truth)
- Entry: miniCANDI recipe v2 on the train+val model of holiday entry 'peakw' (Fir /scratch/mforooz/t434/holiday/runs/peakw_trainval, seeds 0,1; complete EIC dataset, tables eic_v1_7_acc34of34), blind-Average run copies /scratch/mforooz/t434/holiday_blind/runs/peakw_blindavg/seed<k>, arithmetic core mean in count space, run-type tag cap (30 M ChIP-seq not paired-end, 60 M paired-end ChIP-seq, 50 M DNase-seq and ATAC-seq), mean-matched late blend with the neighbour-cell ridge at model share 0.25, no shrinkage, no ceiling, mixed control, 51 targets; blind tables eic_v1_7_acc34of34_blind_t434_cap50M (65c3dc36), blind evaluation set d7dc4355; processing recorded (PIPELINE_2019 constants)
- Recipe sha256: ebd720fae7342c740f71b26ae45797b8f84a3f640d977495132c217461f3a81f (cruxvault/results/t434/recipe/recipe_v2.json)
- Reference: our earlier entry t406_truthmatched_moesm2: 11 of 26 (all_published)
- Reading rule: One score of this entry, never rescored with changed settings; reported either way. Measures: position of 26 under the organizers' ranking statistic (tools/t399/board_stats.py, scope all_published; scored_only also reported), mean combined rank, median gwcorr, median nMSE, median rank of mse1obs, median ranks of mse, mseprom, msegene, mseenh, mse1imp. Better than the reference means a position above 11 of 26.

## 2026-12-23 look hol_peakw_moesm4

<!-- look: hol_peakw_moesm4 -->

- Registered (UTC): 2026-12-23T00:15:02Z
- Board: eic.challenge moesm4 (MOESM4, normalized truth)
- Entry: miniCANDI recipe v2 on the train+val model of holiday entry 'peakw' (Fir /scratch/mforooz/t434/holiday/runs/peakw_trainval, seeds 0,1; complete EIC dataset, tables eic_v1_7_acc34of34), blind-Average run copies /scratch/mforooz/t434/holiday_blind/runs/peakw_blindavg/seed<k>, arithmetic core mean in count space, run-type tag cap (30 M ChIP-seq not paired-end, 60 M paired-end ChIP-seq, 50 M DNase-seq and ATAC-seq), mean-matched late blend with the neighbour-cell ridge at model share 0.25, no shrinkage, no ceiling, mixed control, 51 targets; blind tables eic_v1_7_acc34of34_blind_t434_cap50M (65c3dc36), blind evaluation set d7dc4355; processing corrected, raw track, no quantile normalization (moesm4_qn false)
- Recipe sha256: ebd720fae7342c740f71b26ae45797b8f84a3f640d977495132c217461f3a81f (cruxvault/results/t434/recipe/recipe_v2.json)
- Reference: our earlier entry t406_truthmatched_moesm4: 9 of 26 (all_published)
- Reading rule: One score of this entry, never rescored with changed settings; reported either way. Measures: position of 26 under the organizers' ranking statistic (tools/t399/board_stats.py, scope all_published; scored_only also reported), mean combined rank, median gwcorr, median nMSE, median rank of mse1obs, median ranks of mse, mseprom, msegene, mseenh, mse1imp. Better than the reference means a position above 9 of 26.

## 2026-12-23 look hol_lxs_moesm2

<!-- look: hol_lxs_moesm2 -->

- Registered (UTC): 2026-12-23T00:15:02Z
- Board: eic.challenge moesm2 (MOESM2, 2019 truth)
- Entry: miniCANDI recipe v2 on the train+val model of holiday entry 'lxs' (Fir /scratch/mforooz/t434/holiday/runs/lxs_trainval, seeds 0,1; complete EIC dataset, tables eic_v1_7_acc34of34), blind-Average run copies /scratch/mforooz/t434/holiday_blind/runs/lxs_blindavg/seed<k>, arithmetic core mean in count space, run-type tag cap (30 M ChIP-seq not paired-end, 60 M paired-end ChIP-seq, 50 M DNase-seq and ATAC-seq), mean-matched late blend with the neighbour-cell ridge at model share 0.25, no shrinkage, no ceiling, mixed control, 51 targets; blind tables eic_v1_7_acc34of34_blind_t434_cap50M (65c3dc36), blind evaluation set d7dc4355; processing recorded (PIPELINE_2019 constants)
- Recipe sha256: ebd720fae7342c740f71b26ae45797b8f84a3f640d977495132c217461f3a81f (cruxvault/results/t434/recipe/recipe_v2.json)
- Reference: our earlier entry t406_truthmatched_moesm2: 11 of 26 (all_published)
- Reading rule: One score of this entry, never rescored with changed settings; reported either way. Measures: position of 26 under the organizers' ranking statistic (tools/t399/board_stats.py, scope all_published; scored_only also reported), mean combined rank, median gwcorr, median nMSE, median rank of mse1obs, median ranks of mse, mseprom, msegene, mseenh, mse1imp. Better than the reference means a position above 11 of 26.

## 2026-12-23 look hol_lxs_moesm4

<!-- look: hol_lxs_moesm4 -->

- Registered (UTC): 2026-12-23T00:15:03Z
- Board: eic.challenge moesm4 (MOESM4, normalized truth)
- Entry: miniCANDI recipe v2 on the train+val model of holiday entry 'lxs' (Fir /scratch/mforooz/t434/holiday/runs/lxs_trainval, seeds 0,1; complete EIC dataset, tables eic_v1_7_acc34of34), blind-Average run copies /scratch/mforooz/t434/holiday_blind/runs/lxs_blindavg/seed<k>, arithmetic core mean in count space, run-type tag cap (30 M ChIP-seq not paired-end, 60 M paired-end ChIP-seq, 50 M DNase-seq and ATAC-seq), mean-matched late blend with the neighbour-cell ridge at model share 0.25, no shrinkage, no ceiling, mixed control, 51 targets; blind tables eic_v1_7_acc34of34_blind_t434_cap50M (65c3dc36), blind evaluation set d7dc4355; processing corrected, raw track, no quantile normalization (moesm4_qn false)
- Recipe sha256: ebd720fae7342c740f71b26ae45797b8f84a3f640d977495132c217461f3a81f (cruxvault/results/t434/recipe/recipe_v2.json)
- Reference: our earlier entry t406_truthmatched_moesm4: 9 of 26 (all_published)
- Reading rule: One score of this entry, never rescored with changed settings; reported either way. Measures: position of 26 under the organizers' ranking statistic (tools/t399/board_stats.py, scope all_published; scored_only also reported), mean combined rank, median gwcorr, median nMSE, median rank of mse1obs, median ranks of mse, mseprom, msegene, mseenh, mse1imp. Better than the reference means a position above 9 of 26.

## 2026-12-23 look hol_coarse_ms_moesm2

<!-- look: hol_coarse_ms_moesm2 -->

- Registered (UTC): 2026-12-23T00:15:03Z
- Board: eic.challenge moesm2 (MOESM2, 2019 truth)
- Entry: miniCANDI recipe v2 on the train+val model of holiday entry 'coarse_ms' (Fir /scratch/mforooz/t434/holiday/runs/coarse_ms_trainval, seeds 0,1; complete EIC dataset, tables eic_v1_7_acc34of34), blind-Average run copies /scratch/mforooz/t434/holiday_blind/runs/coarse_ms_blindavg/seed<k>, arithmetic core mean in count space, run-type tag cap (30 M ChIP-seq not paired-end, 60 M paired-end ChIP-seq, 50 M DNase-seq and ATAC-seq), mean-matched late blend with the neighbour-cell ridge at model share 0.25, no shrinkage, no ceiling, mixed control, 51 targets; blind tables eic_v1_7_acc34of34_blind_t434_cap50M (65c3dc36), blind evaluation set d7dc4355; processing recorded (PIPELINE_2019 constants)
- Recipe sha256: ebd720fae7342c740f71b26ae45797b8f84a3f640d977495132c217461f3a81f (cruxvault/results/t434/recipe/recipe_v2.json)
- Reference: our earlier entry t406_truthmatched_moesm2: 11 of 26 (all_published)
- Reading rule: One score of this entry, never rescored with changed settings; reported either way. Measures: position of 26 under the organizers' ranking statistic (tools/t399/board_stats.py, scope all_published; scored_only also reported), mean combined rank, median gwcorr, median nMSE, median rank of mse1obs, median ranks of mse, mseprom, msegene, mseenh, mse1imp. Better than the reference means a position above 11 of 26.

## 2026-12-23 look hol_coarse_ms_moesm4

<!-- look: hol_coarse_ms_moesm4 -->

- Registered (UTC): 2026-12-23T00:15:03Z
- Board: eic.challenge moesm4 (MOESM4, normalized truth)
- Entry: miniCANDI recipe v2 on the train+val model of holiday entry 'coarse_ms' (Fir /scratch/mforooz/t434/holiday/runs/coarse_ms_trainval, seeds 0,1; complete EIC dataset, tables eic_v1_7_acc34of34), blind-Average run copies /scratch/mforooz/t434/holiday_blind/runs/coarse_ms_blindavg/seed<k>, arithmetic core mean in count space, run-type tag cap (30 M ChIP-seq not paired-end, 60 M paired-end ChIP-seq, 50 M DNase-seq and ATAC-seq), mean-matched late blend with the neighbour-cell ridge at model share 0.25, no shrinkage, no ceiling, mixed control, 51 targets; blind tables eic_v1_7_acc34of34_blind_t434_cap50M (65c3dc36), blind evaluation set d7dc4355; processing corrected, raw track, no quantile normalization (moesm4_qn false)
- Recipe sha256: ebd720fae7342c740f71b26ae45797b8f84a3f640d977495132c217461f3a81f (cruxvault/results/t434/recipe/recipe_v2.json)
- Reference: our earlier entry t406_truthmatched_moesm4: 9 of 26 (all_published)
- Reading rule: One score of this entry, never rescored with changed settings; reported either way. Measures: position of 26 under the organizers' ranking statistic (tools/t399/board_stats.py, scope all_published; scored_only also reported), mean combined rank, median gwcorr, median nMSE, median rank of mse1obs, median ranks of mse, mseprom, msegene, mseenh, mse1imp. Better than the reference means a position above 9 of 26.

## 2026-12-23 look hol_base_moesm2

<!-- look: hol_base_moesm2 -->

- Registered (UTC): 2026-12-23T00:15:03Z
- Board: eic.challenge moesm2 (MOESM2, 2019 truth)
- Entry: miniCANDI recipe v2 on the train+val model of holiday entry 'base' (Fir /scratch/mforooz/t434/holiday/runs/base_trainval, seeds 3,4,5,6,7; complete EIC dataset, tables eic_v1_7_acc34of34), blind-Average run copies /scratch/mforooz/t434/holiday_blind/runs/base_blindavg/seed<k>, arithmetic core mean in count space, run-type tag cap (30 M ChIP-seq not paired-end, 60 M paired-end ChIP-seq, 50 M DNase-seq and ATAC-seq), mean-matched late blend with the neighbour-cell ridge at model share 0.25, no shrinkage, no ceiling, mixed control, 51 targets; blind tables eic_v1_7_acc34of34_blind_t434_cap50M (65c3dc36), blind evaluation set d7dc4355; processing recorded (PIPELINE_2019 constants)
- Recipe sha256: ebd720fae7342c740f71b26ae45797b8f84a3f640d977495132c217461f3a81f (cruxvault/results/t434/recipe/recipe_v2.json)
- Reference: our earlier entry t406_truthmatched_moesm2: 11 of 26 (all_published)
- Reading rule: One score of this entry, never rescored with changed settings; reported either way. Measures: position of 26 under the organizers' ranking statistic (tools/t399/board_stats.py, scope all_published; scored_only also reported), mean combined rank, median gwcorr, median nMSE, median rank of mse1obs, median ranks of mse, mseprom, msegene, mseenh, mse1imp. Better than the reference means a position above 11 of 26.

## 2026-12-23 look hol_base_moesm4

<!-- look: hol_base_moesm4 -->

- Registered (UTC): 2026-12-23T00:15:03Z
- Board: eic.challenge moesm4 (MOESM4, normalized truth)
- Entry: miniCANDI recipe v2 on the train+val model of holiday entry 'base' (Fir /scratch/mforooz/t434/holiday/runs/base_trainval, seeds 3,4,5,6,7; complete EIC dataset, tables eic_v1_7_acc34of34), blind-Average run copies /scratch/mforooz/t434/holiday_blind/runs/base_blindavg/seed<k>, arithmetic core mean in count space, run-type tag cap (30 M ChIP-seq not paired-end, 60 M paired-end ChIP-seq, 50 M DNase-seq and ATAC-seq), mean-matched late blend with the neighbour-cell ridge at model share 0.25, no shrinkage, no ceiling, mixed control, 51 targets; blind tables eic_v1_7_acc34of34_blind_t434_cap50M (65c3dc36), blind evaluation set d7dc4355; processing corrected, raw track, no quantile normalization (moesm4_qn false)
- Recipe sha256: ebd720fae7342c740f71b26ae45797b8f84a3f640d977495132c217461f3a81f (cruxvault/results/t434/recipe/recipe_v2.json)
- Reference: our earlier entry t406_truthmatched_moesm4: 9 of 26 (all_published)
- Reading rule: One score of this entry, never rescored with changed settings; reported either way. Measures: position of 26 under the organizers' ranking statistic (tools/t399/board_stats.py, scope all_published; scored_only also reported), mean combined rank, median gwcorr, median nMSE, median rank of mse1obs, median ranks of mse, mseprom, msegene, mseenh, mse1imp. Better than the reference means a position above 9 of 26.

## 2026-12-23 look hol_longctx_moesm2

<!-- look: hol_longctx_moesm2 -->

- Registered (UTC): 2026-12-23T01:32:39Z
- Board: eic.challenge moesm2 (MOESM2, 2019 truth)
- Entry: miniCANDI recipe v2 on the train+val model of entry 'longctx' (Fir /scratch/mforooz/t434/gz2/runs/longctx_trainval, seeds 0,1,2; complete EIC dataset, tables eic_v1_7_acc34of34), blind-Average run copies /scratch/mforooz/t434/holiday_blind/runs/longctx_blindavg/seed<k>, arithmetic core mean in count space, run-type tag cap (30 M ChIP-seq not paired-end, 60 M paired-end ChIP-seq, 50 M DNase-seq and ATAC-seq), mean-matched late blend with the neighbour-cell ridge at model share 0.25, no shrinkage, no ceiling, mixed control, 51 targets; blind tables eic_v1_7_acc34of34_blind_t434_cap50M (65c3dc36), blind evaluation set d7dc4355; processing recorded (PIPELINE_2019 constants)
- Recipe sha256: ebd720fae7342c740f71b26ae45797b8f84a3f640d977495132c217461f3a81f (cruxvault/results/t434/recipe/recipe_v2.json)
- Reference: our earlier entry t406_truthmatched_moesm2: 11 of 26 (all_published)
- Reading rule: One score of this entry, never rescored with changed settings; reported either way. Measures: position of 26 under the organizers' ranking statistic (tools/t399/board_stats.py, scope all_published; scored_only also reported), mean combined rank, median gwcorr, median nMSE, median rank of mse1obs, median ranks of mse, mseprom, msegene, mseenh, mse1imp. Better than the reference means a position above 11 of 26.

## 2026-12-23 look hol_longctx_moesm4

<!-- look: hol_longctx_moesm4 -->

- Registered (UTC): 2026-12-23T01:32:39Z
- Board: eic.challenge moesm4 (MOESM4, normalized truth)
- Entry: miniCANDI recipe v2 on the train+val model of entry 'longctx' (Fir /scratch/mforooz/t434/gz2/runs/longctx_trainval, seeds 0,1,2; complete EIC dataset, tables eic_v1_7_acc34of34), blind-Average run copies /scratch/mforooz/t434/holiday_blind/runs/longctx_blindavg/seed<k>, arithmetic core mean in count space, run-type tag cap (30 M ChIP-seq not paired-end, 60 M paired-end ChIP-seq, 50 M DNase-seq and ATAC-seq), mean-matched late blend with the neighbour-cell ridge at model share 0.25, no shrinkage, no ceiling, mixed control, 51 targets; blind tables eic_v1_7_acc34of34_blind_t434_cap50M (65c3dc36), blind evaluation set d7dc4355; processing corrected, raw track, no quantile normalization (moesm4_qn false)
- Recipe sha256: ebd720fae7342c740f71b26ae45797b8f84a3f640d977495132c217461f3a81f (cruxvault/results/t434/recipe/recipe_v2.json)
- Reference: our earlier entry t406_truthmatched_moesm4: 9 of 26 (all_published)
- Reading rule: One score of this entry, never rescored with changed settings; reported either way. Measures: position of 26 under the organizers' ranking statistic (tools/t399/board_stats.py, scope all_published; scored_only also reported), mean combined rank, median gwcorr, median nMSE, median rank of mse1obs, median ranks of mse, mseprom, msegene, mseenh, mse1imp. Better than the reference means a position above 9 of 26.

## 2026-12-23 look hol_coreassay_moesm2

<!-- look: hol_coreassay_moesm2 -->

- Registered (UTC): 2026-12-23T01:32:40Z
- Board: eic.challenge moesm2 (MOESM2, 2019 truth)
- Entry: miniCANDI recipe v2 on the train+val model of entry 'coreassay' (Fir /scratch/mforooz/t434/gz2/runs/coreassay_trainval, seeds 0,1,2; complete EIC dataset, tables eic_v1_7_acc34of34), blind-Average run copies /scratch/mforooz/t434/holiday_blind/runs/coreassay_blindavg/seed<k>, arithmetic core mean in count space, run-type tag cap (30 M ChIP-seq not paired-end, 60 M paired-end ChIP-seq, 50 M DNase-seq and ATAC-seq), mean-matched late blend with the neighbour-cell ridge at model share 0.25, no shrinkage, no ceiling, mixed control, 51 targets; blind tables eic_v1_7_acc34of34_blind_t434_cap50M (65c3dc36), blind evaluation set d7dc4355; processing recorded (PIPELINE_2019 constants)
- Recipe sha256: ebd720fae7342c740f71b26ae45797b8f84a3f640d977495132c217461f3a81f (cruxvault/results/t434/recipe/recipe_v2.json)
- Reference: our earlier entry t406_truthmatched_moesm2: 11 of 26 (all_published)
- Reading rule: One score of this entry, never rescored with changed settings; reported either way. Measures: position of 26 under the organizers' ranking statistic (tools/t399/board_stats.py, scope all_published; scored_only also reported), mean combined rank, median gwcorr, median nMSE, median rank of mse1obs, median ranks of mse, mseprom, msegene, mseenh, mse1imp. Better than the reference means a position above 11 of 26.

## 2026-12-23 look hol_coreassay_moesm4

<!-- look: hol_coreassay_moesm4 -->

- Registered (UTC): 2026-12-23T01:32:40Z
- Board: eic.challenge moesm4 (MOESM4, normalized truth)
- Entry: miniCANDI recipe v2 on the train+val model of entry 'coreassay' (Fir /scratch/mforooz/t434/gz2/runs/coreassay_trainval, seeds 0,1,2; complete EIC dataset, tables eic_v1_7_acc34of34), blind-Average run copies /scratch/mforooz/t434/holiday_blind/runs/coreassay_blindavg/seed<k>, arithmetic core mean in count space, run-type tag cap (30 M ChIP-seq not paired-end, 60 M paired-end ChIP-seq, 50 M DNase-seq and ATAC-seq), mean-matched late blend with the neighbour-cell ridge at model share 0.25, no shrinkage, no ceiling, mixed control, 51 targets; blind tables eic_v1_7_acc34of34_blind_t434_cap50M (65c3dc36), blind evaluation set d7dc4355; processing corrected, raw track, no quantile normalization (moesm4_qn false)
- Recipe sha256: ebd720fae7342c740f71b26ae45797b8f84a3f640d977495132c217461f3a81f (cruxvault/results/t434/recipe/recipe_v2.json)
- Reference: our earlier entry t406_truthmatched_moesm4: 9 of 26 (all_published)
- Reading rule: One score of this entry, never rescored with changed settings; reported either way. Measures: position of 26 under the organizers' ranking statistic (tools/t399/board_stats.py, scope all_published; scored_only also reported), mean combined rank, median gwcorr, median nMSE, median rank of mse1obs, median ranks of mse, mseprom, msegene, mseenh, mse1imp. Better than the reference means a position above 9 of 26.

## 2026-12-23 look hol_blindtask_moesm2

<!-- look: hol_blindtask_moesm2 -->

- Registered (UTC): 2026-12-23T01:32:40Z
- Board: eic.challenge moesm2 (MOESM2, 2019 truth)
- Entry: miniCANDI recipe v2 on the train+val model of entry 'blindtask' (Fir /scratch/mforooz/t434/gz2/runs/blindtask_trainval, seeds 0,1,2; complete EIC dataset, tables eic_v1_7_acc34of34), blind-Average run copies /scratch/mforooz/t434/holiday_blind/runs/blindtask_blindavg/seed<k>, arithmetic core mean in count space, run-type tag cap (30 M ChIP-seq not paired-end, 60 M paired-end ChIP-seq, 50 M DNase-seq and ATAC-seq), mean-matched late blend with the neighbour-cell ridge at model share 0.25, no shrinkage, no ceiling, mixed control, 51 targets; blind tables eic_v1_7_acc34of34_blind_t434_cap50M (65c3dc36), blind evaluation set d7dc4355; processing recorded (PIPELINE_2019 constants)
- Recipe sha256: ebd720fae7342c740f71b26ae45797b8f84a3f640d977495132c217461f3a81f (cruxvault/results/t434/recipe/recipe_v2.json)
- Reference: our earlier entry t406_truthmatched_moesm2: 11 of 26 (all_published)
- Reading rule: One score of this entry, never rescored with changed settings; reported either way. Measures: position of 26 under the organizers' ranking statistic (tools/t399/board_stats.py, scope all_published; scored_only also reported), mean combined rank, median gwcorr, median nMSE, median rank of mse1obs, median ranks of mse, mseprom, msegene, mseenh, mse1imp. Better than the reference means a position above 11 of 26.

## 2026-12-23 look hol_blindtask_moesm4

<!-- look: hol_blindtask_moesm4 -->

- Registered (UTC): 2026-12-23T01:32:40Z
- Board: eic.challenge moesm4 (MOESM4, normalized truth)
- Entry: miniCANDI recipe v2 on the train+val model of entry 'blindtask' (Fir /scratch/mforooz/t434/gz2/runs/blindtask_trainval, seeds 0,1,2; complete EIC dataset, tables eic_v1_7_acc34of34), blind-Average run copies /scratch/mforooz/t434/holiday_blind/runs/blindtask_blindavg/seed<k>, arithmetic core mean in count space, run-type tag cap (30 M ChIP-seq not paired-end, 60 M paired-end ChIP-seq, 50 M DNase-seq and ATAC-seq), mean-matched late blend with the neighbour-cell ridge at model share 0.25, no shrinkage, no ceiling, mixed control, 51 targets; blind tables eic_v1_7_acc34of34_blind_t434_cap50M (65c3dc36), blind evaluation set d7dc4355; processing corrected, raw track, no quantile normalization (moesm4_qn false)
- Recipe sha256: ebd720fae7342c740f71b26ae45797b8f84a3f640d977495132c217461f3a81f (cruxvault/results/t434/recipe/recipe_v2.json)
- Reference: our earlier entry t406_truthmatched_moesm4: 9 of 26 (all_published)
- Reading rule: One score of this entry, never rescored with changed settings; reported either way. Measures: position of 26 under the organizers' ranking statistic (tools/t399/board_stats.py, scope all_published; scored_only also reported), mean combined rank, median gwcorr, median nMSE, median rank of mse1obs, median ranks of mse, mseprom, msegene, mseenh, mse1imp. Better than the reference means a position above 9 of 26.

## 2026-12-23 look hol_longctx_coarse_moesm2

<!-- look: hol_longctx_coarse_moesm2 -->

- Registered (UTC): 2026-12-23T01:32:40Z
- Board: eic.challenge moesm2 (MOESM2, 2019 truth)
- Entry: miniCANDI recipe v2 on the train+val model of entry 'longctx_coarse' (Fir /scratch/mforooz/t434/gz2/runs/longctx_coarse_trainval, seeds 0,1,2; complete EIC dataset, tables eic_v1_7_acc34of34), blind-Average run copies /scratch/mforooz/t434/holiday_blind/runs/longctx_coarse_blindavg/seed<k>, arithmetic core mean in count space, run-type tag cap (30 M ChIP-seq not paired-end, 60 M paired-end ChIP-seq, 50 M DNase-seq and ATAC-seq), mean-matched late blend with the neighbour-cell ridge at model share 0.25, no shrinkage, no ceiling, mixed control, 51 targets; blind tables eic_v1_7_acc34of34_blind_t434_cap50M (65c3dc36), blind evaluation set d7dc4355; processing recorded (PIPELINE_2019 constants)
- Recipe sha256: ebd720fae7342c740f71b26ae45797b8f84a3f640d977495132c217461f3a81f (cruxvault/results/t434/recipe/recipe_v2.json)
- Reference: our earlier entry t406_truthmatched_moesm2: 11 of 26 (all_published)
- Reading rule: One score of this entry, never rescored with changed settings; reported either way. Measures: position of 26 under the organizers' ranking statistic (tools/t399/board_stats.py, scope all_published; scored_only also reported), mean combined rank, median gwcorr, median nMSE, median rank of mse1obs, median ranks of mse, mseprom, msegene, mseenh, mse1imp. Better than the reference means a position above 11 of 26.

## 2026-12-23 look hol_longctx_coarse_moesm4

<!-- look: hol_longctx_coarse_moesm4 -->

- Registered (UTC): 2026-12-23T01:32:40Z
- Board: eic.challenge moesm4 (MOESM4, normalized truth)
- Entry: miniCANDI recipe v2 on the train+val model of entry 'longctx_coarse' (Fir /scratch/mforooz/t434/gz2/runs/longctx_coarse_trainval, seeds 0,1,2; complete EIC dataset, tables eic_v1_7_acc34of34), blind-Average run copies /scratch/mforooz/t434/holiday_blind/runs/longctx_coarse_blindavg/seed<k>, arithmetic core mean in count space, run-type tag cap (30 M ChIP-seq not paired-end, 60 M paired-end ChIP-seq, 50 M DNase-seq and ATAC-seq), mean-matched late blend with the neighbour-cell ridge at model share 0.25, no shrinkage, no ceiling, mixed control, 51 targets; blind tables eic_v1_7_acc34of34_blind_t434_cap50M (65c3dc36), blind evaluation set d7dc4355; processing corrected, raw track, no quantile normalization (moesm4_qn false)
- Recipe sha256: ebd720fae7342c740f71b26ae45797b8f84a3f640d977495132c217461f3a81f (cruxvault/results/t434/recipe/recipe_v2.json)
- Reference: our earlier entry t406_truthmatched_moesm4: 9 of 26 (all_published)
- Reading rule: One score of this entry, never rescored with changed settings; reported either way. Measures: position of 26 under the organizers' ranking statistic (tools/t399/board_stats.py, scope all_published; scored_only also reported), mean combined rank, median gwcorr, median nMSE, median rank of mse1obs, median ranks of mse, mseprom, msegene, mseenh, mse1imp. Better than the reference means a position above 9 of 26.

## 2026-12-23 look hol_avgdrop_moesm2

<!-- look: hol_avgdrop_moesm2 -->

- Registered (UTC): 2026-12-23T01:32:40Z
- Board: eic.challenge moesm2 (MOESM2, 2019 truth)
- Entry: miniCANDI recipe v2 on the train+val model of entry 'avgdrop' (Fir /scratch/mforooz/t434/gz2/runs/avgdrop_trainval, seeds 0,1; complete EIC dataset, tables eic_v1_7_acc34of34), blind-Average run copies /scratch/mforooz/t434/holiday_blind/runs/avgdrop_blindavg/seed<k>, arithmetic core mean in count space, run-type tag cap (30 M ChIP-seq not paired-end, 60 M paired-end ChIP-seq, 50 M DNase-seq and ATAC-seq), mean-matched late blend with the neighbour-cell ridge at model share 0.25, no shrinkage, no ceiling, mixed control, 51 targets; blind tables eic_v1_7_acc34of34_blind_t434_cap50M (65c3dc36), blind evaluation set d7dc4355; processing recorded (PIPELINE_2019 constants)
- Recipe sha256: ebd720fae7342c740f71b26ae45797b8f84a3f640d977495132c217461f3a81f (cruxvault/results/t434/recipe/recipe_v2.json)
- Reference: our earlier entry t406_truthmatched_moesm2: 11 of 26 (all_published)
- Reading rule: One score of this entry, never rescored with changed settings; reported either way. Measures: position of 26 under the organizers' ranking statistic (tools/t399/board_stats.py, scope all_published; scored_only also reported), mean combined rank, median gwcorr, median nMSE, median rank of mse1obs, median ranks of mse, mseprom, msegene, mseenh, mse1imp. Better than the reference means a position above 11 of 26.

## 2026-12-23 look hol_avgdrop_moesm4

<!-- look: hol_avgdrop_moesm4 -->

- Registered (UTC): 2026-12-23T01:32:40Z
- Board: eic.challenge moesm4 (MOESM4, normalized truth)
- Entry: miniCANDI recipe v2 on the train+val model of entry 'avgdrop' (Fir /scratch/mforooz/t434/gz2/runs/avgdrop_trainval, seeds 0,1; complete EIC dataset, tables eic_v1_7_acc34of34), blind-Average run copies /scratch/mforooz/t434/holiday_blind/runs/avgdrop_blindavg/seed<k>, arithmetic core mean in count space, run-type tag cap (30 M ChIP-seq not paired-end, 60 M paired-end ChIP-seq, 50 M DNase-seq and ATAC-seq), mean-matched late blend with the neighbour-cell ridge at model share 0.25, no shrinkage, no ceiling, mixed control, 51 targets; blind tables eic_v1_7_acc34of34_blind_t434_cap50M (65c3dc36), blind evaluation set d7dc4355; processing corrected, raw track, no quantile normalization (moesm4_qn false)
- Recipe sha256: ebd720fae7342c740f71b26ae45797b8f84a3f640d977495132c217461f3a81f (cruxvault/results/t434/recipe/recipe_v2.json)
- Reference: our earlier entry t406_truthmatched_moesm4: 9 of 26 (all_published)
- Reading rule: One score of this entry, never rescored with changed settings; reported either way. Measures: position of 26 under the organizers' ranking statistic (tools/t399/board_stats.py, scope all_published; scored_only also reported), mean combined rank, median gwcorr, median nMSE, median rank of mse1obs, median ranks of mse, mseprom, msegene, mseenh, mse1imp. Better than the reference means a position above 9 of 26.

## 2026-12-23 look hol_reqdrop_moesm2

<!-- look: hol_reqdrop_moesm2 -->

- Registered (UTC): 2026-12-23T01:32:40Z
- Board: eic.challenge moesm2 (MOESM2, 2019 truth)
- Entry: miniCANDI recipe v2 on the train+val model of entry 'reqdrop' (Fir /scratch/mforooz/t434/gz2/runs/reqdrop_trainval, seeds 0,1; complete EIC dataset, tables eic_v1_7_acc34of34), blind-Average run copies /scratch/mforooz/t434/holiday_blind/runs/reqdrop_blindavg/seed<k>, arithmetic core mean in count space, run-type tag cap (30 M ChIP-seq not paired-end, 60 M paired-end ChIP-seq, 50 M DNase-seq and ATAC-seq), mean-matched late blend with the neighbour-cell ridge at model share 0.25, no shrinkage, no ceiling, mixed control, 51 targets; blind tables eic_v1_7_acc34of34_blind_t434_cap50M (65c3dc36), blind evaluation set d7dc4355; processing recorded (PIPELINE_2019 constants)
- Recipe sha256: ebd720fae7342c740f71b26ae45797b8f84a3f640d977495132c217461f3a81f (cruxvault/results/t434/recipe/recipe_v2.json)
- Reference: our earlier entry t406_truthmatched_moesm2: 11 of 26 (all_published)
- Reading rule: One score of this entry, never rescored with changed settings; reported either way. Measures: position of 26 under the organizers' ranking statistic (tools/t399/board_stats.py, scope all_published; scored_only also reported), mean combined rank, median gwcorr, median nMSE, median rank of mse1obs, median ranks of mse, mseprom, msegene, mseenh, mse1imp. Better than the reference means a position above 11 of 26.

## 2026-12-23 look hol_reqdrop_moesm4

<!-- look: hol_reqdrop_moesm4 -->

- Registered (UTC): 2026-12-23T01:32:40Z
- Board: eic.challenge moesm4 (MOESM4, normalized truth)
- Entry: miniCANDI recipe v2 on the train+val model of entry 'reqdrop' (Fir /scratch/mforooz/t434/gz2/runs/reqdrop_trainval, seeds 0,1; complete EIC dataset, tables eic_v1_7_acc34of34), blind-Average run copies /scratch/mforooz/t434/holiday_blind/runs/reqdrop_blindavg/seed<k>, arithmetic core mean in count space, run-type tag cap (30 M ChIP-seq not paired-end, 60 M paired-end ChIP-seq, 50 M DNase-seq and ATAC-seq), mean-matched late blend with the neighbour-cell ridge at model share 0.25, no shrinkage, no ceiling, mixed control, 51 targets; blind tables eic_v1_7_acc34of34_blind_t434_cap50M (65c3dc36), blind evaluation set d7dc4355; processing corrected, raw track, no quantile normalization (moesm4_qn false)
- Recipe sha256: ebd720fae7342c740f71b26ae45797b8f84a3f640d977495132c217461f3a81f (cruxvault/results/t434/recipe/recipe_v2.json)
- Reference: our earlier entry t406_truthmatched_moesm4: 9 of 26 (all_published)
- Reading rule: One score of this entry, never rescored with changed settings; reported either way. Measures: position of 26 under the organizers' ranking statistic (tools/t399/board_stats.py, scope all_published; scored_only also reported), mean combined rank, median gwcorr, median nMSE, median rank of mse1obs, median ranks of mse, mseprom, msegene, mseenh, mse1imp. Better than the reference means a position above 9 of 26.

## 2026-12-23 look hol_longctx2048_moesm2

<!-- look: hol_longctx2048_moesm2 -->

- Registered (UTC): 2026-12-23T01:32:41Z
- Board: eic.challenge moesm2 (MOESM2, 2019 truth)
- Entry: miniCANDI recipe v2 on the train+val model of entry 'longctx2048' (Fir /scratch/mforooz/t434/gz2/runs/longctx2048_trainval, seeds 0; complete EIC dataset, tables eic_v1_7_acc34of34), blind-Average run copies /scratch/mforooz/t434/holiday_blind/runs/longctx2048_blindavg/seed<k>, arithmetic core mean in count space, run-type tag cap (30 M ChIP-seq not paired-end, 60 M paired-end ChIP-seq, 50 M DNase-seq and ATAC-seq), mean-matched late blend with the neighbour-cell ridge at model share 0.25, no shrinkage, no ceiling, mixed control, 51 targets; blind tables eic_v1_7_acc34of34_blind_t434_cap50M (65c3dc36), blind evaluation set d7dc4355; processing recorded (PIPELINE_2019 constants)
- Recipe sha256: ebd720fae7342c740f71b26ae45797b8f84a3f640d977495132c217461f3a81f (cruxvault/results/t434/recipe/recipe_v2.json)
- Reference: our earlier entry t406_truthmatched_moesm2: 11 of 26 (all_published)
- Reading rule: One score of this entry, never rescored with changed settings; reported either way. Measures: position of 26 under the organizers' ranking statistic (tools/t399/board_stats.py, scope all_published; scored_only also reported), mean combined rank, median gwcorr, median nMSE, median rank of mse1obs, median ranks of mse, mseprom, msegene, mseenh, mse1imp. Better than the reference means a position above 11 of 26.

## 2026-12-23 look hol_longctx2048_moesm4

<!-- look: hol_longctx2048_moesm4 -->

- Registered (UTC): 2026-12-23T01:32:41Z
- Board: eic.challenge moesm4 (MOESM4, normalized truth)
- Entry: miniCANDI recipe v2 on the train+val model of entry 'longctx2048' (Fir /scratch/mforooz/t434/gz2/runs/longctx2048_trainval, seeds 0; complete EIC dataset, tables eic_v1_7_acc34of34), blind-Average run copies /scratch/mforooz/t434/holiday_blind/runs/longctx2048_blindavg/seed<k>, arithmetic core mean in count space, run-type tag cap (30 M ChIP-seq not paired-end, 60 M paired-end ChIP-seq, 50 M DNase-seq and ATAC-seq), mean-matched late blend with the neighbour-cell ridge at model share 0.25, no shrinkage, no ceiling, mixed control, 51 targets; blind tables eic_v1_7_acc34of34_blind_t434_cap50M (65c3dc36), blind evaluation set d7dc4355; processing corrected, raw track, no quantile normalization (moesm4_qn false)
- Recipe sha256: ebd720fae7342c740f71b26ae45797b8f84a3f640d977495132c217461f3a81f (cruxvault/results/t434/recipe/recipe_v2.json)
- Reference: our earlier entry t406_truthmatched_moesm4: 9 of 26 (all_published)
- Reading rule: One score of this entry, never rescored with changed settings; reported either way. Measures: position of 26 under the organizers' ranking statistic (tools/t399/board_stats.py, scope all_published; scored_only also reported), mean combined rank, median gwcorr, median nMSE, median rank of mse1obs, median ranks of mse, mseprom, msegene, mseenh, mse1imp. Better than the reference means a position above 9 of 26.

## 2026-12-23 look iter_sc_k2_moesm2

<!-- look: iter_sc_k2_moesm2 -->

- Registered (UTC): 2026-12-23T01:32:41Z
- Board: eic.challenge moesm2 (MOESM2, 2019 truth)
- Entry: miniCANDI recipe v2 on the train+val model of entry 'sc_k2' (Fir /scratch/mforooz/t434/iter/runs/sc_trainval, seeds 0,1; K=2 model passes at inference (MINICANDI_ITER), complete EIC dataset, tables eic_v1_7_acc34of34), blind-Average run copies /scratch/mforooz/t434/holiday_blind/runs/sc_k2_blindavg/seed<k>, arithmetic core mean in count space, run-type tag cap (30 M ChIP-seq not paired-end, 60 M paired-end ChIP-seq, 50 M DNase-seq and ATAC-seq), mean-matched late blend with the neighbour-cell ridge at model share 0.25, no shrinkage, no ceiling, mixed control, 51 targets; blind tables eic_v1_7_acc34of34_blind_t434_cap50M (65c3dc36), blind evaluation set d7dc4355; processing recorded (PIPELINE_2019 constants)
- Recipe sha256: ebd720fae7342c740f71b26ae45797b8f84a3f640d977495132c217461f3a81f (cruxvault/results/t434/recipe/recipe_v2.json)
- Reference: our earlier entry t406_truthmatched_moesm2: 11 of 26 (all_published)
- Reading rule: One score of this entry, never rescored with changed settings; reported either way. Measures: position of 26 under the organizers' ranking statistic (tools/t399/board_stats.py, scope all_published; scored_only also reported), mean combined rank, median gwcorr, median nMSE, median rank of mse1obs, median ranks of mse, mseprom, msegene, mseenh, mse1imp. Better than the reference means a position above 11 of 26.

## 2026-12-23 look iter_sc_k2_moesm4

<!-- look: iter_sc_k2_moesm4 -->

- Registered (UTC): 2026-12-23T01:32:41Z
- Board: eic.challenge moesm4 (MOESM4, normalized truth)
- Entry: miniCANDI recipe v2 on the train+val model of entry 'sc_k2' (Fir /scratch/mforooz/t434/iter/runs/sc_trainval, seeds 0,1; K=2 model passes at inference (MINICANDI_ITER), complete EIC dataset, tables eic_v1_7_acc34of34), blind-Average run copies /scratch/mforooz/t434/holiday_blind/runs/sc_k2_blindavg/seed<k>, arithmetic core mean in count space, run-type tag cap (30 M ChIP-seq not paired-end, 60 M paired-end ChIP-seq, 50 M DNase-seq and ATAC-seq), mean-matched late blend with the neighbour-cell ridge at model share 0.25, no shrinkage, no ceiling, mixed control, 51 targets; blind tables eic_v1_7_acc34of34_blind_t434_cap50M (65c3dc36), blind evaluation set d7dc4355; processing corrected, raw track, no quantile normalization (moesm4_qn false)
- Recipe sha256: ebd720fae7342c740f71b26ae45797b8f84a3f640d977495132c217461f3a81f (cruxvault/results/t434/recipe/recipe_v2.json)
- Reference: our earlier entry t406_truthmatched_moesm4: 9 of 26 (all_published)
- Reading rule: One score of this entry, never rescored with changed settings; reported either way. Measures: position of 26 under the organizers' ranking statistic (tools/t399/board_stats.py, scope all_published; scored_only also reported), mean combined rank, median gwcorr, median nMSE, median rank of mse1obs, median ranks of mse, mseprom, msegene, mseenh, mse1imp. Better than the reference means a position above 9 of 26.

## 2026-12-23 look iter_scnu_k2_moesm2

<!-- look: iter_scnu_k2_moesm2 -->

- Registered (UTC): 2026-12-23T01:32:41Z
- Board: eic.challenge moesm2 (MOESM2, 2019 truth)
- Entry: miniCANDI recipe v2 on the train+val model of entry 'scnu_k2' (Fir /scratch/mforooz/t434/iter/runs/scnu_trainval, seeds 0,1; K=2 model passes at inference (MINICANDI_ITER), complete EIC dataset, tables eic_v1_7_acc34of34), blind-Average run copies /scratch/mforooz/t434/holiday_blind/runs/scnu_k2_blindavg/seed<k>, arithmetic core mean in count space, run-type tag cap (30 M ChIP-seq not paired-end, 60 M paired-end ChIP-seq, 50 M DNase-seq and ATAC-seq), mean-matched late blend with the neighbour-cell ridge at model share 0.25, no shrinkage, no ceiling, mixed control, 51 targets; blind tables eic_v1_7_acc34of34_blind_t434_cap50M (65c3dc36), blind evaluation set d7dc4355; processing recorded (PIPELINE_2019 constants)
- Recipe sha256: ebd720fae7342c740f71b26ae45797b8f84a3f640d977495132c217461f3a81f (cruxvault/results/t434/recipe/recipe_v2.json)
- Reference: our earlier entry t406_truthmatched_moesm2: 11 of 26 (all_published)
- Reading rule: One score of this entry, never rescored with changed settings; reported either way. Measures: position of 26 under the organizers' ranking statistic (tools/t399/board_stats.py, scope all_published; scored_only also reported), mean combined rank, median gwcorr, median nMSE, median rank of mse1obs, median ranks of mse, mseprom, msegene, mseenh, mse1imp. Better than the reference means a position above 11 of 26.

## 2026-12-23 look iter_scnu_k2_moesm4

<!-- look: iter_scnu_k2_moesm4 -->

- Registered (UTC): 2026-12-23T01:32:41Z
- Board: eic.challenge moesm4 (MOESM4, normalized truth)
- Entry: miniCANDI recipe v2 on the train+val model of entry 'scnu_k2' (Fir /scratch/mforooz/t434/iter/runs/scnu_trainval, seeds 0,1; K=2 model passes at inference (MINICANDI_ITER), complete EIC dataset, tables eic_v1_7_acc34of34), blind-Average run copies /scratch/mforooz/t434/holiday_blind/runs/scnu_k2_blindavg/seed<k>, arithmetic core mean in count space, run-type tag cap (30 M ChIP-seq not paired-end, 60 M paired-end ChIP-seq, 50 M DNase-seq and ATAC-seq), mean-matched late blend with the neighbour-cell ridge at model share 0.25, no shrinkage, no ceiling, mixed control, 51 targets; blind tables eic_v1_7_acc34of34_blind_t434_cap50M (65c3dc36), blind evaluation set d7dc4355; processing corrected, raw track, no quantile normalization (moesm4_qn false)
- Recipe sha256: ebd720fae7342c740f71b26ae45797b8f84a3f640d977495132c217461f3a81f (cruxvault/results/t434/recipe/recipe_v2.json)
- Reference: our earlier entry t406_truthmatched_moesm4: 9 of 26 (all_published)
- Reading rule: One score of this entry, never rescored with changed settings; reported either way. Measures: position of 26 under the organizers' ranking statistic (tools/t399/board_stats.py, scope all_published; scored_only also reported), mean combined rank, median gwcorr, median nMSE, median rank of mse1obs, median ranks of mse, mseprom, msegene, mseenh, mse1imp. Better than the reference means a position above 9 of 26.

## 2026-12-23 look iter_sc4x_k2_moesm2

<!-- look: iter_sc4x_k2_moesm2 -->

- Registered (UTC): 2026-12-23T01:32:41Z
- Board: eic.challenge moesm2 (MOESM2, 2019 truth)
- Entry: miniCANDI recipe v2 on the train+val model of entry 'sc4x_k2' (Fir /scratch/mforooz/t434/iter/runs/sc4x_trainval, seeds 0,1; K=2 model passes at inference (MINICANDI_ITER), complete EIC dataset, tables eic_v1_7_acc34of34), blind-Average run copies /scratch/mforooz/t434/holiday_blind/runs/sc4x_k2_blindavg/seed<k>, arithmetic core mean in count space, run-type tag cap (30 M ChIP-seq not paired-end, 60 M paired-end ChIP-seq, 50 M DNase-seq and ATAC-seq), mean-matched late blend with the neighbour-cell ridge at model share 0.25, no shrinkage, no ceiling, mixed control, 51 targets; blind tables eic_v1_7_acc34of34_blind_t434_cap50M (65c3dc36), blind evaluation set d7dc4355; processing recorded (PIPELINE_2019 constants)
- Recipe sha256: ebd720fae7342c740f71b26ae45797b8f84a3f640d977495132c217461f3a81f (cruxvault/results/t434/recipe/recipe_v2.json)
- Reference: our earlier entry t406_truthmatched_moesm2: 11 of 26 (all_published)
- Reading rule: One score of this entry, never rescored with changed settings; reported either way. Measures: position of 26 under the organizers' ranking statistic (tools/t399/board_stats.py, scope all_published; scored_only also reported), mean combined rank, median gwcorr, median nMSE, median rank of mse1obs, median ranks of mse, mseprom, msegene, mseenh, mse1imp. Better than the reference means a position above 11 of 26.

## 2026-12-23 look iter_sc4x_k2_moesm4

<!-- look: iter_sc4x_k2_moesm4 -->

- Registered (UTC): 2026-12-23T01:32:41Z
- Board: eic.challenge moesm4 (MOESM4, normalized truth)
- Entry: miniCANDI recipe v2 on the train+val model of entry 'sc4x_k2' (Fir /scratch/mforooz/t434/iter/runs/sc4x_trainval, seeds 0,1; K=2 model passes at inference (MINICANDI_ITER), complete EIC dataset, tables eic_v1_7_acc34of34), blind-Average run copies /scratch/mforooz/t434/holiday_blind/runs/sc4x_k2_blindavg/seed<k>, arithmetic core mean in count space, run-type tag cap (30 M ChIP-seq not paired-end, 60 M paired-end ChIP-seq, 50 M DNase-seq and ATAC-seq), mean-matched late blend with the neighbour-cell ridge at model share 0.25, no shrinkage, no ceiling, mixed control, 51 targets; blind tables eic_v1_7_acc34of34_blind_t434_cap50M (65c3dc36), blind evaluation set d7dc4355; processing corrected, raw track, no quantile normalization (moesm4_qn false)
- Recipe sha256: ebd720fae7342c740f71b26ae45797b8f84a3f640d977495132c217461f3a81f (cruxvault/results/t434/recipe/recipe_v2.json)
- Reference: our earlier entry t406_truthmatched_moesm4: 9 of 26 (all_published)
- Reading rule: One score of this entry, never rescored with changed settings; reported either way. Measures: position of 26 under the organizers' ranking statistic (tools/t399/board_stats.py, scope all_published; scored_only also reported), mean combined rank, median gwcorr, median nMSE, median rank of mse1obs, median ranks of mse, mseprom, msegene, mseenh, mse1imp. Better than the reference means a position above 9 of 26.

## 2026-12-23 look iter_base4x_k1_moesm2

<!-- look: iter_base4x_k1_moesm2 -->

- Registered (UTC): 2026-12-23T01:32:41Z
- Board: eic.challenge moesm2 (MOESM2, 2019 truth)
- Entry: miniCANDI recipe v2 on the train+val model of entry 'base4x_k1' (Fir /scratch/mforooz/t434/iter/runs/base4x_trainval, seeds 0; K=1 model passes at inference (MINICANDI_ITER), complete EIC dataset, tables eic_v1_7_acc34of34), blind-Average run copies /scratch/mforooz/t434/holiday_blind/runs/base4x_k1_blindavg/seed<k>, arithmetic core mean in count space, run-type tag cap (30 M ChIP-seq not paired-end, 60 M paired-end ChIP-seq, 50 M DNase-seq and ATAC-seq), mean-matched late blend with the neighbour-cell ridge at model share 0.25, no shrinkage, no ceiling, mixed control, 51 targets; blind tables eic_v1_7_acc34of34_blind_t434_cap50M (65c3dc36), blind evaluation set d7dc4355; processing recorded (PIPELINE_2019 constants)
- Recipe sha256: ebd720fae7342c740f71b26ae45797b8f84a3f640d977495132c217461f3a81f (cruxvault/results/t434/recipe/recipe_v2.json)
- Reference: our earlier entry t406_truthmatched_moesm2: 11 of 26 (all_published)
- Reading rule: One score of this entry, never rescored with changed settings; reported either way. Measures: position of 26 under the organizers' ranking statistic (tools/t399/board_stats.py, scope all_published; scored_only also reported), mean combined rank, median gwcorr, median nMSE, median rank of mse1obs, median ranks of mse, mseprom, msegene, mseenh, mse1imp. Better than the reference means a position above 11 of 26.

## 2026-12-23 look iter_base4x_k1_moesm4

<!-- look: iter_base4x_k1_moesm4 -->

- Registered (UTC): 2026-12-23T01:32:42Z
- Board: eic.challenge moesm4 (MOESM4, normalized truth)
- Entry: miniCANDI recipe v2 on the train+val model of entry 'base4x_k1' (Fir /scratch/mforooz/t434/iter/runs/base4x_trainval, seeds 0; K=1 model passes at inference (MINICANDI_ITER), complete EIC dataset, tables eic_v1_7_acc34of34), blind-Average run copies /scratch/mforooz/t434/holiday_blind/runs/base4x_k1_blindavg/seed<k>, arithmetic core mean in count space, run-type tag cap (30 M ChIP-seq not paired-end, 60 M paired-end ChIP-seq, 50 M DNase-seq and ATAC-seq), mean-matched late blend with the neighbour-cell ridge at model share 0.25, no shrinkage, no ceiling, mixed control, 51 targets; blind tables eic_v1_7_acc34of34_blind_t434_cap50M (65c3dc36), blind evaluation set d7dc4355; processing corrected, raw track, no quantile normalization (moesm4_qn false)
- Recipe sha256: ebd720fae7342c740f71b26ae45797b8f84a3f640d977495132c217461f3a81f (cruxvault/results/t434/recipe/recipe_v2.json)
- Reference: our earlier entry t406_truthmatched_moesm4: 9 of 26 (all_published)
- Reading rule: One score of this entry, never rescored with changed settings; reported either way. Measures: position of 26 under the organizers' ranking statistic (tools/t399/board_stats.py, scope all_published; scored_only also reported), mean combined rank, median gwcorr, median nMSE, median rank of mse1obs, median ranks of mse, mseprom, msegene, mseenh, mse1imp. Better than the reference means a position above 9 of 26.
