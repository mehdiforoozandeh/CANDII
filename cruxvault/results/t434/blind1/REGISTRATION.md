# Blind entry 1: registration (status: draft, not registered)

This file is the staged text of the two registrations of blind entry 1. It is a draft. No row of
`../prereg/LOOKS.tsv` and no section of `../prereg/PREREG.md` exists for these looks yet, and
`order.py check` refuses every blind job until both are registered and pushed. The foreman's go step runs the two commands below on the umbrella
branch `exp/t434-final-recipe`. Each command appends one dated section with the look's marker to
`PREREG.md`, appends one row (status `registered`) to `LOOKS.tsv`, and commits both files. Then
the foreman pushes the branch.

## The two looks

| look | board | truth | processing | reference (our earlier entry, scope all_published) |
|---|---|---|---|---|
| `blind1_moesm2` | EIC blind, MOESM2 | 2019 truth | recorded | 11 of 26 (`t406_truthmatched_moesm2`) |
| `blind1_moesm4` | EIC blind, MOESM4 | normalized truth | corrected, raw track (recipe v1 `moesm4_qn` false) | 9 of 26 (`t406_truthmatched_moesm4`) |

Both looks score one entry each: recipe v1 (`cruxvault/results/t434/recipe/recipe_v1.json`,
sha256 `96a2e3d0dfc8901864bd0f7604fafc6be1163679a00ac4d760b844e4fd7feda5`), the train+val model
`runs_t434/base_mm_nd_trainval` seeds 0, 1, 2 on run copies whose checkpoint reads the blind
Average, the arithmetic mean of the seed cores, late fusion at weight 0.625, the ceiling and rho
of `recipe_v1.json` (the all-validation fits on the fused renders, `valboard/fits/fit_cap_late.tsv`
and `fit_rho_late.tsv`), the mixed control, 51 targets.

The fork 4 skip rule is read over the MOESM4 arm actually scored, the raw track (D30, 2026-12-14):
recipe v1 has `moesm4_qn` false because the quantile-normalized arm lost on validation, so that
arm is not entered and does not enter the rule.

## Commands (go step, umbrella checkout, after C23 is merged)

```bash
P=/Users/mforooz/miniforge3/envs/candii/bin/python; export PYTHONPATH=$PWD/src:$PWD
R=cruxvault/results/t434/recipe/recipe_v1.json
ENTRY="miniCANDI recipe v1: base_mm_nd_trainval seeds 0-2 (blind-Average run copies), arithmetic core mean, late fusion w=0.625, recipe_v1 ceiling and rho (all-validation fits on fused renders), mixed control, 51 targets"
MEAS="position of 26 under the organizers' ranking statistic (tools/t399/board_stats.py, scope all_published; scored_only also reported), mean combined rank, median gwcorr, median nMSE, median rank of mse1obs, median ranks of mse, mseprom, msegene, mseenh, mse1imp"
$P -m tools.t434.prereg register --look blind1_moesm2 --board "eic.challenge moesm2 (MOESM2, 2019 truth)" \
  --entry "$ENTRY; processing recorded (PIPELINE_2019 constants, D15)" --recipe $R \
  --reference "our earlier entry t406_truthmatched_moesm2: 11 of 26 (all_published)" \
  --rule "One score of this entry, never rescored with changed settings; reported either way. Measures: $MEAS. Better than the reference means a position above 11 of 26."
$P -m tools.t434.prereg register --look blind1_moesm4 --board "eic.challenge moesm4 (MOESM4, normalized truth)" \
  --entry "$ENTRY; processing corrected (single-end, deduplicated, 30 M ChIP-seq, 50 M DNase-seq), raw track, no quantile normalization (moesm4_qn false)" --recipe $R \
  --reference "our earlier entry t406_truthmatched_moesm4: 9 of 26 (all_published)" \
  --rule "One score of this entry, never rescored with changed settings; reported either way. Measures: $MEAS. Fork 4 skip rule (arms/RULES.md, D13), read over the MOESM4 arm this entry scores (D30): the raw track at corrected processing; the quantile-normalized arm lost on validation and is not entered. If this entry places worse than 9 of 26 on MOESM4, MOESM4 is reported and no longer optimized (arms/fork4/SKIP.md); at 9 of 26 or better it is pursued."
git push origin HEAD:exp/t434-final-recipe
$P cruxvault/results/t434/blind1/order.py check     # must print two `ok` lines
```

`register` commits only `PREREG.md` and `LOOKS.tsv`. The look count (`prereg count`) does not
change at registration; it rises when `submit_blind.sh` sets the status `submitted` after the
first blind job.

Blind looks so far: 30

## Code change inside the open look, disclosed (2026-12-15)

The code kit this entry runs was replaced after the looks opened and before any prediction
existed. Kit `T434C23b` replaces `T434C23` on Nibi. It carries one change,
`tools/minicandi/dataset.py` (commit 949eaac3): the base-view set the leave-one-cell-out Average
is read against now ignores rows listed in `tools/onion_eval/defective_rows.tsv` in every mode,
not in training mode alone. Without it the blind pass stops with a `RoleError` on
`ENCSR806XIU.br2.uniform.base` and predicts nothing.

What the disclosure rests on, each checked rather than assumed:

- No blind prediction existed. `BLIND_PASSES.tsv` beside the eval set holds one `started` row for
  `predict:.../runs_t434/base_mm_nd_trainval_blindavg/seed0` (2026-12-15T11:59:52Z) and no
  `predicted` row. The prediction store `/scratch/mforooz/t434/cores` did not exist.
- Three probe attempts (Nibi 30424898, 30425141, 30444134) all died before predicting, on a
  missing track table, missing measurement folders, and this role error.
- The change cannot have moved a number already recorded. In training mode the base-view set is
  unchanged, so every Average built so far and every model trained on one is bit-identical.
- The gate for both looks was already open (2026-12-15T11:47:02Z), so this is a change inside an
  open look. That is why it is written here instead of being treated as a pre-registration edit.

The looks are not rescored and the registered entry is unchanged.
