# Blind entry 2: registration DRAFT (not registered, not committed)

Status: **draft**. Nothing here is minted. No row of `../prereg/LOOKS.tsv` and no section of
`../prereg/PREREG.md` exists for these looks. Registering a line is the PI's, so the two commands
in section 5 are for the PI to run, not for an agent.

Written 2026-12-20, after the PI lifted the hold on the blind entry and ruled that it runs
alongside the other two boards.

## 1. Why a second entry exists

Blind entry 1 was registered 2026-12-15 (looks `blind1_moesm2`, `blind1_moesm4`, recipe v1,
sha256 `96a2e3d0...`). It ran as far as the blend and **never produced a score**. Both rows of
`LOOKS.tsv` still read status `submitted`, `prereg_commit` `pending` and an empty `result_path`.

Three changes of 2026-12-20 void its predictions:

1. The data tables dropped most accessibility training data. 14 training experiments are
   recovered and the model is retrained, so the checkpoints entry 1 predicted with no longer
   stand for the method.
2. The ruling of 2026-12-08, that the model trains only on background-control experiments an
   actual experiment cites, had never taken effect. It is applied in the same rebuild and drops
   9 uncited control experiments and 54 rows.
3. The PI closed the recipe on 2026-12-19. Recipe v2 differs from version 1 in four settings.

Nothing of entry 1 survives. The neighbour-cell ridge is not the model, but it is fitted on the
training tables that the recovery changes, so it is refitted too.

**Disclosure, approved 2026-12-20.** Entry 1 is an open look with no score. Both `blind1_*` rows
stay in `LOOKS.tsv` and are spent; their `result_path` is set to a note saying the entry was
abandoned before any score existed because the model was retrained. The rows are not deleted and
the look ids are not reused.

## 1b. Coverage: all 51 challenge tracks, no fewer and no more

Established on disk 2026-12-20, because the PI requires that we train, validate and test on every
track of the challenge and on no others.

The target list is `cruxvault/results/t434/blind1/targets.tsv`: 51 rows, 51 distinct experiment
accessions, 12 cells, 8 assays. Its authority is
`cruxvault/results/t406/blindtruth/truth_depth.tsv` (51 rows, 51 distinct targets, sha256
`16c200f0337a1a0215ce60507637e1283bb081ce09b716d40673b4311cf41b91`), read by
`recipe.load_blind_rows`, which keeps only the recorded metadata columns.

The blind tables on Nibi
(`/scratch/mforooz/t399/blind/tables/eic_v1_3_blind_t399_cap50M/measurements.tsv`) hold 552 rows
with the blind role over 62 experiments. Dropping the `chipseq-control` rows leaves **exactly 51**
target experiments and 51 distinct `eic_track` values, with the same per-assay counts as
`targets.tsv`:

| assay | targets |
|---|---|
| H3K27me3 | 9 |
| H3K9me3 | 9 |
| H3K36me3 | 8 |
| H3K27ac | 7 |
| H3K4me1 | 7 |
| H3K4me3 | 5 |
| DNase-seq | 3 |
| ATAC-seq | 3 |
| **total** | **51** |

Entry 1 predicted all 51 on disk: 51 core files for each of seeds 0, 1 and 2, and 51 in the
arithmetic mean, under `/scratch/mforooz/t434/cores/base_mm_nd_trainval_blindavg/`. The ridge holds
51. The blend and the scores hold none, which is where the pass stopped.

**The 7 blind-role rows in the production tables are not a shortfall.** The eight table versions
under `fir:/project/def-maxwl/mforooz/ONION/tables/` record 7 experiments with the blind role, and
every one of their rows is a `*.testbed.*` ablation row (7 experiments, 12 arms each bar one). All
7 accessions appear in `targets.tsv`, so they are 7 of the 51 challenge experiments that were also
built as the processing testbed and marked blind so training never reads them. The other 44 have no
row in the production tables at all; they exist only in the blind tables on Nibi. The code says so
in its own docstring (`tools/t434/fusion.py:17`). The blind evaluation set is not under `/project`
either: it is `nibi:/scratch/mforooz/t399/blind/eval_tv_cap50M/evalset_blind.json`.

## 2. The two looks

| look | board | truth | processing |
|---|---|---|---|
| `blind2_moesm2` | EIC blind, MOESM2 | organizers' 2019 truth | recorded (PIPELINE_2019 constants) |
| `blind2_moesm4` | EIC blind, MOESM4 | organizers' renormalized truth | corrected, raw track (`moesm4_qn` false) |

Both looks score **one** entry, and both score **the same prediction pass**. The second truth is a
render-and-score stage on predictions that already exist. It is not a second prediction pass.

## 3. What is being scored

Recipe `cruxvault/results/t434/recipe/recipe_v2.json`, sha256
`ebd720fae7342c740f71b26ae45797b8f84a3f640d977495132c217461f3a81f`. Its `fits` map is empty, so no
step of the recipe is fitted on any rendering, and no step can read a scored experiment. The rule
that nothing is fitted on target data holds by construction of the file.

The entry, in the words that go into the registration:

> miniCANDI recipe v2 on the retrained train+val model, seeds 0, 1, 2, run copies whose checkpoint
> reads the blind leave-one-cell-out Average; arithmetic mean of the three seed cores in count
> space; run-type tag cap on the depth covariate (30 M tags for ChIP-seq that is not paired-end,
> 60 M for paired-end ChIP-seq, 50 M for DNase-seq and ATAC-seq); mean-matched late blend with the
> neighbour-cell ridge regression at model share 0.25; no shrinkage; no per-assay ceiling; mixed
> control; 51 targets.

Fill before registering, from the rebuild (placeholders, deliberately not invented here):

| item | value |
|---|---|
| retrained train+val run | `runs_t434/<RETRAINED TRAINVAL RUN>` |
| blind-Average run copies | `<RUN>_blindavg/seed{0,1,2}`, ckpt sha256 `<FILL 3>` |
| tables the model and the ridge read | `<CORRECTED TABLES BUILD>`, sha256 `<FILL>` |
| blind Average h5 | `<REBUILT AVERAGE>`, digest `<FILL>` |

## 4. Against which truth, and the claims

Truth: the organizers' own blind truth, both versions, through the frozen scorer at
`/scratch/mforooz/t399/entry/code`, on the frozen blind eval set and blind tables. Neither the
eval set, the blind tables nor the freeze file is rebuilt for this entry.

Measures, identical to entry 1 so the two are comparable:

> position of 26 under the organizers' ranking statistic (`tools/t399/board_stats.py`, scope
> `all_published`; `scored_only` also reported), mean combined rank, median gwcorr, median nMSE,
> median rank of mse1obs, median ranks of mse, mseprom, msegene, mseenh, mse1imp.

Reference: our earlier scored entry `t406_truthmatched`, 11 of 26 on MOESM2 and 9 of 26 on
MOESM4, scope `all_published`. Entry 1 is not a reference, because it has no score.

Claims:

- **Claim 1.** Recipe v2 on the retrained model places above 11 of 26 on MOESM2.
- **Claim 2.** Recipe v2 on the retrained model places at 9 of 26 or better on MOESM4.
- **Claim 3.** The 6 accessibility targets of the blind set improve against the earlier entry.
  This **is** a headline claim, read on the same statistic as every other target.

  The blind board applies no per-assay qualifying rule. `tools/t399/board_stats.py` calls the
  organizers' `global_ranks` (frozen scorer, `tools/onion_eval/eic_score.py:711`), which groups
  the rows by `(cell, assay)`, one group per experiment, ranks the entrants inside each group on
  the nine published measures, squashes each to `min(0.5, rank / (n + 1))` and takes the plain
  mean over **all** experiments. There is no assay macro, no assay grouping and no minimum track
  count anywhere in that path. So the 3 DNase-seq and the 3 ATAC-seq targets carry 6 of 51, about
  11.8 per cent, of the entry's score, on exactly the footing of every histone target.

  Caveat stated flatly: 6 targets is a small group, so the per-assay reading is reported with the
  per-target ranks and not as a board of its own.

  **Correction of record.** An earlier draft of this claim said accessibility was reported apart
  because the entry rule reaches 2 of 3 qualifying validation tracks. That rule is
  `IMP_MIN_VAL, IMP_MIN_CELLS, IMP_MIN_TRAIN = 3, 3, 5` at `tools/onion_eval/evalset.py:146`, used
  by `scorable_rows` to build **our own** eval set for the validation and the
  imputation-correction-calibration boards. The blind scoring chain never imports `evalset`:
  `score_entry.py` imports `onion_eval.eic_score` alone, and a grep for `evalset`, `scorable_rows`
  and `IMP_MIN` across the frozen blind scorer returns nothing. The limitation is real and it
  belongs on the validation board. It does not apply here.

Reading rule: one score of this entry on each board, never rescored with changed settings,
reported either way. Any later change of recipe is a dated amendment and a new look. Anything read
off the result that is not one of the measures above is post-hoc and is labelled post-hoc.

Fork 4 skip rule, carried forward and read over the MOESM4 arm this entry scores: the raw track at
corrected processing. If this entry places worse than 9 of 26 on MOESM4, MOESM4 is reported and no
longer optimized; at 9 of 26 or better it is pursued.

## 5. The commands the PI runs (not run here)

```bash
P=/Users/mforooz/miniforge3/envs/candii/bin/python; export PYTHONPATH=$PWD/src:$PWD
R=cruxvault/results/t434/recipe/recipe_v2.json
ENTRY="<the paragraph of section 3, with the placeholders filled>"
MEAS="<the measures of section 4>"
$P -m tools.t434.prereg register --look blind2_moesm2 --board "eic.challenge moesm2 (MOESM2, 2019 truth)" \
  --entry "$ENTRY; processing recorded (PIPELINE_2019 constants)" --recipe $R \
  --reference "our earlier entry t406_truthmatched_moesm2: 11 of 26 (all_published)" \
  --rule "One score of this entry, never rescored with changed settings; reported either way. Measures: $MEAS. Better than the reference means a position above 11 of 26."
$P -m tools.t434.prereg register --look blind2_moesm4 --board "eic.challenge moesm4 (MOESM4, normalized truth)" \
  --entry "$ENTRY; processing corrected, raw track, no quantile normalization (moesm4_qn false)" --recipe $R \
  --reference "our earlier entry t406_truthmatched_moesm4: 9 of 26 (all_published)" \
  --rule "One score of this entry, never rescored with changed settings; reported either way. Measures: $MEAS. Fork 4 skip rule read over the MOESM4 arm this entry scores: the raw track at corrected processing. If this entry places worse than 9 of 26 on MOESM4, MOESM4 is reported and no longer optimized; at 9 of 26 or better it is pursued."
git push origin HEAD:exp/t434-final-recipe
```

Then `prereg gate --look blind2_moesm2` and `--look blind2_moesm4`, commit and push `LOOKS.tsv`,
then `submit_blind.sh blind2 stamp`.

Looks spent before these two: 32.
