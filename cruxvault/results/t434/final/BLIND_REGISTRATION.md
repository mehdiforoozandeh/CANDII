# Final blind entry: registration text (status: DRAFT, not registered)

Written 2026-12-21 by the scoring-chain agent. Nothing here is minted. No row of
`../prereg/LOOKS.tsv` and no section of `../prereg/PREREG.md` exists for these two looks.
Registering a look is the PI's action. The commands of section 5 are for the PI to run.
`slurm/t434/submit_finalblind.sh` refuses every blind step until both looks are registered and
the registration commit is on `origin/exp/t434-final-recipe`.

This file replaces the placeholders of `../blind2/REGISTRATION_DRAFT.md` with the values of the
final training (decision D271). It keeps the look ids of that draft, `blind2_moesm2` and
`blind2_moesm4`, because `../blind2/order.py`, `../blind2/blind_job.sh` and the job ledger
`../blind2/JOBS.tsv` already name them, and no row of the ledger of looks uses them yet.

## 1. The ledger so far

`../prereg/LOOKS.tsv` holds 32 rows. `python -m tools.t434.prereg count` prints 32.

| looks | entry | status |
|---|---|---|
| 30 looks of 15 entries (`t390_*`, `t399_*`, `t404_*`, `t406_*`) | scored before the registry existed | `reported`, `prereg_commit` `legacy` |
| `blind1_moesm2`, `blind1_moesm4` | recipe v1 on `base_mm_nd_trainval`, registered 2026-12-15 | `submitted`, no score. The entry stopped at the blend. The rows stay and are spent (PI, 2026-12-20). |

The two looks of this file will be looks 33 and 34.

## 2. The two looks

| look | board | truth | processing | reference (scope `all_published`) |
|---|---|---|---|---|
| `blind2_moesm2` | EIC blind, MOESM2 | the organizers' 2019 truth | recorded (PIPELINE_2019 constants) | `t406_truthmatched_moesm2`: 11 of 26 |
| `blind2_moesm4` | EIC blind, MOESM4 | the organizers' normalized truth | corrected, raw track (`moesm4_qn` false) | `t406_truthmatched_moesm4`: 9 of 26 |

Both looks score one entry and one prediction pass. The second truth is a second render and
score of predictions that already exist.

## 3. The entry

Recipe `cruxvault/results/t434/recipe/recipe_v2.json`, sha256
`ebd720fae7342c740f71b26ae45797b8f84a3f640d977495132c217461f3a81f`. Its `fits` map is empty, so
no step of the recipe is fitted on a rendering, and no step reads a scored experiment (D97).

| item | value | source |
|---|---|---|
| model | train+val runs `final_mm_nd_trainval`, seeds 0, 1, 2 | Fir `/scratch/mforooz/t434/final/runs/final_mm_nd_trainval/seed{0,1,2}`, Fir jobs 12307571, 12307614, 12307669 (`JOBS.tsv`) |
| training tables | `eic_v1_7_acc34of34`, 2,816 rows | Fir `/scratch/mforooz/t434_rebuild_v2/tables/eic_v1_7_acc34of34`; `measurements.tsv` sha256 `ed7258e8248030ad8c4700380d60cee67e2135bd3673022c8e5ab78686bbeec7`; tables hash `00b1d61e53d75f2a874d32907cffdfdcc5cdf0aa5e318157d265b10d2a4f7f60` |
| training config | `tools/minicandi/configs/t434/final_mm_nd_trainval.json` | the branch |
| blind run copies | `final_mm_nd_trainval_blindavg/seed{0,1,2}`: the same checkpoints, with the Average replaced by the blind leave-one-cell-out Average | Nibi `/project/def-maxwl/mforooz/ONION/runs_t434/final_mm_nd_trainval_blindavg`; built by `submit_finalblind.sh run` |
| checkpoint sha256, 3 values | FILL after training ends: `hpc run fir 'sha256sum /scratch/mforooz/t434/final/runs/final_mm_nd_trainval/seed*/ckpt.pt'` | not known on 2026-12-21: the trainings were pending |
| blind Average | `eic_v1_7_acc34of34_nd_trainval_blind_average.h5` | Fir `/scratch/mforooz/t434/aux`; built by Fir job `t434_b2_avg_blind` (`submit_finalblind.sh run`); digest FILL from its `.digest.json` |
| ridge inputs | training rows of `eic_v1_7_acc34of34` and its training Average `eic_v1_7_acc34of34_average.h5`; no blind row | Fir job `t434_b2_ridge` (`submit_finalblind.sh run`) |
| blind tables | NEW: `tables/eic_v1_7_acc34of34_blind_t434_cap50M`, tables hash `65c3dc36cbc2e931226f5b2dc304f84028a26f2c106dd51ee871a3dbc673992e`. Training and validation rows from `eic_v1_7_acc34of34`; the 552 blind rows verbatim from `eic_v1_3_blind_t399_cap50M` | Nibi `/scratch/mforooz/t399/blind`; built 2026-12-22 after the PI's approval (`BLIND_TABLES_CHECK.md` sections 6 to 9) |
| blind evaluation set | NEW: `eval_tv_cap50M_v17/evalset_blind.json`, sha256 `d7dc4355053d6a490c9b92798ba5f43e7bab6d62c8174f3afa8ac6add9d2f359`. The same 51 targets, regions and pairs as `eval_tv_cap50M/evalset_blind.json` (sha256 `4bdbb936...`); only the tables fields differ | Nibi, same root |
| freeze file | NEW: `eval_tv_cap50M_v17/FREEZE.md`. It holds a header only and names no run, so the blind predictor still refuses every run | Nibi, same root. The old tables, evaluation set, freeze file and pass ledger are untouched. |
| earlier blind entries | predicted on the old tables. They are not re-predicted. A comparison with them mixes the model change with the input change (vocabulary one position off for two pipeline covariates; other counts for 91 input rows) | `BLIND_TABLES_CHECK.md` |
| targets | 51, `../blind2/targets.tsv` (first row C05M17) | `cruxvault/results/t406/blindtruth/truth_depth.tsv` |

The entry, in the words that go into the registration:

> miniCANDI recipe v2 on the final train+val model final_mm_nd_trainval (complete EIC dataset,
> tables eic_v1_7_acc34of34), seeds 0, 1, 2, run copies whose checkpoint reads the blind
> leave-one-cell-out Average; arithmetic mean of the three seed cores in count space; run-type tag
> cap on the depth covariate (30 M tags for ChIP-seq that is not paired-end, 60 M for paired-end
> ChIP-seq, 50 M for DNase-seq and ATAC-seq); mean-matched late blend with the neighbour-cell ridge
> regression at model share 0.25; no shrinkage; no per-assay ceiling; mixed control; 51 targets.

## 4. Truth, measures, claims and the reading rule

These are the text of `../blind2/REGISTRATION_DRAFT.md` section 4, unchanged. The summary:

- Truth: the organizers' blind truth, both versions, through the frozen scorer at Nibi
  `/scratch/mforooz/t399/entry/code`.
- Measures: position of 26 under the organizers' ranking statistic (`tools/t399/board_stats.py`,
  scope `all_published`; `scored_only` also reported), mean combined rank, median gwcorr, median
  nMSE, median rank of mse1obs, median ranks of mse, mseprom, msegene, mseenh, mse1imp.
- Claim 1: the entry places above 11 of 26 on MOESM2.
- Claim 2: the entry places at 9 of 26 or better on MOESM4.
- Claim 3: the 6 accessibility targets improve against the earlier entry, read on the same
  statistic as every other target.
- Reading rule: one score of this entry on each board, never rescored with changed settings,
  reported either way. A later change of recipe is a dated amendment and a new look.
- Fork 4 skip rule: if the entry places worse than 9 of 26 on MOESM4, MOESM4 is reported and no
  longer optimized.

The PI decides the claims. This file does not change them.

## 5. What the PI does, in one sitting

(i) Register the two looks. Each command appends one dated section to `PREREG.md`, appends one
row with status `registered` to `LOOKS.tsv`, and commits both files.

```bash
P=/Users/mforooz/miniforge3/envs/candii/bin/python; export PYTHONPATH=$PWD/src:$PWD
R=cruxvault/results/t434/recipe/recipe_v2.json
ENTRY="miniCANDI recipe v2 on the final train+val model final_mm_nd_trainval (complete EIC dataset, tables eic_v1_7_acc34of34), seeds 0-2 (blind-Average run copies), arithmetic core mean in count space, run-type tag cap (30 M ChIP-seq not paired-end, 60 M paired-end ChIP-seq, 50 M DNase-seq and ATAC-seq), mean-matched late blend with the neighbour-cell ridge at model share 0.25, no shrinkage, no ceiling, mixed control, 51 targets"
MEAS="position of 26 under the organizers' ranking statistic (tools/t399/board_stats.py, scope all_published; scored_only also reported), mean combined rank, median gwcorr, median nMSE, median rank of mse1obs, median ranks of mse, mseprom, msegene, mseenh, mse1imp"
$P -m tools.t434.prereg register --look blind2_moesm2 --board "eic.challenge moesm2 (MOESM2, 2019 truth)" \
  --entry "$ENTRY; processing recorded (PIPELINE_2019 constants)" --recipe $R \
  --reference "our earlier entry t406_truthmatched_moesm2: 11 of 26 (all_published)" \
  --rule "One score of this entry, never rescored with changed settings; reported either way. Measures: $MEAS. Better than the reference means a position above 11 of 26."
$P -m tools.t434.prereg register --look blind2_moesm4 --board "eic.challenge moesm4 (MOESM4, normalized truth)" \
  --entry "$ENTRY; processing corrected, raw track, no quantile normalization (moesm4_qn false)" --recipe $R \
  --reference "our earlier entry t406_truthmatched_moesm4: 9 of 26 (all_published)" \
  --rule "One score of this entry, never rescored with changed settings; reported either way. Measures: $MEAS. Fork 4 skip rule read over the MOESM4 arm this entry scores: the raw track at corrected processing. If this entry places worse than 9 of 26 on MOESM4, MOESM4 is reported and no longer optimized; at 9 of 26 or better it is pursued."
git push origin HEAD:exp/t434-final-recipe
$P cruxvault/results/t434/blind2/order.py check     # must print two `ok` lines
```

(ii) Add the three run copies to the freeze file on Nibi,
`/scratch/mforooz/t399/blind/eval_tv_cap50M_v17/FREEZE.md` (the new freeze file; an agent wrote its
header, which names no run; no agent appends a run). The blind
predictor refuses a run that the file does not name. Text to append:

```
## Added <date>: t434 final blind entry (recipe v2, looks blind2_moesm2 and blind2_moesm4)

Recipe v2 (cruxvault/results/t434/recipe/recipe_v2.json, sha256 ebd720fa...) with the final
train+val model. One blind prediction pass per seed; every choice was made on validation only.

Frozen runs (may read blind data from this eval set):
- /project/def-maxwl/mforooz/ONION/runs_t434/final_mm_nd_trainval_blindavg/seed0
- /project/def-maxwl/mforooz/ONION/runs_t434/final_mm_nd_trainval_blindavg/seed1
- /project/def-maxwl/mforooz/ONION/runs_t434/final_mm_nd_trainval_blindavg/seed2
```

The run copies do not exist when the PI writes this, so the text carries no checkpoint hash. The
job that builds each copy writes the hash to `SOURCE.md` in the run folder, and
`submit_finalblind.sh` prints the three hashes once they exist.

(iii) Then, with no further stop on a person:

```bash
bash slurm/t434/submit_finalblind.sh run      # repeat until it prints `blind2: done`
```

Each pass does the steps that are due and exits. `PENDING` means a job or a Globus transfer is
running. One pass opens the two gates and writes `gate_open_utc` into `LOOKS.tsv`; that file must
then be committed and pushed on the working branch before the next pass. The main session can do
that commit. The Globus transfers (blind Average, ridge output) run from the Globus CLI on Fir. If
the PI's Globus session on Fir has expired, the pass prints `WAITING` and the PI runs
`globus login` on Fir.

## 6. Open items the PI must know before registering

1. **The blind tables: RESOLVED 2026-12-22.** The PI approved the rebuild. The new blind tables,
   the new evaluation set and the new freeze file exist on Nibi (section 3), and
   `submit_finalblind.sh` reads them. The 32 looks spent so far stay counted; the pass ledger of the
   new folder starts empty. The registration text of section 5 should name the new tables and the
   new evaluation set: add ", blind tables eic_v1_7_acc34of34_blind_t434_cap50M (65c3dc36), blind
   evaluation set d7dc4355" to `ENTRY`.
2. **The class-average control** was rebuilt on the new tables (decision D281,
   `/scratch/mforooz/t434/final/avg_control_v17.h5`). Both the validation board and this entry
   read it; the chain moves it to Nibi with Globus.
3. **The blind Average drop list.** The blind Average build drops 11 measurement ids. The list was
   derived for tables `eic_v1_3` (`slurm/t434/submit_final.sh`, `DROP`). The chain runs the blind
   role check of the built Average on Nibi and stops if a summed row is not allowed, so a stale
   list stops the chain; it cannot reach a score.
4. **Compute.** One clean pass reserves about 4,200 CPU-h (prediction 3,366 at 3 CPUs and 7:20 a
   task, ridge 612, render and score 306, the rest under 150). The measured cost of the same
   pass for entry 1 was about 2,100 CPU-h.
