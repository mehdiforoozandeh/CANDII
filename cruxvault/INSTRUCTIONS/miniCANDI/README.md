# miniCANDI: architecture deck and the five tests ordered before the recipe closed

This folder is the single entry point for the miniCANDI architecture and for the tests that ran
before the recipe was closed. It was set up on 2026-12-19 at the PI's request.

**The recipe is final as of 2026-12-19, and it is in the code.** Three-seed arithmetic mean; a
run-type tag cap of 30 million tags for ChIP-seq, 60 million for paired-end ChIP-seq and 50 million
for accessibility; a mean-matched blend with the neighbour-cell ridge regression at model share
0.25, with the regressions refitted without the defective paired-end H3K4me3 library; and no
shrinkage step. It lives in `cruxvault/results/t434/recipe/recipe_v2.json`, a new file beside the
frozen version 1, which could not be edited because the blind registration names it by the hash of
its contents. Version 2 is **not** registered. Its list of fitted steps is empty, so the recipe
fits nothing and reads no scored rendering: the rule that no step is fitted on target data holds by
construction. The deck states all of this and gives the argument for dropping the shrinkage step.
The deck's build script checks thirteen of these facts against the code and the recipe file, and
refuses to build if any one of them disagrees.

**The largest open item is not in the recipe.** The data tables silently dropped most of the
accessibility data: of 38 accessibility training experiments only 20 had a primary processed view,
and of 3 validation experiments only 1. Fourteen of the 18 missing training experiments have been
recovered from disk, taking the training pool from 20 to 34. A retrain on the fixed tables is
approved and pending, so every accessibility number measured so far is superseded by it. The
recovery does **not** make accessibility a headline assay: the entry rule needs 3 validation tracks
with pseudoreplicate halves from 3 distinct cells, and the enzymatic accessibility assay reaches 2.
Accessibility stays reported apart unless one further experiment is built.

The folder holds **copies**. Each copy has one source of truth, named below. The script `sync.sh`
(run from the worktree root, no arguments) refreshes every copy. `SNAPSHOT_TIME.txt` gives the time
of the last refresh, and each test folder has a `SNAPSHOT_COMMIT.txt` with the commit it was copied
from. Do not edit a copy; edit the source and run `sync.sh`.

## 1. The architecture deck

- Open `architecture_deck/index.html` in a browser. It is one self-contained file: 30 slides, three
  levels of detail, five animations, from the inputs to the four leaderboards.
- It describes the **final recipe**, whose challenge results go into the paper. The older frozen
  recipe appears on one slide only. The recipe is final but not yet registered, and three choices
  around it are open: whether to build the accessibility experiment that was never built, whether
  the genome-wide board runs in one pass or staged, and what to do if accessibility stays one
  validation track short.
- Four slides were added on 2026-12-19: why the shrinkage step was dropped, the accessibility data
  bug, how to read any squared error now that peak height is known to move between training runs,
  and the verdicts of the five tests below.
- `architecture_deck/SOURCES.md` names the file behind every number on a slide.
  `architecture_deck/arch.json` holds the tensor shapes and parameter counts from one real forward
  pass of the model.
- Source of truth: `cruxvault/presentations/t434-minicandi-architecture/` on the branch
  `exp/t434-final-recipe` (the deck's build script and its number check live there).
- Standing rule of the PI: this is the main architecture deck. It is updated with every change of
  the recipe, and it is the reference for the Methods section of the paper.

## 2. The five tests

Each test has its own folder here, with its report (`RESULT.md`, where it exists), its decision log
(`DECISIONS.md`), its job ledger (`JOBS.tsv`), its scripts and its tables. Each test wrote its pass
rule before it read a score. Status below is of 2026-12-19; the reports are the current record.
Four of the five are finished and none of them changed the recipe.

One reading rule applies to every squared-error number in these folders. Three retrains of the
unchanged model have peaks 26 to 36 per cent taller than the stored first seed, and the height
moves by 26 to 47 per cent while the held-out loss stays between 1.249 and 1.252. A squared error
from one training run is therefore read height-matched, or with its best slope beside it, never
bare. Correlation verdicts are unaffected. A control retrain of the unchanged model is running to
separate run-to-run variation from an effect of an arm; its result is not in yet.

| test | folder | question | status on 2026-12-19 | source branch |
|---|---|---|---|---|
| Hyperparameter search | `hyperparameter_search/` | Do other settings of the same architecture (width, depth, learning rate, and so on) score better? | IN PROGRESS. Round 2 complete: one setting (1.4M parameters with a higher learning rate) is +0.0145 over the unchanged model at 5,000 steps, 2.7 seed deviations, and the gain shrank by a third as the run lengthened. One full-length run of that setting is the deciding test; no finalist is chosen. | `exp/t434-lead-hpo` |
| Sequence encoder redesign | `sequence_encoder_redesign/` | Does a staged encoder at base resolution with max pooling, after the design of Borzoi and AlphaGenome, use the DNA input better than one convolution and an average? | FINISHED 2026-12-19. No gain: correlation -0.0022 on 43 experiments (seed noise 0.0052); no mark group gains. No recipe change. Its squared-error rows stay provisional: peak height is now known to move between training runs. | `exp/t434-lead-dna-encoder` |
| Cross-cell statistics as inputs | `cross_cell_statistics_inputs/` | Does a second statistic across cell types (standard deviation, or median and interquartile range) add value, and can it replace the ridge regression blend? | FINISHED 2026-12-19. No value: correlation -0.0045 (mean + standard deviation, seed noise 0.0027) and -0.0082 (median + interquartile range) on 43 experiments. They do not replace the ridge regression: either variant alone sits 0.039 to 0.043 below the unchanged model with the blend, and the blend adds +0.035 to +0.044 on top of either variant. No recipe change. | `exp/t434-lead-xcell-stats` |
| Paired-end fold | `paired_end_fold/` | Is the mean-matched blend safe on paired-end targets, as on the blind boards? | FINISHED 2026-12-19. Both blends raise correlation over the 9 left-out histone libraries: the plain blend by +0.042 and the mean-matched blend by +0.049, standard error 0.018. On the 3 paired-end histone libraries the mean-matched blend has worse heights than the plain blend, so its height advantage on paired-end targets is not supported. The PI chose the mean-matched form anyway, on the board result and the blind-target evidence. | `exp/t434-lead-pe-fold` |
| Coarse-scale loss | `coarse_scale_loss/` | Does a loss term at 200 bp, 1 kb and 5 kb improve the broad and repressive marks? | FINISHED 2026-12-19. Board score unchanged (0.279 against 0.280). Broad active marks gain +0.022 in correlation as trained, in that lead's own tables, and +0.008 when peak heights are matched, which is the height-shift lead's reading. Repressive marks do not move; sharp marks lose height. No recipe change. | `exp/t434-lead-coarse-loss` |

### Notes on each test

**Hyperparameter search.** By PI ruling of 2026-12-19 the search runs on a Sonnet agent with no
external model; the files in `hyperparameter_search/agent_kit/` were written for Gemini agents and
are unused. A
script with fixed rules (`gate.py`) checks each request against the list of settings that a trial
may change (`space.json`), names the job, enforces the budget of 500 CPU-h, and returns the score
tables. `GATE_TEST.tsv` is the record of the gate's own test with bad requests. The winner is
selected on the validation experiments by the PI's choice, so its validation score is optimistic,
and the report will say so. The search does not change the sequence encoder or the cross-cell
inputs.

**Sequence encoder redesign.** One variant, one seed, limit 180 CPU-h. The report holds a table of
design choices with a source for each (Borzoi, AlphaGenome, the miniature; AlphaGenome wins a
conflict). Section 2 of the report records earlier evidence: in an ablation round in November, the
model without the DNA input scored inside the seed range of the model with it.

**Cross-cell statistics as inputs.** Two variants, one seed each, limit 230 CPU-h, scored on chr8
and chr21. Each new statistic leaves out the target cell type exactly as the existing average
does. A second comparison answers the PI's question on the ridge regression: the new model alone
against the baseline model with the blend, and the new model with the blend against the new model
alone.

**Paired-end fold.** One fold model, one seed, limit 140 CPU-h. Of the 17 training libraries that
are not single-end, 11 can be scored: 3 are the only library of their cell type (both DNase-seq
libraries are in this group, so the test gives no DNase-seq result), 2 ATAC-seq libraries must stay
in training so that the model has an ATAC-seq output, and 1 is the defective library.

**Coarse-scale loss.** One retrain with the corrected term, limit 225 CPU-h (fully reserved). The
report's section 9 is the interim reading on chr21; the verdict follows from the three pilot
chromosomes under the pre-written rule.

## 3. Where the rest of the record is

- Decisions of the whole run: `cruxvault/INSTRUCTIONS/t434_final_recipe/run_state/longrun/DECISIONS.md`
  and `LOG.md` on `exp/t434-final-recipe`.
- Results of the finished tests (blend fix, diagnosis, zero-shot baseline, embedding probe, and
  others): `cruxvault/results/t434/leads/<name>/` on the branch `exp/t434-lead-<name>`.
- Rules common to all tests: `cruxvault/results/t434/leads/COMMON.md`.
