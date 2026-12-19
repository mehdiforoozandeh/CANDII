# miniCANDI: architecture deck and the five tests in progress

This folder is the single entry point for the miniCANDI architecture and for the tests that run
before the recipe is final. It was set up on 2026-12-19 at the PI's request.

The folder holds **copies**. Each copy has one source of truth, named below. The script `sync.sh`
(run from the worktree root, no arguments) refreshes every copy. `SNAPSHOT_TIME.txt` gives the time
of the last refresh, and each test folder has a `SNAPSHOT_COMMIT.txt` with the commit it was copied
from. Do not edit a copy; edit the source and run `sync.sh`.

## 1. The architecture deck

- Open `architecture_deck/index.html` in a browser. It is one self-contained file: 26 slides, three
  levels of detail, five animations, from the inputs to the four leaderboards.
- It describes the **candidate recipe**, that is, the recipe that is about to be finalized and whose
  challenge results go into the paper. The older registered recipe appears on one slide only.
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

| test | folder | question | status on 2026-12-19 | source branch |
|---|---|---|---|---|
| Hyperparameter search | `hyperparameter_search/` | Do other settings of the same architecture (width, depth, learning rate, and so on) score better? | Round 2 interim: the unchanged model trained twice as long (0.529) equals the best tuned short trial (0.530), so the tuned gains look like faster learning only. The deciding run (tuned settings at twice the length) is being completed. Full runs not started. | `exp/t434-lead-hpo` |
| Sequence encoder redesign | `sequence_encoder_redesign/` | Does a staged encoder at base resolution with max pooling, after the design of Borzoi and AlphaGenome, use the DNA input better than one convolution and an average? | FINISHED 2026-12-19. No gain: correlation -0.002 on 43 experiments (seed noise 0.005); no mark group gains. No recipe change. Squared-error rows are provisional until an open check of a common peak-height shift in this week's retrains reports. | `exp/t434-lead-dna-encoder` |
| Cross-cell statistics as inputs | `cross_cell_statistics_inputs/` | Does a second statistic across cell types (standard deviation, or median and interquartile range) add value, and can it replace the ridge regression blend? | FINISHED 2026-12-19. No value: correlation -0.005 (mean + standard deviation) and -0.008 (median + interquartile range) on 43 experiments, seed noise 0.003. They do not replace the ridge regression: the blend adds the same +0.04 on top of either variant. No recipe change. | `exp/t434-lead-xcell-stats` |
| Paired-end fold | `paired_end_fold/` | Is the mean-matched blend safe on paired-end targets, as on the blind boards? | FINISHED 2026-12-19 (a no-training follow-up check runs). Both blends raise correlation on the 9 histone libraries (+0.04 to +0.05) and on the 2 ATAC-seq libraries (+0.08). On the 3 paired-end histone libraries the mean-matched blend has worse heights than the plain blend, so its height advantage on paired-end targets is not supported. | `exp/t434-lead-pe-fold` |
| Coarse-scale loss | `coarse_scale_loss/` | Does a loss term at 200 bp, 1 kb and 5 kb improve the broad and repressive marks? | FINISHED 2026-12-19. Board score unchanged (0.279 against 0.280). Broad active marks gain about 0.02 in correlation; repressive marks do not move; sharp marks lose height (squared error +34%). No recipe change. | `exp/t434-lead-coarse-loss` |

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
