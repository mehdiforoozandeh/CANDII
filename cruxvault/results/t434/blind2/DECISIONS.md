# blind2 decisions (recipe v2 blind entry), 2026-12-20

All agent decisions unless marked. Nothing here was submitted, committed or registered.

| # | decision | options rejected | why | date |
|---|---|---|---|---|
| 1 | A new folder `blind2/` with its own `JOBS.tsv`, and the looks `blind2_moesm2`, `blind2_moesm4`. | Reusing the `blind1` folder and look ids. | A look is scored once. Entry 1's looks are spent and disclosed as abandoned; reusing them would hide a look. A fresh ledger also means no job name repeats one already recorded. | 2026-12-20 |
| 2 | `submit_blind.sh` derives the looks and the job-name infix from the folder argument (`blind<N>` gives `blind<N>_moesm{2,4}` and `t434_b<N>_`), instead of the names being edited in place. | Editing the hardcoded `blind1` names. | Editing in place would break entry 1's reproducibility. The derivation gives entry 1 byte-identical behaviour, checked with a dry run. | 2026-12-20 |
| 3 | The blend weight is read from the recipe the folder's `order.py` pins, and passed to the blend job as `WEIGHT`. | Leaving the default. | **A real trap was found.** `slurm/t434/fusion_job.sh:58` falls back to `WEIGHT=${WEIGHT:-0.625}`, the recipe v1 model share, and the blend mode passed no `WEIGHT`. A v2 pass would have blended at 0.625 instead of the recipe's 0.25 and nothing would have said so. Checked after the change: blind1 resolves 0.625 from recipe v1, blind2 resolves 0.25 from recipe v2. | 2026-12-20 |
| 4 | Chain blend, render-and-score and collect with `--dependency=afterok` on the previous stage, through an `after()` helper that yields nothing when the previous job is not in the ledger. | A person stepping the stages, or a hard dependency that blocks a retry. | The PI's standing rule is that nothing waits on a human between stages. The soft form lets a retry or a resumed run submit on its own. | 2026-12-20 |
| 5 | The run name, kit id and Average file are named variables at the top of `runall.sh` with FILL comments, defaulting to `base_mm_nd_trainval_r2`. | Hardcoding entry 1's run name. | The retrained run does not exist yet. A distinct run name also keeps every core job name clear of entry 1's. | 2026-12-20 |
| 6 | Projection stop threshold set to 2,600 CPU-h. | Keeping 2,202; setting it at the 4,198 cap. | The threshold is read against the projection, which uses the measured probe cost and came to about 2,100 for entry 1, not against the reservation. 2,600 leaves one retry wave and still stops a runaway. Raise only on a PI ruling. | 2026-12-20 |
| 7 | Claim 3 rewritten: accessibility **is** a headline claim on the blind board. | Carrying the validation-board limitation across. | Established from the scoring code. `global_ranks` (frozen scorer, `tools/onion_eval/eic_score.py:711`) groups by `(cell, assay)` and takes a plain mean over all experiments, with no assay macro and no minimum track count. The `IMP_MIN_VAL = 3` rule is in `tools/onion_eval/evalset.py:146` and the blind chain never imports `evalset`. | 2026-12-20 |
| 8 | PI, relayed: entry 1's two look rows stay, are spent, and get a `result_path` note saying it was abandoned before any score existed. | Deleting the rows. | A disclosed abandoned look costs nothing; a vanished one costs the protocol. | 2026-12-20 |
| 9 | PI, relayed: the pass writes to Nibi `/scratch`. The displayed 1,024 GiB quota is stale; the real soft quota is 20 TB and usage is 5,791 GiB. Never delete to make room; a quota failure stops the run and is reported. Entry 1's 266 G of void output stays. | Writing elsewhere. | The earlier restriction rested on the stale figure. | 2026-12-20 |

## Four traps of one family, found 2026-12-20. Read this before adding a board or a check.

Each of these looks like coverage and is not. Each was found by accident, not by a check.

**STANDING RULE that follows from them: no guard stays red.** Either it is fixed, or the thing it
protects is retired deliberately and on the record. A guard that is red for reasons nobody intends
is not a guard; it is a habit of ignoring a red light, and the next person inherits the habit
rather than the check. **A red guard with four known-and-tolerated causes cannot report a fifth.**

1. **A number of our own construction quoted while the comparable one sat on disk.** See the next
   section. The organizers' all-45 statistic had been computed on every validation board run since
   the board existed, in `board_validation.tsv`, and the board files were never pulled off Fir.
2. **A written-but-never-run analysis.** `cruxvault/results/t434/valboard/valboard.py` implements
   the matched-pair comparison, the per-experiment paired bootstrap (10,000 resamples), the fill
   labelling and the leaderboard row. It had **never been run**. The paired bootstrap that resolved
   the apparent regression on 2026-12-20 was rerun by hand; the code that does it already existed.
   A script that exists is not a result.
3. **A tripwire red for a stale reason.** `tests/test_minicandi_recipe_keys.py` pins
   `BASE_SHA = "0e9abfc"`, "the tree before chunk S1", and compares `tools/minicandi/train.py`
   against it. Eight commits have landed on that file since (218 lines added: strand channels, the
   defective-row list, `read_start_store`, held-out window exclusion, and others), so the test has
   been failing for a stale reason. While it is red it cannot tell you about a real change, and a
   retrain was in flight against that code.

   **Rule when bumping such a pin: run the numerical check first and bump only if it is green.**
   Bumping a red tripwire hides whatever it would have caught, and nobody ever finds out.

   **RESOLVED 2026-12-20, and the pin was NOT bumped.** Two checks were run.

   - `tools/golden.py check` against a reference saved from `origin/main` (e8a86097): **0 ULP**,
     `params=2,353,634`, `sd=472362cea987`. The branch is bit-identical to main.
   - The failing assertion was then read rather than assumed. It was line 52, the run.json
     comparison, and the whole difference was **one new key, `dropped_defective: []`** — empty
     provenance from the defective-row list (commit a7177f36). All 17 other items were identical.
     The assertion short-circuits, so **the weight comparison had never run since that key landed**.

   The fix was to strip that one metadata key, not to move `BASE_SHA`. With it stripped the full
   test passes, **weights included**: today's `train.py` trains bit-identical weights to the tree
   at `0e9abfc` on the synthetic tables. The eight commits changed no training numerics.

   So the tripwire was **blinded by a cosmetic key, not made obsolete**. Bumping `BASE_SHA` would
   have retired a valid weight comparison to silence a metadata diff, and would have removed the
   guard that just proved the retrain's code trains the same weights as the base. Generalise: when
   a bit-exactness test fails, read which assertion failed before touching the pin. A pin is the
   last thing to change, not the first.

4. **A guard red for four unrelated reasons.** `tests/test_results_folders.py`, which enforces the
   results-folder contract, fails four tests. Verified against a pristine worktree at HEAD
   (c4e1ba42): the same four fail there, naming `t371/compare/_x` (tracked but missing on disk),
   `t407/` (tracked without a manifest), `t412_libvar` (a manifest git row pointing outside its
   folder) and a finding citing the untracked `t370/control/control_read.md`. None is recent and
   none is intended. While it is red it cannot report that a newly converted folder broke the
   contract, which is precisely what it exists to do. Task opened to clear it **before** anything
   is converted.

### The family caught in the act, 2026-12-20

Worth recording because a lesson is only useful if it can be shown being avoided, not only
diagnosed. Asked to put `valboard/board/` under the folder contract, I began writing the rerun
script and the manifest by hand — and then found that `valboard/runall.sh` already pulls every one
of those artefacts, runs `valboard.py` and writes the manifest, skip-if-exists. That is trap 2
catching the same person who had just written trap 2 down, about an hour later.

The correction was to stop, complete the artefacts the existing script expects, and regenerate the
manifest with **the script's own generator** rather than a hand-rolled one, so a rerun is a no-op.
**Before building any piece of a contract or a check, look for the script that already does it.**
In this folder the answer was yes twice in one day.

## Lesson for the next person who adds a board

**The comparable number was already on disk and nobody read it.**

`score_entry.collect_validation` (frozen scorer, line 362) has been computing the organizers' own
statistic over all 45 validation experiments on every validation board run since the board
existed. It calls `E.global_ranks(allrows, VAL_MEASURES)` across the full MOESM6 field, counts an
unscored experiment as 0.5 (the worst) under the organizers' rule, and writes a
`leaderboard_position` row into `board_validation.tsv`. No assay threshold, no macro.

Meanwhile we quoted a macro of our own construction over 9 qualifying assays of 36, and the two
numbers disagreed: the macro said rank 1, the organizers' statistic said 2 of 11, **on the same
predictions**. The macro is the thing that needs explaining, not the organizers' number. The
macro drops 26 assays and every drop is for thinness, so the drops flatter us against entrants
who were scored on everything.

The board files were never even pulled off Fir: `valboard/` on the laptop has no `board/` folder
and `valboard.py`, which exists to read them, had never run.

**Rule to carry forward: when a board has a published field, compute and read the field's own
statistic first, and treat any internal summary as secondary until it is reconciled with it.**

## The apparent validation regression, resolved 2026-12-20 (no cluster time)

Recipe v1 scored 2 of 11 (score_mean 0.273889) and our earlier t390 entry scored 1 of 11
(0.255185) on the organizers' all-45 statistic. Three candidate causes were separated using
artefacts that already existed.

1. **The two filled tracks: ruled out.** `C34M02` and `C50M02` carry **byte-identical** rows in
   both entries (11 rows each, every value equal). `valboard.py` built the earlier entry's board
   with this board's own Average fills for exactly this reason. The gap lives entirely in the 43
   tracks that are our model.
2. **A model regression: not supported.** Paired over the 43 own tracks, recipe v1 is worse on 18,
   better on 17 and tied on 8. Mean combined rank 3.479 against 3.293, a difference of **+0.186
   rank places**, median difference exactly 0.00, with a 95 per cent bootstrap CI over experiments
   (10,000 resamples) of **[-0.653, +1.030]**. The interval contains zero.
3. **The depth cap: this is the difference that matters.** The earlier entry carries a 20 M ChIP
   depth cap; recipe v1 carries no tag cap at all. t390's own board set measured the cap on the
   same model and the same seed (`cruxvault/results/t390/val_boards_final45/BOARDS.md`):

   | board | position | mean combined rank | median nMSE |
   |---|---|---|---|
   | raw, no cap | 2 of 11 | 4.31 | 0.970 |
   | 20 M ChIP depth cap | 1 of 11 | 3.22 | 0.827 |
   | mean of final and base counts, then the cap | 1 of 11 | 3.20 | 0.795 |

   The cap alone moves the mean combined rank by **-1.09**, better on 18 experiments and worse on
   6, and it moves the position from 2 to 1. That effect is about six times our v1-to-earlier gap
   and it is directional, where ours is not.

**Reading.** Capped entries score 0.2394 to 0.2406 and place 1; uncapped entries score 0.2739
(recipe v1) to 0.2893 (t390 raw) and place 2. Recipe v1 sits with the uncapped group because it
is uncapped. Compared within cap status, the current work is ahead: 0.2739 against 0.2893.
**Recipe v2 adds a run-type tag cap** (30 M ChIP, 60 M paired-end ChIP, 50 M accessibility) and
has never been scored on validation. The right comparison does not exist yet.

Do not state this as a regression. State it as: the final recipe has not been scored on the
organizers' validation statistic, and the version that has been scored lacks the one step the
earlier entry had. Two scales are in play and must never be mixed: the t390 board figures carry
no Average fills, the 0.2552 and 0.2739 pair does.

**Strengthened 2026-12-20 by running `valboard.py` for the first time.** Its own paired bootstrap
reproduced the hand computation exactly (combined rank +0.186, [-0.6535, 1.03]) and added the two
measures the hand computation did not have:

| paired, recipe v1 minus earlier, 43 tracks | mean difference | 95 % interval |
|---|---|---|
| combined rank (lower is better) | +0.186 | [-0.6535, 1.03] |
| nMSE (lower is better) | **-0.2394** | [-0.6355, 0.08811] |
| gwcorr (higher is better) | **+0.01308** | [-0.008547, 0.0362] |

**On both quality measures recipe v1 is the better entry**: median nMSE 0.8124 against 0.8271,
median gwcorr 0.6269 against 0.6123. It places second only on the organizers' rank statistic,
which is the second-best of ten bootstrap ranks and therefore coarse and discrete. The apparent
regression was a one-place move in a discrete statistic while the underlying error and correlation
both went the other way.

Written up in `../valboard/VALBOARD.md`, generated 2026-12-20, with the cap framing, the
unscored-final-recipe warning and the scale warning in the document itself.

## Folder contract for `../valboard/board/`, 2026-12-20

Done, with one thing deliberately **not** done.

- **No `.gitignore` line is needed.** `!cruxvault/results/t434/` already un-ignores the whole tree
  (`.gitignore:75`). The contract test reads top-level folders under `cruxvault/results/`, so the
  unit is `t434`, not `t434/valboard`.
- **`valboard/runall.sh` already implements the whole contract** and is skip-if-exists: it pulls
  the three board files and their three SUMMARY files, the ridge fail records, and MOESM6 into
  `~/.cache/candii/t434_valboard/`, runs `valboard.py`, and writes `MANIFEST.tsv`. I had pulled
  the board files by hand before noticing; I then completed every artefact the script pulls and
  regenerated `MANIFEST.tsv` with the script's own generator (23 rows), so a rerun is a no-op.
- **Size cap met**: the largest file is 60,035 bytes, against the 1 MB cap.
- **NOT done: rows were not added to `cruxvault/results/t434/MANIFEST.tsv`.** That file has a
  header and **zero rows**: t434 has never been converted. Adding rows is the conversion step and
  it **freezes** the folder, and several sessions are writing inside t434 right now. Converting
  and freezing t434 is a decision of its own, not a side effect of pulling three board files.

### The four failures of `tests/test_results_folders.py` are pre-existing

Verified by running that file in a pristine worktree at HEAD (c4e1ba42): the **same four** fail
there. They name `t371/compare/_x` (tracked but missing on disk), `t407/` (tracked without a
manifest), `t412_libvar` (a git row pointing outside the folder) and a finding citing
`t370/control/control_read.md` (untracked). None involves valboard or blind2.

## Warning: do not run our internal macro on the blind split

Verified on disk 2026-12-20 from
`nibi:/scratch/mforooz/t399/blind/eval_tv_cap50M/scorable.tsv`, not recalled.

Our internal entry rule (`tools/onion_eval/evalset.py:146`, `IMP_MIN_VAL, IMP_MIN_CELLS,
IMP_MIN_TRAIN = 3, 3, 5`) admits **9 assays of the 36** listed: H3K27ac, H3K27me3, H3K36me3,
H3K4me1, H3K4me2, H3K4me3, H3K79me2, H3K9ac, H3K9me3.

The blind set holds 8 assays: H3K27me3, H3K9me3, H3K36me3, H3K27ac, H3K4me1, H3K4me3, DNase-seq,
ATAC-seq. Intersect the two and 6 assays overlap. So:

- **3 of the 9 qualifying assays have no blind track at all** (H3K4me2, H3K79me2, H3K9ac). Run our
  own macro over the blind split and those three terms are undefined. A future reader will get
  nulls and may read a null as a finding. It is an empty set, not a result.
- **The 2 accessibility assays are in the blind set but do not qualify** under the internal rule.
  On the organizers' blind board they count in full, 6 targets of 51. Scoring the blind split with
  our internal rule would silently throw them away.

Use the organizers' statistic on the blind split, never the internal macro. The blind path already
does: `tools/t399/board_stats.py` imports `onion_eval.eic_score` and never `evalset`.

## Coverage, established on disk 2026-12-20

51 blind targets, 51 distinct experiments, 12 cells, 8 assays, in `targets.tsv`, in its authority
`cruxvault/results/t406/blindtruth/truth_depth.tsv`, and in the blind tables on Nibi once the
`chipseq-control` rows are dropped. The three counts agree, assay by assay. The 7 blind-role
experiments in the production tables are `*.testbed.*` ablation rows and all 7 accessions are
among the 51. Detail and the per-assay table: `REGISTRATION_DRAFT.md` section 1b.
