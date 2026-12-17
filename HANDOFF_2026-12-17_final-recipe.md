# Handoff: finalize the miniCANDI challenge recipe (t434)

Written 2026-12-17T23:40Z. Every number here was read from disk, git or the schedulers in
the turn that wrote this file. Nothing is from memory.

## Goal

Make the frozen miniCANDI recipe rank first on four challenge leaderboards: the EIC
validation board (required), the MOESM2 blind board (required), the
imputation-correction-calibration board (required), and the MOESM4 blind board (expected,
skippable).

## Read these first, in order

1. `/Users/mforooz/Desktop/research/libbrechteam@sfu/CANDII/.claude/worktrees/finalrecipe/.longrun/STATE.md`
   The live state page. Jobs in flight, the next commands, the do-not list. Rewritten, never appended.
2. `/Users/mforooz/Desktop/research/libbrechteam@sfu/CANDII/.claude/worktrees/finalrecipe/.longrun/DECISIONS.md`
   Every decision in force, with its source. A choice that contradicts one of these is a question for the PI.
3. `/Users/mforooz/Desktop/research/libbrechteam@sfu/CANDII/.claude/worktrees/finalrecipe/cruxvault/INSTRUCTIONS/final_recipe/RECIPE_DECISIONS.md`
   The PI's record of 2026-12-13. This is the requirements source; the ledger derives from it.
4. `/Users/mforooz/Desktop/research/libbrechteam@sfu/CANDII/.claude/worktrees/finalrecipe/cruxvault/results/t434/recipe/recipe_v1.json`
   The frozen recipe. sha256 96a2e3d0dfc8901864bd0f7604fafc6be1163679a00ac4d760b844e4fd7feda5.
5. `/Users/mforooz/Desktop/research/libbrechteam@sfu/CANDII/.claude/worktrees/finalrecipe/cruxvault/results/t434/icc/ICC.md`
   Which recipe steps can and cannot transfer to the imputation board, and why.
6. `/Users/mforooz/Desktop/research/libbrechteam@sfu/CANDII/.claude/worktrees/finalrecipe/.longrun/GOALS.md`
   The requirements ledger. It is stale: last written 2026-12-15, while about 70 commits landed.

`.longrun/` is a symlink. The tracked path is
`cruxvault/INSTRUCTIONS/t434_final_recipe/run_state/longrun/`. Stage that path, never `.longrun/`.

## Where the four objectives stand

| board | position | basis |
|---|---|---|
| EIC validation | **2 of 11** | 45 of 45 experiments scored, no unscored entry counting as worst. Read on Fir at `/scratch/mforooz/t434/valboard/entry_v2/SUMMARY.md`. |
| MOESM2 blind | 11 of 26 | an older single-seed model. The recipe's first entry is building now. |
| MOESM4 blind | 9 of 26 | same. |
| imputation-correction-calibration | no row yet for the recipe | the shipped recipe cannot be scored there (see Traps). Its transferable part is being scored now. |

## What has been done

- The recipe is frozen and reproducible: three model seeds averaged, a per-assay shrinkage
  toward the mean, a per-assay ceiling on three assay types, a neighbour-cell blend at weight
  0.625, and a calibrated count distribution. The file and its hash are above.
- The EIC validation board was scored end to end for the first time, after three real defects
  in `tools/t434/recipe.py` were found and fixed (commit `6fd8923a`). All 45 experiments score.
- All blind model outputs finished on Nibi: 102 files for each of seeds 0, 1 and 2, at
  `/scratch/mforooz/t434/cores/base_mm_nd_trainval_blindavg/seed{0,1,2}/blind/`.
- The pre-registration gate for both blind boards is open and stamped. Both looks list 11 jobs.
- Ten recipe variants were measured and recorded under `cruxvault/results/t434/arms/`
  (`default`, `fork4` through `fork13`, plus a no-blend variant). These are the arms a proxy
  agreement check should use.

## In flight right now

| cluster | job | what | state at 23:40Z |
|---|---|---|---|
| Fir | 11404877 | rebuilds the three-seed ensemble prediction store at `/scratch/mforooz/t434/icc_recipe/ens3` | RUNNING, 15 min in, 25 min expected |
| Nibi | 30603071 | averages the three blind seeds | RUNNING, 13 min in, 4 h limit |

When Fir 11404877 finishes, run these two, in order, from the worktree:

```
KITID=T434C27b bash slurm/t434/submit_icc_recipe.sh cap cruxvault/results/t434/recipe/recipe_v1_counts_transferable.json
KITID=T434C27b bash slurm/t434/submit_icc_recipe.sh metrics cap_recipe_v1_counts_transferable
```

When Nibi 30603071 finishes, run the blend, entry and collect stages:

```
bash slurm/t434/submit_blind.sh blind1 blend
bash slurm/t434/submit_blind.sh blind1 entry
bash slurm/t434/submit_blind.sh blind1 collect
```

Each stage prints its plan under `DRY_RUN=1` first. After any blind submission, run
`prereg update --look <each> --job-ids <ids> --status submitted`, then commit the
pre-registration look ledger and `cruxvault/results/t434/blind1/JOBS.tsv`.

## Settled decisions — do not reopen

- 2026-12-13: the PI's 14-fork record is the requirements source. Do not re-derive requirements.
- 2026-12-17: the imputation board row is the recipe **minus** its shrinkage step and **minus**
  its neighbour-cell blend, and the row must say so in its own label. The PI declined both
  alternatives (building the blend there, and substituting the count-space shrinkage).
- 2026-12-17: the blind set finishes on Nibi. Do **not** start it on Fir. Three blind run
  directories were built on Fir and stay unused.
- The PI raised the compute limit to 7,000 CPU-h on 2026-12-15. Committed: **4,463.7**. Free: 2,536.
- Pre-registration: do not rebuild the blind tables, the evaluation set or the freeze file
  anywhere. Minting a new registration after seeing results is what pre-registration prevents.
- Every challenge entry trains on challenge data only. No outside experiments.
- Exploratory runs use the three pilot chromosomes (chr1, chr8, chr21), never the full genome.

## Verify yourself before trusting

- **The board position.** Read `/scratch/mforooz/t434/valboard/entry_v2/SUMMARY.md` on Fir
  yourself. The header line gives the position and how many experiments scored.
- **The budget.** `python tools/t434/budget.py gate --add 0` from the worktree, with
  `PYTHONPATH=$PWD/src:$PWD`. The committed figure moves whenever a cluster answers.
- **Job states.** `hpc run fir "sacct -j <id> -o State,Elapsed -X"`. Check once per step; never
  poll in a loop.
- **The ledger.** The requirements ledger is stale. Nine of its required rows carry no evidence
  link, and one arm the PI stopped still reads open. Re-read it against the repo before quoting it.
- **Which recipe steps transfer to a count-based board.** `check_transferable` in
  `tools/t434/icc_recipe.py` refuses a recipe it cannot carry over, and its message says why.

## Never do

- Never merge into `main` or push to `main`. Pull request 88 is the PI's to merge.
- Never force-push, delete or overwrite without showing the PI exactly what changes first.
- Never authenticate on the PI's behalf. On ssh exit 69, tell the PI to run `hpc up <cluster>` and wait.
- Never resubmit a job name already in a `JOBS.tsv`. The submitters refuse duplicates by design.
  The job ids already recorded are in `cruxvault/results/t434/{icc,blind1,valboard,valpilot,arms}/JOBS.tsv`.
- Never run the blind set on Fir and Nibi at the same time.
- Never clear the ensemble output folder. The averaging step is additive and appends.
- Never delete anything on Nibi scratch to make room. On a quota error, report it to the PI.
- Never put a challenge track identifier (the C-and-M codes), a task id or a decision code in
  text the PI reads. A hook blocks the reply when one slips through.
- Never hand-edit the run's term files. A script owns them.

## Traps already hit — do not repeat

1. **The scorer deletes the store it scored.** `score.sh` removes the prediction store unless
   `ONION_KEEP_PRED_STORE=1` is set. That is how the ensemble store was lost on 2026-12-15, and
   why the ceiling job failed on 2026-12-17. The scoring stage now sets the flag; the ceiling
   stage reads a store it does not own. Check a store exists before you submit anything that reads it.
2. **A rerun silently skips finished work.** The scoring job skips any track whose score file
   already exists. After a code fix, write to a **fresh** folder (`ENTRY_DIR=...`), never the old
   one, or stale outputs survive the fix. That is why the board lives in `entry_v2`, not `entry_v1`.
3. **Two of the recipe's five steps have no meaning on a board that scores count distributions.**
   The shrinkage acts on a rendered significance track, not on counts, and the blend needs a
   neighbour-cell prediction at that board's own bins, which does not exist. The variant that
   drops both is `cruxvault/results/t434/recipe/recipe_v1_counts_transferable.json`. It is **not**
   the shipped recipe and its board row must say so.
4. **Memory.** The baseline-fill scoring job holds every training track of an assay in memory
   twice. For the densest assay that peaks near 100 GB. It needs 40 CPUs and 160000M, not 20000M.
5. **The shell here is zsh.** `set -- $var` does not split on spaces. Use a function with
   positional parameters. `timeout` and `cat -A` are not on this Mac.
6. **`sbatch --export` truncates a value at the first comma.** Export in the shell and pass `--export=ALL`.
7. **More than 12 parallel model imports off a shared environment on Fir fail.** Throttle arrays at `%12`.

## What to do next, and why

### The diagnosis, read off the board this turn

Mean rank per measure across all 45 validation experiments, where 1 is best of 11 entries:

| measure | mean rank | first on |
|---|---|---|
| genome-wide correlation | 2.33 | 14 of 45 |
| rank correlation | 3.36 | 10 of 45 |
| squared error, all bins | 3.80 | 9 of 45 |
| squared error, gene bodies | 4.16 | 9 of 45 |
| squared error, enhancers | 4.09 | 9 of 45 |
| squared error, promoters | 4.47 | 9 of 45 |
| squared error, top 1% of bins by **truth** | 5.09 | 5 of 45 |
| squared error, top 1% of bins by **our own prediction** | **6.58** | **2 of 45** |

The recipe is strong on the shape of the signal and weak at the top of it. The single worst
measure is the error on the bins where **we** predict the highest signal, which means we put
large signal where the truth does not have it. That loss is spread over all 45 experiments, not
concentrated in a few. Fixing it is worth more than fixing any individual experiment: the eight
worst experiments, lifted to rank 3, move the mean combined rank only from 3.66 to 2.75, while
the top-bin measures lose rank on nearly every experiment.

The recipe already has a step aimed at exactly this, the per-assay ceiling, but it is set on
only three of the assay types and every other assay has no ceiling at all. That is the first
thing to try, and it needs no retraining.

### The loop to run it in

Measured step times, from the schedulers this turn:

| step | cost | where measured |
|---|---|---|
| train a model | not measured here | — |
| predict genome-wide, one target, one seed | 1 h 47 m to 4 h 10 m, median about 2 h 10 m | Nibi job 30483922 |
| predict the three pilot chromosomes, one target, one seed | about 31 min at 2 CPUs | `cruxvault/results/t434/valpilot/VALPILOT.md` |
| average three seeds over 1,574 requests | 25 min | Fir job 10895442 |
| apply the ceiling | 42 s | Fir job 11380140 |
| score one validation experiment | 3 to 4 min, 43 run in parallel | Fir job 11371716 |
| collect the board | 9 min | Fir job 11378160 |

**So there are two loops, and they are not the same speed.**

- **The recipe loop**, which changes only what happens after prediction (the averaging rule, the
  ceiling, the shrinkage, the blend): the prediction stores are kept on disk, three of them at
  50 GB each. One full pass is about **1 hour of wall clock and 25 CPU-h**, genome-wide, on all
  45 experiments. No proxy is needed and none should be used. Run it full and trust it.
- **The model loop**, which retrains: training plus about 6 hours of prediction plus the above,
  and roughly 700 CPU-h for three seeds. This is the loop that needs a proxy.

**The instruction that follows from this:** exhaust the recipe loop before touching the model.
The weakest measure is a top-of-signal calibration problem, and the ceiling is a recipe-layer
step. Sweep the ceiling over every assay type on the full validation board, one hour a pass, and
see how far the top-bin measures move before spending a day on a retrain.

**If and when the model loop is needed**, the proxy already half exists. The three pilot
chromosomes were used for exploration and the folder is `cruxvault/results/t434/valpilot/`.
It has **not** been shown to agree with the genome-wide board, and until it has, a pilot score
cannot decide anything. Validating it costs almost nothing, because ten recipe variants already
have genome-wide scores under `cruxvault/results/t434/arms/`:

1. Score those ten variants on the pilot chromosomes from their saved outputs.
2. Before looking, write the bar down: the pilot board must order every pair of variants the same
   way the genome-wide board does, for each pair whose genome-wide gap is larger than the
   seed-to-seed spread.
3. Measure the smallest difference the pilot board can tell from noise. Anything smaller is a tie
   and goes to the full board.
4. If it misses the bar, add chromosomes. Do not lower the bar.
5. Compare two variants only on the same board. Never compare a pilot score against a full score.
6. Label every pilot number as a pilot number. Final claims use the full board.

Record the proxy, its agreement, its resolution and its speed-up as a decision.

### Principles this plan is built on

- Find and tune the idea on the smallest thing that still answers the question, then scale.
  Here that is the recipe loop before the model loop.
- Every comparison carries its own matched control: the same configuration minus the change,
  the same seeds. Never borrow a baseline from another experiment.
- A check must measure that a thing is present. An empty folder or a silent job is not evidence.
- Fix the slowest step of the loop first, and spend time before tokens before compute.
- Compare every effect against the seed-to-seed spread before reporting it as an effect.

## State

- Branch `exp/t434-final-recipe`, pull request 88, open. Head commit `89272457`.
- Worktree `/Users/mforooz/Desktop/research/libbrechteam@sfu/CANDII/.claude/worktrees/finalrecipe`.
  Work there. Do not work in the main checkout.
- Run commands with `export PYTHONPATH=$PWD/src:$PWD PATH=/Users/mforooz/miniforge3/envs/candii/bin:$PATH`.
- Uncommitted: only the run-state bookkeeping files the hooks write.
- One pre-existing test failure on `main`, not ours:
  `tests/test_minicandi_fair_chance.py::test_default_off_is_bit_identical_to_the_tree_before`,
  caused by a key added to the training function in commit `a7177f36`. Four more pre-existing
  failures in `tests/test_results_folders.py`. Do not try to fix these as part of this work.

## Still owed

1. Label the imputation board row so it says the shrinkage and the blend are absent.
2. The arm without the neighbour-cell blend, on every board. The PI ruled this in; it has not run.
3. Restamp the board rows from `cruxvault/results/t434/icc/ROW_LABELS.md`.
4. Ledger upkeep: nine required rows carry no evidence link, one stopped arm still reads open,
   and the requirements ledger has not been written since 2026-12-15.
5. The run's term list is empty. Several field terms have reached the PI without a gloss.

## Definition of done

- `/scratch/mforooz/t434/valboard/entry_v2/SUMMARY.md` on Fir reports position 1 of 11.
- The blind collect step has written both blind board rows, and each reports position 1 of 26
  (MOESM4 may be skipped if it does not fit).
- `/scratch/mforooz/t434/icc_recipe/scores/` holds a scored row for the transferable recipe,
  labelled as missing the shrinkage and the blend.
- `pytest tests/ -q` is green apart from the five pre-existing failures named above.
- `python tools/golden.py check ref.pt` is bit-exact, and `python tools/leaderboard.py check` passes.

## Stop condition and what to report

Stop and ask the PI when: a choice would contradict a decision in force; a change would add a
metric, a board row or a requirement; the compute limit of 7,000 CPU-h would be exceeded; or a
retrain is about to start. A retrain is a direction-setting choice and costs a day.

Do not stop for implementation, tooling, settings or anything that would go in a supplement.
Decide those and log them in `DECISIONS.md` with the choice, the options, the reason and the date.

Report as in a weekly meeting: results first, then the blockers, each with a recommendation.
Every reply ends either with a numbered list of what is blocked on the PI, or with exactly
`Nothing needed from you, for now!`
