# State (t434). Rewritten, never appended. Cap 5 KB.

## Goal now
Final miniCANDI recipe first on EIC validation, MOESM2, the imputation-correction-calibration
board (required) and MOESM4 (expected). Beyond rank: the PI wants better predictions and better
calibrated distributions FROM THE MODEL (D97: no calibration fitted on scored experiments).

## Where (2026-12-18)
Branch exp/t434-final-recipe (PR 88, the PI merges). Recipe v1 frozen; NOT yet re-registered.
Validation board, genome-wide, 45 experiments: blend share sweep final, best model share 0.25
(0.2539; frozen recipe at 0.625 scores 0.2683; best rival about 0.269). Ceiling and shrinkage
sweeps flat. No ceiling. Blind registration, entry and collect WAIT for the leads (D101).
Blind blend at 0.625 is done on Nibi; it must be redone if the share changes.
Imputation board row = the 3-seed ensemble alone (store ens3 scored; not stamped yet).
Deck of the three diagnoses: cruxvault/presentations/t434-room-for-improvement/index.html.

## Leads (D100, D103, D104, D105). Rules: cruxvault/results/t434/leads/COMMON.md.
Each lead: own worktree ../../../.orchestrate-wt/CANDII/t434-<slug>, branch exp/t434-lead-<slug>,
result cruxvault/results/t434/leads/<slug>/RESULT.md. I merge the branches; none merged yet.
DONE: rendering (keep integer rendering); ridge split (cruxvault/results/t434/xcell_attn/
RIDGE_SPLIT.md: gain = same-cell assays fitted with the cross-cell mean; nearest cell types add
0.002); quick attention after prediction lost to the ridge; headroom (+NEAREST.md: broad and
repressive marks not noise-limited, model at plain-average level; only H3K9me3 has an unused
neighbour signal); calibration head on the frozen model (null); seen-against-unseen check
(the gap is libraries the model fitted against never fitted); design round synthetic-libraries
(DESIGN.md: the model looks up each library's level and strength through 6 identity covariates;
strength of an unseen library is not identifiable).
DROPPED: attention inside the model (code on its branch, no run).
RUNNING on Fir (agents wait on their jobs and report to the main agent):
- masking: leave-one mask retrain, slow, resume job chained; thinning rule from training experiments.
- dnase-fills: one seed gave +0.008 on the board mean; seeds 1 and 2 running; flag + blind-list check.
- coarse-loss: one seed training. bigger-model: trained, predicting, scoring chained.
- calibration: one fold of the cross-fitted model (190 fitted, 47 left out of 237 training libraries).
- synthetic-libraries agent: anonymous targets (one seed, same fold) + measurement layer, no training.
- strength-targets: strength-randomised targets, one seed, same fold.
- shrink-train: shrinkage fitted on the 47 left-out training libraries, then the pilot board.
Opus 5.5 is blocked by its safeguard on this project: use Fable for agents.
If an agent is lost: resume it with SendMessage (agent ids are in the session transcript), or start
a replacement that first reviews the worktree, JOBS.tsv and sacct.

## Budget
PI limit 9000 CPU-h (raised 2026-12-18, D106). Main ledger 5071; lead caps add about 1626 at worst
case; actual use is far lower. Lead ledgers live in the lead worktrees, not in the main gate.

## Next, in order
1. Relay each lead result; verify the branch and report exist before quoting.
2. When leads settle: one final recipe for the PI to register (share, DNase-seq targets,
   shrinkage source), then blind blend (if the share changed), entry, collect on Nibi.
3. Merge lead branches into exp/t434-final-recipe (merge, no rebase); refresh the deck.
4. Still owed: stamp the imputation board row; restamp rows from icc/ROW_LABELS.md; GOALS.md
   upkeep; the longrun audit that the hook announced.

## Do not
- Do not rebuild the blind tables, eval set or freeze file. Do not run the blind set on Fir.
- Do not clear the ensemble folder. Do not mint a registration; the PI registers.
- Do not score /scratch/mforooz/t434/icc_recipe/ens3_calibrated_nb (forbidden by D97).
- No track identifiers, task ids or decision codes in text for the PI.

## Open asks to the PI
None.
