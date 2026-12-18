# Decisions of the lead on the two DNase-seq fills

Each entry: the choice, the options, the reason, the date (2026-12-18).

1. **Target row: the pooled single-end measurement.** Options: (a) the pooled single-end row
   (`arm_knob se`) that tables eic_v1_3 already hold for both experiments; (b) build the missing
   base rows first (a pipeline run, outside this lead's cap and scope); (c) leave the fills.
   Chosen: (a). It is the only row the tables hold, its covariates are recorded (single-end,
   36 bp, deduplicated), and the earlier 1-of-11 entry scored both experiments from the same rows.
   The target's own counts are never read by the prediction.
2. **Eval set: a copy with two appended targets** (`make_evalset.py`, Fir
   `/scratch/mforooz/t434/leads/dnase-fills/evalset_plus2.json`). Options: change the builder
   (`tools/onion_eval/evalset.py`) to accept an `se` row when no base row exists; append the two
   targets to a copy. Chosen: the copy, so no shared code changes. The inputs follow the
   builder's own rule (`input_pool`: training base views of the same cell, every other assay).
   The OCI-LY7 inputs (10) are the same list as the H4K20me1 target of that cell.
3. **One seed (seed 0), not three.** Options: three seeds (6 prediction tasks of about 2.7 h on
   2 CPUs: 36 CPU-h reserved at a 3 h limit); one seed (12 CPU-h reserved). The cap is 20 CPU-h
   reserved, so three seeds do not fit with the blend and the scoring. The seed-0 core goes
   through `core mean --seeds 0`, so the file's `members` attribute records one member. The
   other 43 experiments use the three-seed mean, so this is a slightly weaker entry for these two.
4. **No new kit.** Options: push a new kit; run existing kits read-only. No code changed, so the
   prediction uses kit T434C8 (the kit of the 43 cores) and the blend, rendering and scoring use
   kit T434C30 (the kit of the blend-share sweep). Job body `post_job.sh` runs from my scratch.
5. **Rendering as the blend-share sweep did it**: `--cap-override inf --rho-scale 1` (no ceiling;
   the DNase-seq ceiling is none in every fit anyway). Leave-cell-out fits: OCI-LY7 takes its
   own entry of `loco_late.json`. Vagina has no validation target in the fit grid, so its
   leave-cell-out fit is the fit on all rows, i.e. the recipe's own values; the accessibility
   shrinkage factor is 0.73389 in both (checked against the OCI-LY7 entry and `recipe_v1.json`).
6. **Board recomputation by the scorer's own arithmetic** (`reboard.py`). The board mean is a mean
   of per-experiment terms, so the two replaced score files change only two terms. The script
   recomputes all 45 terms with `onion_eval.eic_score` and reproduces the scorer's score_mean of
   every existing board to 6 decimals before any replacement. No collect job was run (cap).
7. **Budget**: cores 2 x 2 CPUs x 3:00 = 12 CPU-h; post 2 x 5 CPUs x 0:45 = 7.5 (8) CPU-h;
   total 20 CPU-h reserved, the cap. No retry is possible inside the cap.
8. **A replacement agent finished the lead (2026-12-18).** The first agent was cut off after it
   submitted the three jobs. The replacement reviewed every file and the three sbatch lines
   (`scontrol show job`) before the jobs started, kept them, and resubmitted nothing. Checks made:
   the eval set copy holds 65 targets and the two new ones; both tables rows exist with
   `in_eic val`, `arm_knob se` and a counts file on disk; the 3 h core limit holds the 2 h 34 min
   to 2 h 42 min that the one predicted DNase-seq validation experiment took per seed; the 45 min
   limit and 20,000 MB of the scoring job hold the earlier ridge (9 to 14 min, 13 GB) and
   scoring (about 4 min each, 20.5 GB) of comparable targets.
9. **Board recomputation script rewritten** (replaces entry 6's first draft, which parsed the
   round-1 score file itself and was never run). `reboard.py` now calls the frozen scorer's own
   `read_moesm6`, `VAL_MEASURES` and `global_ranks` exactly as its `collect_validation` does
   (route 1), and also sums per-experiment terms with its own arithmetic (route 2). Options: a
   collect job in a copy folder (needs reserved CPU-h, none left); the script on the login node
   (45 small files, under 10 s). Chosen: the script. On the unchanged files it gave 0.292593,
   0.268333 and 0.253889, the values in `../../capsweep/boards_w/` (`reboard_check_old.tsv`).
10. **Old score folders per model share**: 1.0 is `capsweep/w_1.0`, 0.25 is `capsweep/w_0.25`,
    and 0.625 is `capsweep/cap_inf` (the board file `boards_w/w_0.625.tsv` records the same
    0.268333 as `boards/cap_inf.tsv`; there is no `w_0.625` folder on scratch).
11. **No per-experiment choice between fill and model.** Options: propose "model for vagina, fill
    for OCI-LY7" (gain 0.0093); propose the model for both (gain 0.0076 to 0.0080). The first
    option picks per experiment on validation scores, which the PI rules forbid. It is reported
    as a bound only.
12. **Compute**: reserved 2 x 2 x 3:00 + 2 x 5 x 0:45 = 19.5 CPU-h (cap 20). Used: cores
    2 x 2 x 2.672 h = 10.7 CPU-h; scoring 5 x (0.638 + 0.338) h = 4.9 CPU-h; total 15.6 CPU-h.
13. **Follow-up ordered by the parent agent (2026-12-18): three seeds, the builder flag, the blind
    check; cap raised by 35 CPU-h.** Seeds 1 and 2 were predicted into a new store per target
    (`cores3_<track>`), with seed 0 linked from the first store. Options: write the three-seed
    mean into the first store (the mean step skips a file that exists, so the one-seed mean would
    have to be deleted); a new store. Chosen: the new store; nothing was deleted. The ridge of the
    first run was reused (it does not read the model). Outputs: `w3_<share>` on Fir,
    `scores3/` and `reboard_3seed.tsv` here. The job body asserts that the mean holds seeds 0, 1, 2.
    Reserved: 4 x 2 x 3:00 + 2 x 5 x 0:45 = 31.5 CPU-h (of 35). Used: 4 x 2 x 2.513 h +
    2 x 5 x 0.168 h = 21.8 CPU-h. Total for the lead: 51 reserved of 55, 37.4 used.
14. **Flag design** (`tools/onion_eval/evalset.py`, commit 560ea13f). Options: change `_is_base`
    to accept `se` (changes inputs, pairs and scorable lists too); a fallback only in the target
    list. Chosen: the fallback only, `build(..., se_fallback_targets=True)` or
    `--se-fallback-targets`. It adds a pooled `se` row as target only for a non-training
    (cell, assay) with no base view; inputs follow the unchanged rule. The key
    `se_fallback_targets` is written only with the flag. On tables `eic_v1_3` the flag gives the
    63 default validation items plus exactly the two items of the hand-made eval set
    (`chk_flag_on_tables.py`, run on Fir). The predictor needs no change: it already ran from
    such an eval set.
15. **Blind check read on Nibi.** The blind entry's tables and target list exist only on Nibi
    (`slurm/t434/submit_blind.sh` names them). Options: report "not on Fir"; one read-only
    metadata script on the Nibi login node, piped over ssh, writing nothing. Chosen: the script
    (`chk_blind_base_views.py`): it reads `measurements.tsv`, `missing.tsv` and the target list
    of the blind eval set only. No blind track, score, or registration file was opened.
