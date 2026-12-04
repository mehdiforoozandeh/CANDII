# Decisions

## 2026-12-01 -- branch consolidation (integrate/2026-12-01)

Survey base: origin/main at 023595f8. 10 leaves ahead of main.

| leaf | verdict | reason |
|---|---|---|
| implementation/t390-eic-blind-scoring | hold | Commit today; dirty worktree (.claude/worktrees/eic-entry); open PR 70. |
| exp/start-vs-count-dedup | hold | Commits 2026-11-30; dirty worktree (.claude/worktrees/startcount); open PR 68. |
| implementation/t392-read-start-minicandi | hold | Dirty worktree (.claude/worktrees/readstart) with untracked run outputs; rescue those before the branch goes. |
| origin/implementation/t148-runall-pilot | drop | real = 0: main has every patch (PR 56). |
| claude/cool-almeida-494c2a | drop | Rescued t57 task file; main holds t57 under a later slug. |
| claude/vibrant-curie-c0e381 | drop | Rescued AGENTS.md and RECIPE.md rewrite; main deleted RECIPE.md (75b91adb) and rewrote AGENTS.md since. |
| docs/t3-golden-gate-cmd | cherry-pick (CLAUDE.md fix only, adapted) | Main's CLAUDE.md still says `python tools/golden.py` with no subcommand, which golden.py rejects (it needs save/check). The original adds 4 lines; CLAUDE.md is at its 120-line cap, so the fix is rewritten in 2 lines. The task file and TASKHUB lines are dropped: main's t3 is a different task. |
| worktree-agent-a78d490e6e79b8e04 | drop | t83 plan draft; main has the later re-scoped version (8cfd95bb). |
| implementation/t28-store-eval-units | drop | Shipped as PR 16 (ce212d05); candi.eval later removed by t30. |
| implementation/t23-train-from-store | drop | Main's train.py already has `--store` (t23). |

## 2026-12-02 -- t400, EIC recount under the ENCODE counting convention

| choice | options | reason |
|---|---|---|
| Bin value = MACS2 treat_pileup (no `--SPMR`) sampled at the bin-centre base 25 i + 12 | bin-centre sample; mean over the bin | An integer, so the NB/Poisson likelihoods stay on integer counts and the uint32 store layout of `eic_v1_2` is kept; the gate against MACS2 is then exact equality. The bin mean is reported beside it in the gate (nMSE). Also logged in `cruxvault/results/t400/REPORT.md` for the spec owner to copy into the spec. |
| Build on Fir, not Nibi | Fir; Nibi | The six `onion-work` tars behind `eic_v1_2` sit on Fir disk (`/scratch/mforooz/rs392/tars`, 1.19 TB, used by the t392 read-start build); on Nibi they exist only on `/nearline`, which compute nodes do not mount. The measurement dirs and tables are on both. The brief said Nibi to keep heavy compute off the laptop; Fir meets that. |
| fraglen per measurement: own pipeline xcor (`rep<i>.xcor.qc` of the run arm; pooled = rounded replicate mean, chip.wdl), derived views inherit their library's base-run value | own xcor per view by rerunning spp; inherit | Depth, MAPQ, dedup and antibody-proxy views were never pipeline runs, so they have no xcor; rerunning spp per view would add estimator noise to a one-knob counterfactual. Pipeline-run arms (`crop36`, `crop50`, `se`) use their own xcor. |
| Control extension = rounded mean fraglen of the ChIP experiments that name the control | treatment-specific control tracks; fixed median; mean of users | A control is one CANDI track but serves several treatments with different `--extsize`; one track needs one extension. The read-start store keeps the strand-specific starts, so a treatment-specific control can be re-derived. |
| ATAC: no second Tn5 shift | shift again; trust tagAlign | The onion ATAC tagAligns already carry the pipeline's Tn5 shift (`align_views.TN5_AWK`). |
| Gate MACS2: Alliance wheel MACS2 2.2.9.1 on Fir (job venv only), plus the pipeline image's MACS2 2.2.4 on Nibi for testbed tracks | image only; wheel only | The pipeline image is only on Nibi; the wheel needs no copy. The pileup code is the same in 2.2.x; the Nibi 2.2.4 runs check that. No repo dependency added. |

## 2026-12-02 -- t401, retrain the final miniCANDI recipe on eic_v1_3

| choice | options | reason |
|---|---|---|
| Overlap arm = the t370 confirm runs (`runs_rcp/rcp_combo_w2x_unet`, 3 seeds, eic_v1_2), not a rerun | reuse; retrain on eic_v1_2 | The new arm trains and scores with the same frozen kit RCP9, so the tables and the average file are the only change. A rerun would repeat about 970 CPU-h for the same numbers. |
| Kit RCP9 for training and scoring, not current main | RCP9; main | RCP9 produced the confirm numbers. Main has changed since; using it would mix a code change into the counting-convention comparison. The new helpers run from kit T401. |
| Average file rebuilt with the reference's ids and arithmetic, gated by a bit-exact rebuild of the eic_v1_2 file | rebuild by reference ids; `dataset.build_average_h5` fresh | The dataset refuses an average file whose ids are not training base views; reusing the ids keeps the leave-one-cell-out set identical. The gate proves the builder reproduces the file in use. |
| Eval set = the eic_v1_2 eval set retargeted to eic_v1_3 (same regions, targets, pairs) | retarget; rebuild with `evalset.py build` | Same bins and tracks in both arms. Columns 1-39 of measurements.tsv are byte-identical (t400), so targets and pairs cannot differ; the helper refuses otherwise, and `evalset.py check` runs after it. |
| Scores are compared within each count space (each arm against its own truth and noise floor); no base-model bars rebuilt on eic_v1_3 | within-space; rebuild bars | The question is whether the recipe holds on the new counts. Bars on eic_v1_3 cost three more base-model trainings; they wait unless scores move beyond the seed range. |
| No dispersion recalibration in this pass | score raw, as in the t370 confirm table; add recal | The confirm table (imputation 0.503, correction 0.818, calibration 0.717) is pre-recalibration; the same scoring keeps the comparison like for like. |
| Resubmit seed 2's 8 predict shards and metrics once (8128852-8128860), same commands | resubmit; drop seed 2 | All 8 failed in seconds on the Fir /scratch file quota (996,926 of 1,000,000 files; another session cleared it to 463K). No output existed and training had finished, so a rerun changes nothing but completion. |
| Rerun scoring at a 24 h limit: seed 1 now (8232248); seeds 0 and 2 only if their 6 h jobs fail (8232249 afternotok 7968914; 8232250 afternotok 8128860) | 24 h rerun; wait and resubmit by hand; drop a seed | Seed 1 scoring (7968924) hit the 6 h limit, while the same job on eic_v1_2 took 1 h 16 min. The prediction stores still exist, so only scoring repeats. A conditional dependency costs nothing if the first job finishes. Cause (from the EIC-entry session): with no ONION_SCORE_PHASE set, score.py runs in single-step mode and predicts again inside the scoring job; the two-step mode needs eic_v1_3 baselines that do not exist. Kept single-step so the anchor retrain (Fir 8247669) and this one are scored the same way (2026-12-03). |

## 2026-12-04 -- t401: build eic_v1_3 baselines, rescore in the two-step form
- Choice: build `eval/eic_v1_3/baselines` (4 baselines + oracle floor, the recipe of Fir jobs 4581644-4581648, kit RCP9) as Fir 8481338-8481342. Then score each seed in the two-step form from the existing prediction stores (8481343-8481345), after the baselines and after that seed's running single-step job ends. Script: `slurm/t401/submit_twostep.sh`.
- Options: (a) wait for the 24 h single-step jobs; (b) build the baselines and score in the two-step form; (c) both.
- Reason: the single-step jobs score the model serially on 1 core; seed 1 was silent for 12 h at the pair step. The recipe runs were scored in the two-step form with eic_v1_2 baselines (1.3 to 1.5 h per seed). The EIC-board session (local_cbd87810) asked for (b), and for any SCORED file from (a) to be kept; score.sh skips a seed whose SCORED exists, so (c) costs nothing extra. The two-step metrics jobs ask for 128000M, because the eic_v1_2 metrics job 5402501 peaked at 62.5 GB of its 64 GB.
