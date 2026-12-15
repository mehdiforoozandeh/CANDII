# Decisions in force (t434). Cap 10 KB.

| id | decision | source (verbatim) | provenance | supersedes |
|---|---|---|---|---|
| D1 | The 14-fork record in RECIPE_DECISIONS.md is the requirements source | "yes to both" | PI | |
| D2 | Tiers in GOALS.md as set by the agent; MOESM4 is P1 because the PI allowed skipping it | "if being #1 of MOESM4 doesn't make sense ... we can skip that" | agent | |
| D3 | Blind metadata allowed | "it's perfectly fair to use the blind metadata" | PI | t406 fair protocol class-typical rule |
| D4 (first-result route superseded by D16) | Horizon: open-ended ("keep trying"); first measured result within 24 h on a cheap proxy: the t408 Max-head seeds (train-only, already trained) rendered with Max's recipe on the EIC validation board | "we want to keep trying until we get what we want" | agent | |
| D5 | Solar may be used for any stage when Fir/Nibi queues stall | "feel free to use solar for maximum parallelisation" | PI | |
| D6 | Umbrella branch exp/t434-final-recipe off origin/main; .longrun -> cruxvault/INSTRUCTIONS/t434_final_recipe/run_state/longrun (skip-worktree symlink) | orchestrate-umbrella-branch rule | agent | |
| D7 | ENCODE blacklist v2 masking allowed as an ablation row only; registered fork-6 arm is the cap-free geometric-mean seed ensemble | planner question; supplement-level choice | agent | |
| D8 | Fork-5 arm, blind strength value: default the assay's training median; the blind library's own recorded NSC is a PI question at wave 5 | planner question | agent (placeholder) | |
| D9 | Budget for a second blind entry from a new model: decide after blind entry 1 | planner question | agent | |
| D10 | Validation choices and ICC scores use a train-only twin of the base (6 seeds: 3 train-only, 3 train+val) | planner: train+val has seen validation | agent | |
| D11 | Budget stop: no new submission once measured CPU-h reaches 6,000; base-stage milestone report to the PI with projected total before the arms | plan review; RD "staged" | agent | |
| D12 | Cuts: proxy on pilot chromosomes; eDICE-like attention gated until after blind entry 1 and budget; arm ICC seed 0 first | plan review | agent | |
| D13 | MOESM4 skip rule: pursued while a validation-chosen arm beats 9/26; skipped if both arms place worse than 9/26 after blind entry 1 | PI "we can skip that" | agent | |
| D14 | Fairness whitelist: only recorded metadata columns of blindtruth/truth_depth.tsv; every truth-derived column forbidden, with a test | PI fairness ruling | agent | |
| D15 | Blind renders may use 2019 pipeline-level constants inferred from the blind truth (ChIP 60 M tag cap, 73 bp DNase/ATAC window), never a per-track truth-inferred value; PIPELINE_2019 "inferred" entry is the default | PI chose "Pipeline constants yes (Recommended)" 2026-12-13 | PI | D14 (narrows) |
| D16 | First measured result comes from the new base (validation cores + Max recipe on pilot chromosomes), not the old-seed proxy, whose projection was 140 CPU-h > cap 80 | measured probe 2026-12-13 | agent | D4 route |
| D17 | Chunk tests are held to the 4 failures test_results_folders.py already had on the base, not to zero | measured on base 18766142 | agent | none |
| D18 | Undeduplicated DNase-seq base view applies to every pooled unit with such a view in the run's own training split; train+val therefore also converts validation unit ENCSR080PZL (17 vs 16 units); implemented as dataset.py key nodedup_base_view, golden 0 ULP when absent | agent, 2026-12-13; reported to PI | agent | none |
| D19 | Plan housekeeping: cap folders pinned per arm (arms/default, arms/fork13, arms/fork5_strength_scores); the blind-entry chunk also owns core.py to make the registered-look check work on compute nodes | agent | agent | none |
| D20 | ICC board: variance-ratio metrics (prediction over replicate variance, ideal >= 1) compared as min(x,1), as the existing ICC summary does; the #1 test compares miniCANDI with the best other method, never with its own versions or ablations | agent, C4a review 2026-12-14 | agent | none |
| D21 | Validation-core cap raised 190 -> 450 CPU-h (measured ~3.1 CPU-h per target at 8 CPUs x 129 tasks); funded by base training's underrun (cap 560, measured 296); the 6,000 measured STOP is unchanged | agent, 2026-12-14 | agent | plan C8 cap |
| D22 | Average-on-ICC cap raised 30 -> 55 CPU-h: the metrics job needs 20 CPUs for its measured 74 GB memory at 4000 MB per core | agent, 2026-12-14 | agent | plan C10 cap |
| D23 | Base-stage budget check: projected total about 5,840 CPU-h (plan caps 5,890 + raises 285 - measured underruns of base training 264 and the old-seed proxy 77) is under 6,000, so the arms proceed without a PI ask; the base numbers go to the PI as a milestone report when the ICC scores land | agent, 2026-12-14 | agent | none |
| D24 (superseded by D25) | Avocado on the ICC board: after the rate probe, train on one Fir GPU (MIG slice or H100) if 60 epochs fit in about 24 GPU-h; otherwise run as many epochs as fit 130 CPU-h and label the row "Avocado, reduced training (N of 60 epochs)" | agent, 2026-12-14 | agent | plan C11 CPU-only |
| D25 | Rivals on the ICC board (Avocado, eDICE) are trained to their published recipe (Avocado 60 epochs, eDICE 50 epochs) on Fir GPUs, a follow-up chunk after the CPU probes; any reduced-training row is labelled with its epochs and never counts as the next row for the ICC first-place claim | agent, 2026-12-14 | agent | D24 |
| D26 | Average-on-ICC cap raised 55 -> 65 CPU-h: the store measured 27.64 CPU-h and the projection with metrics is 63.3 | agent, 2026-12-14 | agent | D22 cap |
| D27 | Blind entry 1 is built and dry-run now, but registered and launched only after the genome-wide validation board lands, so a blind look is not spent on a recipe that validation shows is worse than our earlier entry | agent, 2026-12-14 | agent | plan C23 order |
| D28 | ChromImpute-on-ICC cap raised 80 -> 90 CPU-h: probe measured 5.0 CPU-h; projected total 80.9 | agent, 2026-12-14 | agent | plan C13 cap |
| D29 | Blind cores use the class-typical covariates of tables eic_v1_3 (2,328 training rows), as the validation board did, through a STATS_TABLES pass-through added to submit_core.sh and core_job.sh (default unchanged); C23 owns that change | agent, 2026-12-14 | agent | C23 builder option (a) |
| D30 | Fork 4 skip rule on blind entry 1 is read over the MOESM4 arm actually scored (raw); the QN arm lost on validation and is not entered | agent, 2026-12-14 | agent | RULES.md fork 4 wording |
| D31 | Blind entry 1 cap raised 1,590 -> 1,750 CPU-h (build-phase projection 1,690); run projection about 4,900 of 6,000 | agent, 2026-12-14 | agent | plan C23 cap |
| D32 | Blind entry 1 is registered and launched now, in parallel with the genome-wide validation board, instead of after it; the PI accepted the risk that a blind look is spent on a recipe validation has not yet confirmed at full scale, because every pilot-chromosome arm test favoured this recipe | PI, 2026-12-15 | PI | D27 |
| D33 | The 3 train+val model copies (recipe v1, seeds 0-2) are approved for the blind freeze list at /scratch/mforooz/t399/blind/eval_tv_cap50M/FREEZE.md on Nibi | PI, 2026-12-15 | PI | none |
| D34 | The per-library enrichment strength arm is scored (C21, cap 500 CPU-h); blind libraries take the assay's training median strength, not each library's own recorded value | PI, 2026-12-15 | PI | D8 placeholder |
