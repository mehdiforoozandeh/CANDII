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

## 2026-12-02 -- t399 (h99), miniCANDI with an Average-anchored NB mean on extension counts

| choice | options | reason |
|---|---|---|
| Anchor form: log link, mu = s x anchor x exp(eta), anchor = Average x 2^24/1e6 + 0.1 l_a | Pearson add-back centred on the Average, mu = m + eta sqrt(m + m^2/r) with m = s x Average | The log link is the standard GLM offset: the slope on the Average is 1 by construction when eta does not track the Average, mu stays positive with no floor function, and at the zero-initialised head mu equals the anchor exactly. The Pearson form is linear in eta, needs the pos() floor, and is stuck where m is 0. |
| Average units: the file's rate (counts x 1e6 / depth_reads, the leave-one-cell-out mean of training base views) built on eic_v1_3, times depth_reads / 1e6 of the target | add a counts-per-read correction (1 + fraglen/25) per target | Under extension counts a read covers extsize/25 bin centres whatever its length (t400: 5.98-7.15 per read by class), so the per-read Average is already in the target's count units up to the target's own fraglen; the per-target residual is left to eta (track bias and C'). The read-length gap that caused the 1.6x blind deficit was an overlap-count effect. |
| Average file: reuse t401's `/scratch/mforooz/onion/aux/eic_v1_3_average.h5` | build a new one | t401 built it from the reference ids under a bit-exact gate; both arms then see the same Average. |
| Floor 0.1 l_a added to every anchor | no floor; larger floor | A bin whose Average is 0 must still be able to rise through exp(eta); 0.1 of the flat rate leaves the slope on the upper half of the Average at 1. |
| Fallback: a (window, track) with an all-zero Average, or dropped, uses the flat rate l_a, and the network's Average input is the same baseline | zero the input and keep a flag channel | The input always states the baseline the head decodes around, and no module is added: the anchored model has the same parameters and width as t401's (test). |
| avg_dropout 0.3 per (window, track) | 0.2 (cause report); per window for all tracks | PI's suggested value. Per track gives each target the same 30 % rate while other tracks of the window keep theirs. |
| Requires count_transform pearson and average_input; refuses read_start and sub-bin resolution | support every transform | The fallback and floor are the pearson l_a; the recipe is pearson. |
| Code base: main (this branch) for training, kit T399 = this branch | RCP9 + patch | Main differs from RCP9 in tools/minicandi only by the read-start arm (`rungs/unet.py`, `train.py`), which is off in this config, so the comparison with t401 (RCP9) changes only the flag. |
| Config at `tools/minicandi/configs/t399/`, not `configs/recipe/` | configs/recipe/t399 | `tests/test_minicandi_recipe_arms.py` allows only generated files under configs/recipe. |
| Count-to-p for extension counts: `signal_track(counting="extended")`, count = MACS2 treat_pileup at scale 1, no box spread; ChIP d = the treatment's store extsize, control pileup = control count x d / control extsize; ATAC/DNase d = 150; hotspot2 density = count x 1e6 / depth | keep `box_d` with scale d/(rl+25); fix in `src/candi/store/pval_from_counts.py` | The t400 report lists exactly these overlap assumptions. The bin value is already the pipeline's pileup at the treatment's own extension, so any rescale or box would count the extension twice. The MACS2 control is extended by the treatment's d; the store control was extended by its own (mean) extsize, so the ratio rescales its mean level. The symmetric d-window residual (t400 item 2) is left; it affects only the d term of lambda. The t400 report assigns the converter fix to task t402; this is the minimal switch the t399 scoring needs, default off. |
| Scorer: the t390 branch's `score_entry.py` unchanged, wrapped by `tools/t399/score_ext.py` (only `convert` replaced) | edit score_entry.py on this branch | score_entry.py lives on the open t390 branch (PR 70) with its ATAC route; editing a copy here would fork it. The wrapper keeps the overlap boards reproducible and adds two covariate columns (extsize, control_extsize). |
| Blind tables: a partial version `eic_v1_3_blind_t399` on Nibi (eic_v1_2_blind rows; eic_v1_3 rows point at copies of the Fir store; 65 blind rows built on Nibi from the Nibi tagAligns; the rest point at a NOT_BUILT path) | build all 554 blind rows; build on Fir | Only the 51 targets (observed totals, floor), their 11 controls (conversion) and 3 inputs not in eic_v1_2 are read. The blind tagAligns and the boards are on Nibi. Two of the 3 inputs (DNase-seq ENCSR083STA, ENCSR620QNS) had their tagAligns archived; 8 files restored from Nibi nearline tars onion-work__001/003. |
| Blind Average: t401's eic_v1_3_average.h5 (eic_v1_2 training ids), not a rebuild over the blind tables | rebuild over eic_v1_2_blind's training rows, as the overlap blind pass did | It is the file both models trained with; a rebuild would need the extension counts of 66 more training rows. Both models read the same file, so the comparison holds. |
