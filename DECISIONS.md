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

## 2026-12-02 -- t399, Epi4D pilot reruns on Solar cs-venus-03

| choice | options | reason |
|---|---|---|
| Paired-end bam2ta runs with the pipeline's default out_dir (cwd = the arm's `ta/` dir), not `--out-dir` | default out_dir; patch the image's script; write our own PE bam2ta | chip-seq-pipeline v2.2.2 `bam2ta_pe` calls `samtools_name_sort(bam, nth, out_dir)`, so a non-empty `--out-dir` lands in `mem_gb` and crashes. chip.wdl calls it with the default `''`, so the default reproduces ENCODE exactly and leaves the image untouched. All 11 paired-end preps had failed on this. |
| Accept a filter failure only at its last step (index of the copied raw input BAM), when the PBC QC already exists; finish the script's temp cleanup ourselves | accept; re-sort the raw BAM first; drop the experiments | Two ENCODE DNase-seq BAMs (ENCSR175OHT, ENCSR006XED) cannot be indexed ("NO_COOR reads not in a single block at the end"). That index only feeds temp cleanup; every output was written before it. Re-sorting would change the input bytes for nothing. |
| Resubmitted builds ask 48G (ENCSR000AMH and ENCSR055XHN 64G; 055XHN build 489491 was OOM-killed at 16G after 6 h 40 min, resubmitted as 490584), was 16G | raise memory; lower `--ctl-subsample` | ENCSR000AMH's build was OOM-killed in the pipeline's control subsample (`shuf -n 200000000`, which holds the control in memory). Lowering the subsample would change ENCODE's control; memory is cheap on the lab node. |
| Cancel the 14 jobs stuck on DependencyNeverSatisfied and resubmit the failed chain (preps 489995-490006, builds 490007-490019, PE-to-SE 490020-490021) | resubmit; leave them | Slurm never releases or kills them; the ids are in `cruxvault/results/t399/pilot/jobids.txt`. |
- 2026-12-03, t399 pilot: the ENCSR000AMI build (489488) ran out of memory at 16G after 17 h 47 min, inside the gate-only MACS2 call (all count views were already written). Options: resubmit at 64G; switch the gate to `macs2 pileup`; drop AMI from gate (b). Chose a single resubmit at 64G, 1-12:00 (492380), because gate (b) was fixed before results as "every experiment, same MACS2 callpeak treat_pileup"; changing the method after a failure would loosen a pre-registered gate. The build resumes and skips finished views.

## 2026-12-04 -- Epi4D replan: decision record moved to the spec folder
- The PI walked 17 forks of the 2-week Epi4D build (scope, cap, views, sources, gates, clusters, rollout, groups, split). The full record, with options and reasons, is `cruxvault/INSTRUCTIONS/BigDataSet-Dec01/DECISIONS.md`. Agent decisions A1-A3 are logged there too.

## 2026-12-13 -- EIC blind entries may use each blind experiment's recorded processing (PI ruling)
- PI ruling, agreed with Max: an EIC blind entry may use each blind experiment's recorded processing metadata (run type, depth, fragment length, deduplication, read length). Reason: the organizers would have released these covariates to any entrant who asked; they were unpublished only because no one thought them important.
- This replaces the t406 fair-protocol rule "no target's own metadata" (`tools/t406/fair_protocol.py`, class-typical covariates). The other fairness rules stand: EIC data only (plus augmentation and synthetic data), choose on validation, one blind score per passing fix.
