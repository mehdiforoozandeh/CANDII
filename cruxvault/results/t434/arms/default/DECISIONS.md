# t434 C15 decisions (validation arms, forks 4 to 7)

Builder decisions, 2026-12-14. Each entry gives the choice, the options, and the reason.

1. **Target count: 43, not 45.** Options: 45 (plan), 43. The C8 core store holds 43 validation
   targets. C34M02 and C50M02 have no target row in tables `eic_v1_3` (`valpilot/VALPILOT.md`), so
   they have no core and no processing row. The truth cache holds all 45. `targets.tsv` is a copy of
   `valpilot/targets.tsv`.
2. **Sufficient statistics, not tracks.** Options: write each rendered track and score it; keep the
   sums of x, y, x², y², xy over the scorer bins and over the truth's top 1 % bins (the C6 proxy
   method, `tools.t434.proxy.add_sums`). The sums give every shrink exactly afterwards, so one render
   per ceiling serves forks 5 and 6 and every LOCO fit. No track is written.
3. **Shrink center.** The center m is the mean of the rendered track over the scored bins (the
   scorer bins after blacklist deletion, cut to the truth length). `recipe.materialize` uses the
   blacklist-deleted mean before the cut; the difference is at most 1 bin per chromosome.
4. **Fork 7 arm fits.** Options: reuse the mixed-control fits; refit ceiling and rho on the
   predicted-control renderings, leaving the cell type out. Chosen: refit. An arm is a whole
   recipe, and the ceiling rule reads the rendering it caps. DNase-seq targets have no control and
   enter both sides with the same rendering (their rho can still differ, because the accessibility
   group borrows the sharp marks).
5. **Fork 4 truth.** Options: quantile-normalize the official validation truth (t406 corrfix
   fallback); floor-convert the store's single-end deduplicated counts and quantile-normalize them
   (plan C15). Chosen: the plan's. The view is the experiment's pooled `se` row, else the target
   row when it is single-end and deduplicated; targets with neither are out of fork 4's set (count
   in FORK4.md). The reference is t406 PF1b `pavg/<assay>/qref.npy` (genome-wide; present for all
   22 validation assays, checked on Fir 2026-12-14). The store depth is not cut to 30 M: quantile
   normalization keeps only ranks.
6. **Fork 4 arms.** The default renders at the corrected processing with the default LOCO ceiling
   and rho (fitted at the recorded processing, as the blind entry would use them). The QN arm
   normalizes the capped render and applies no shrink after it (the organizers' normalization is the
   last step; an affine shrink before it changes nothing).
7. **Seed noise.** Options: none; per-seed renders of the recorded families (2x to 3x the compute).
   Chosen: per-seed renders when the probe projects them inside the cap; runall.sh drops them
   otherwise and FORK<n>.md says so. Each seed takes its own LOCO fits.
8. **CPUs.** 2 CPUs and 8000 MB per task (rendering is single-threaded numpy; C8 chose 2 CPUs for
   the same data). The probe measures MaxRSS.
9. **Bad nodes.** The array excludes the node list of `arms/fork13/runall.sh`.
10. **Rerun after the foreman review (retry 1, 2026-12-14).** The top 1 % threshold of mse1obs is
    now taken on the truth cut to the render's scorer bins (as `pefold_score`), so every grid was
    recomputed (kit T434C15b, Fir `grid2/`). The first rerun array, `t434_arms2_batch` (10626357),
    ran the T434C15 job body by a runall.sh bug: every task found its grid and skipped, at near-zero
    cost. `t434_arms3_batch` is the real rerun. The gwcorr "not lower" test now allows 1e-12 (fork
    5's median delta was -2.2e-16 from float noise).
