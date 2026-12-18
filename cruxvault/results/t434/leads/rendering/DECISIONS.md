# Decisions of the rendering lead (2026-12-18)

1. **How to swap the rendering.** Options: (a) edit `tools/t434/recipe.py` behind a flag; (b) a new
   script that replaces the frozen module's `plug_in_neglog10p` at run time and calls the unchanged
   `recipe.render`. Chose (b): no existing code changes, and the baseline arm runs the untouched
   function, so it is the frozen path by construction.
2. **Continuous p-value.** -log10 of the regularized lower incomplete gamma function P(mu + 1, lam),
   with the same log-space series as `log10_upper_tail` where it underflows. Equal to the frozen tail
   at every integer (test `tests/test_t434_rendering.py`).
3. **NB size for the expected value and the median.** The core's size n, clipped to [1e-3, 1e4] as
   `recipe.counts` does; the NB is put on the rendered count (mean mu after deduplication, size
   n), as the frozen `nb_expected_neglog10p` and the earlier expected-p test do.
4. **Shrinkage and ceiling.** Same as the model-share sweep: no ceiling, leave-one-cell-out rho from
   `valboard/fits/loco_late.json`, unchanged across renderings (nothing refitted). The shrinkage
   centre is the mean of each rendered track, as `recipe materialize` computes it.
5. **Share 1.0 store.** Read `valboard/store_view` directly: the blend at weight 1 copies the input
   bit for bit (`tools/t434/fusion.py` docstring). Share 0.25 is blended per target on node-local
   disk with the kept ridge, as `capsweep_job.sh` does.
6. **Pilot board summary.** The frozen scorer's `score_reference` on chr1, chr8, chr21 pooled.
   Board score projected as in the cross-cell-attention lead: genome-wide per-bootstrap values of
   the model at the same share, scaled by the pilot ratio to the integer rendering, ranked in the
   published field. msevar is left out (not ranked on the board; its weights are not reproduced).
7. **Code to Fir.** Copied `tools/t434/rendering.py` and the job script to
   `/scratch/mforooz/t434/leads/rendering/code`, with the existing kit T434C30 for the rest (it has
   `recipe.target_row_by_id`). No new kit: saves 8 minutes and changes nothing it runs.
