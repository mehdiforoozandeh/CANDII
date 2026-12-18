# Decisions of the masking lead

Each entry: the choice, the options, the reason, the date.

1. **2026-12-18. Verified the mask code and the arithmetic before any compute.** The training mask
   is `mask_scheme: uniform` (default; the base run's `run.json` sets no mask key): p ~ U(0.2, 0.8)
   per window, each track of the cell (assays and the control) masked whole with p
   (`tools/minicandi/dataset.py`, `_masked_set`), and `plan()` unmasks one track when all are
   masked. P(exactly one of n masked) = 0.137 (n = 6), 0.030 (12), 0.0073 (18), 0.0015 (25);
   P(at most one) = 0.0085 (18) and 0.0016 (25), which are the figures of ROOM.md. The board task
   is "exactly one hidden", so the brief's 0.9% and 0.2% are the "at most one" figures; the exact
   task is 0.73% and 0.15%.

2. **2026-12-18. Step 1 design: a window sample, not full chromosomes.** Options: (a) full pilot
   chromosomes per configuration (about 1 CPU-h per prediction, about 300 CPU-h for 21 targets
   and 15 configurations); (b) a fixed random sample of 1,000 windows of 1,024 bins spread over
   chr1, chr8 and chr21 (never a prefix), centre 512 bins scored. Chose (b): it fits the 25 CPU-h
   share of the cap, and every configuration sees the same windows, so the comparison is paired.

3. **2026-12-18. Step 1 measures.** The model's own count prediction (`mu`, `n` at the target's own
   request, as `minicandi/predict.py` does) against the observed target counts: negative binomial
   negative log-likelihood per bin (the training objective), Pearson correlation at 25 bp and at
   800 bp (32 bins pooled), and Pearson of log(1 + pooled counts). The board's signal conversion is
   not used in step 1; it is monotone per target and the question is whether more inputs help the
   model at all.

4. **2026-12-18. Step 1 configurations.** All visible; 75%, 50% and 25% of the input assays, 4
   random subsets each (seeded by the track name, the same subsets for every seed); the Roadmap
   core marks only (H3K4me3, H3K4me1, H3K27ac, H3K27me3, H3K9me3, H3K36me3, DNase-seq) among the
   visible ones; none (control and cross-cell mean only). The control and the cross-cell mean input
   are always kept. Thinning is by assay. Targets: the 21 validation experiments in cell types with
   more than 12 training assays (`../../room_diag/availability_noceil_w0.625.tsv`).

5. **2026-12-18. The leave-one mixture is a new mask scheme `leave_one` behind `mask_scheme`
   (default `uniform`, unchanged).** With probability `mask_loo_prob` exactly one non-control track
   is masked (drawn uniformly) and every other track stays visible; otherwise the uniform scheme
   runs. Test: `tests/test_minicandi_mask_leave_one.py` (the default plans keep the reference
   digest of the code before any scheme).

6. **2026-12-18. Mixture probability q = 0.25, chosen on the training table only**
   (`mixture_choice.py`, `mixture_choice.tsv`). Options 0.1, 0.25, 0.5. Under the current mask the
   average training window is the board task with probability 0.23 (51 training cell types, drawn
   uniformly), but only 0.004 in the 6 cell types with more than 12 assays. q = 0.25 lifts every
   cell-type size to at least the current average (0.25 in the richest bin), while 75% of windows
   keep the current mask and the masked tracks per window fall only from 2.78 to 2.34 (16%). q = 0.1
   leaves rich cell types at 0.10; q = 0.5 removes a third of the imputation targets per window,
   which risks the sparse cell types where the model is strong.
