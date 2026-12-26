# A diffusion variant of miniCANDI: search for a lead on Solar (2026-12-25)

Branch `exp/t434-diffusion` (cut from `exp/t434-iter-leads`). Solar folder `/project/compbio-lab/mfa76/explore/diffusion`: code in `code/`, runs in `runs/`, scores in `out/`, logs in `logs/`. Jobs are in `JOBS.tsv` beside this file.
Every number in this file is a pilot number: models of 1 M parameters trained on chr1 for 64,000 windows, scored on sampled windows of chr21, 45 validation targets, dataset version eic_v1_7_acc34of34. No blind track was read. No number here is a board number.

## 0. Expectation, written before any result (2026-12-25)

Terms.
- Plain model: the pilot miniCANDI of `tools/minicandi/mm_head.py`, one forward pass.
- Corrupted target: a noised copy of the track that the model must predict, given to the model as an input. In training it is made from the TRUE target. This is the difference from the self-conditioning arms of `../iter/LEADS.md`, which fed back the model's own prediction.
- Noise level: a number in [0, 1] that says how much of the target the corrupted copy still holds. At the "nothing" end the model is the plain model.
- Sampler: the loop at inference that starts from "nothing", predicts, draws a less-corrupted copy from the prediction, and repeats for K steps. S is the number of independent sampler runs that are averaged.
- Teacher-forced pass: one pass at inference that reads a corrupted copy of the TRUE target. It is a diagnostic only; it is never a challenge entry, because it reads the answer.

Three forms, cheapest first. All three keep the trunk, the negative-binomial output and the loss.
1. Count-thinning diffusion (an absorbing-state diffusion on counts). The corrupted target is a binomial thinning of the target's counts with keep rate p. It enters through the model's normal count input at depth p times the target's depth. The model predicts the reads that were not kept. No parameter is added.
2. Bin-unmasking diffusion (an absorbing-state diffusion on bins). A share of the target's bins is revealed with true counts, and the model predicts the hidden bins. The sampler reveals bins in K groups, each with counts drawn from the prediction. No parameter is added.
3. Gaussian diffusion on log1p of the counts. The corrupted target is `a(t) x0 + s(t) noise`, read through 3 extra input channels per track (one linear map, zero at the start). The model predicts the clean counts with the negative-binomial likelihood.
Diffusion in the latent space of the model was not chosen as one of the three: it needs a second network and a trained latent, so it reuses the least of the trunk.

Expectations.
- E1 (the single pass of a diffusion-trained model, at the "nothing" end). I expect it to equal the plain model within the resolution (0.018 NLL for 2-seed means). A loss is possible, because half of the imputation targets of each batch become denoising targets. A gain would mean that the denoising task is a useful auxiliary task.
- E2 (the sampler against the single pass of the same checkpoint). I expect no gain on NLL or on correlation with the mean of S samples. Reason: the challenge metrics score the conditional mean. A sampler draws from the model's own conditional distribution, so the average of its samples estimates the same conditional mean as the single pass, with added sampling noise. A gain is possible only where the single pass is not self-consistent.
- E3 (what a sampler could buy). One sample (S = 1) has realistic peak heights, where the mean is smooth. So I expect a single sample to be worse on NLL, on mean squared error and on correlation over all bins, and I test whether it is better on the mean squared error of the top 1% of observed bins (the challenge's peak-restricted family).
- E4 (the degenerate case). With strong conditioning the model can ignore the corrupted target. I measure the teacher-forced gain at each noise level: the NLL with the corrupted true target minus the NLL of the plain pass on the same bins. If the gain is zero the model ignores the channel. I expect a clear gain for count thinning (it is the denoising task) and for bin unmasking (neighbouring bins are informative).
- E5 (denoising). Count thinning at keep rate 0.5 is the denoising proxy of `iter_pilot.py --task denoise`. The pilot plain model was never trained on it (NLL about 1.44), and a model trained with read-disjoint halves reached about 0.96 (LEADS.md R2c). I expect the count-thinning model to be near 0.96 in one pass. That is a gain over the pilot plain model and not over the full recipe, which already trains on halves.

The bar for a lead: better than the plain model at equal training compute (64,000 windows, one pass per training step) by more than the resolution, on 6 seeds, on NLL or on the aggregate challenge rank. Inference cost is reported separately: a sampler costs S x (K + 1) passes.
