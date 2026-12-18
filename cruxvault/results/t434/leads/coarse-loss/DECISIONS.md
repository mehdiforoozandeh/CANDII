# Coarse-scale loss lead: decisions

All dated 2026-12-18. Each entry gives the choice, the options, and the reason.

1. **Reuse the existing multiscale term; do not write a new one.** Options: (a) the existing
   `loss_multiscale` key of `tools/minicandi/losses.py`, (b) a new Poisson term, (c) the Borzoi
   split into total count and shape. The existing key already computes the requested quantity:
   for each block size k it adds the mean Negative Binomial negative log-likelihood of the
   block sums of the observed counts under the summed predicted means. It is off in the base
   run (`run.json` of the base run has no such key). It has tests (`tests/test_minicandi_loss_arms.py`).
   A new term would duplicate it.

2. **Block sizes 8, 40 and 200 bins**, that is, 200 bp, 1 kb and 5 kb at 25 bp per bin. This is the
   brief. A window has 1,024 bins, so it holds 128, 25 and 5 whole blocks; the last 24 bins have
   no 1 kb or 5 kb block.

3. **Dispersion of a sum: the moment-matched size under independence, held fixed for the
   coarse term.** The sum of k bins gets mean S = sum(mu_i) and variance sum(mu_i + mu_i^2/n_i),
   which is the variance of a sum of independent Negative Binomial bins. One Negative Binomial
   with the same mean and variance has size n_pool = S^2 / sum(mu_i^2/n_i) (`pool_nb`). The new
   flag `loss_multiscale_detach_n = true` builds n_pool from the per-bin sizes with the gradient
   stopped. Options: (a) this, (b) the same with the gradient open (the existing behavior),
   (c) a Poisson likelihood of the sum, (d) a separate learned size per scale. Reasons: real
   neighboring bins are positively correlated, so the block sums are more dispersed than
   independence predicts. With the gradient open, the coarse term would lower the per-bin sizes
   to explain that, and so damage the per-bin calibration, which another lead studies. With the
   gradient stopped, the coarse term is a quasi-likelihood for the mean only: its gradient in the
   block mean is (S - Y) / (S (1 + S / n_pool)), which is zero in expectation at the true mean
   for any true dispersion. Poisson (c) has the same property but gives high-count blocks more
   weight than the per-bin term does; (d) adds parameters and a head change. The per-bin
   dispersion stays trained by the per-bin term alone.

4. **One weight for the three scales, new key `loss_multiscale_weight`.** Options: one common
   weight, or one weight per scale. One number is the smallest change and the brief asks for
   one coarse term. The value is in entry 7.

5. **Both new keys are off by default and bit-exact.** `loss_multiscale_weight` defaults to 1.0
   and `loss_multiscale_detach_n` to false; with the defaults the code path adds the same tensors
   in the same order as before. Test: `tests/test_minicandi_multiscale_weight.py` (4 tests).

6. **Replacement agent, review of the first agent's work.** The first agent committed and pushed
   one commit (loss flags, test, probe and scorer tool, job scripts, two recipe copies) and
   submitted no job (`sacct` on Fir, one check, and no `JOBS.tsv`). I read every changed line.
   Kept: all of it. Changed: (a) the scorer tool also writes five measures at block size 1 from
   its own numpy code, a second route to the frozen scorer's values; (b) the training config
   travels to the lead's scratch folder by itself, because its weight is known only after the
   probe and the kit holds code only. The kit of the first agent matched its commit by checksum;
   a new kit holds the changed tool.

