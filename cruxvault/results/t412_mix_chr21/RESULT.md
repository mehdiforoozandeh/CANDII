# t412 C25: does synthetic data help CANDI training on chr21? (exploratory, D3 overridden for this test only)

Label: **exploratory, D3 overridden for this test only** (PI ruling D38, 2026-12-11). Pilot
chromosome chr21 only (D32). The blind board was not scored.

## Design

- Training: the t412 fast loop (`tools/t412/fastloop/run.py`, miniCANDI, `base_config.json`,
  160,000 windows, 1 RTX 2080 Ti), with the new `--chroms chr21`: training windows, the input
  Average and all scores are on chr21 only. The PE hold-out fold (15 experiments) is out of every
  table.
- Arms, 3 seeds each (0, 1, 2), share = synthetic share of training cells (the sampler draws a cell
  uniformly; `synthgen.py merge`):
  - **share 0** (`original_aug`): real training rows and their augmented views (51 real cells).
  - **share 0.10** (`v6r5c25__real_aug_syn_f0.1`): plus 6 synthetic cells, realized share 0.1053.
  - **share 0.30** (`v6r5c25__real_aug_syn_f0.3`): plus 22 synthetic cells, realized share 0.3014.
  - **relabelling bar** (D6; `v3_anchored_labelonly__real_aug_syn_f0.1`): the label-only control
    arm (v3, share 0.1) of `results/t412_share01_control`, retrained here on chr21.
- Synthetic source: generator v6, `tools/t412/priors_v6_r5.json` (D39), allocation
  `tools/t412/fits/allocation.json` (byte-identical to `results/t412_gap/allocation.json`, D19),
  the round-5 recipe of `results/t412_v6_r5/arm_job.sh` (chr21, 2 views, 3 extra assays, 7 arms,
  LIBVAR=fitted, seed 1) with 22 cells: set `/project/compbio-lab/mfa76/t412/synth/v6_r5_c25`.
  The 0.10 table uses the first 6 of the 22 cells. Round 5 failed QC v2 (`results/t412_v6_r5/QC2.md`).
- Metrics, on held-out real chr21 data (eval dir `data/eval/fastloop_chr21`: the sparse validation
  set cut to its 4 chr21 regions, 43 targets, 102 correction pairs; oracle floor recomputed on it):
  the project's headline terms imputation, correction and calibration (gap closed, higher is
  better; `fastloop/README.md`), composite v3, and the fast-loop r_mu_obs (mode F) on the
  validation set (43 targets) and the PE hold-out fold (14 targets).
- Call rule, fixed before any result (`mix_summary.py`): a difference of seed means is "up" or
  "down" when it exceeds 2 seed standard errors (SE = sqrt(sd_a^2/3 + sd_b^2/3)), else "flat".
  Verdict over the two synthetic arms against share 0, on the three headline terms.

## Arm x metric (mean over 3 seeds; sd and range over seeds)

| arm | imputation | correction | calibration | composite_v3 | val r_mu_obs F | hold-out r_mu_obs F |
|---|---|---|---|---|---|---|
| share 0 | 0.4149 (sd 0.0279, range 0.0519) | 0.5670 (sd 0.0970, range 0.1882) | 0.4056 (sd 0.0320, range 0.0627) | 0.4506 (sd 0.0399) | 0.6908 (sd 0.0123) | 0.5412 (sd 0.0138) |
| share 0.10 | 0.3862 (sd 0.0498, range 0.0921) | 0.5839 (sd 0.0457, range 0.0861) | 0.5182 (sd 0.0229, range 0.0456) | 0.4686 (sd 0.0282) | 0.6931 (sd 0.0072) | 0.5466 (sd 0.0177) |
| share 0.30 | 0.3800 (sd 0.0193, range 0.0352) | 0.5397 (sd 0.0255, range 0.0493) | 0.4633 (sd 0.0281, range 0.0557) | 0.4407 (sd 0.0074) | 0.6971 (sd 0.0055) | 0.5191 (sd 0.0231) |
| relabelling bar | 0.4182 (sd 0.0241, range 0.0459) | 0.6192 (sd 0.0497, range 0.0955) | 0.3784 (sd 0.0499, range 0.0995) | 0.4585 (sd 0.0249) | 0.6877 (sd 0.0127) | 0.5851 (sd 0.0297) |

Noise floor: the seed range of share 0 is 0.052 (imputation), 0.188 (correction) and 0.063
(calibration). Only 4 chr21 regions are scored, so these terms are noisier than on 3 chromosomes.

Differences of seed means against share 0 [seed SE], call:

| arm | imputation | correction | calibration | composite_v3 | val r | hold-out r |
|---|---|---|---|---|---|---|
| share 0.10 | -0.029 [0.033] flat | +0.017 [0.062] flat | **+0.113 [0.023] up** | +0.018 [0.028] flat | +0.002 [0.008] flat | +0.005 [0.013] flat |
| share 0.30 | -0.035 [0.020] flat | -0.027 [0.058] flat | **+0.058 [0.025] up** | -0.010 [0.023] flat | +0.006 [0.008] flat | -0.022 [0.016] flat |
| relabelling bar | +0.003 [0.021] flat | +0.052 [0.063] flat | -0.027 [0.034] flat | +0.008 [0.027] flat | -0.003 [0.010] flat | +0.044 [0.019] up |

Paired r_mu_obs (per target, seeds averaged, median difference, 95 % bootstrap over targets;
`paired_*.txt`): against share 0, share 0.10 is +0.0048 [-0.0201, +0.0219] on the hold-out and
-0.0033 [-0.0091, +0.0104] on val; share 0.30 is -0.0163 [-0.0272, +0.0097] and
-0.0025 [-0.0104, +0.0100].

## Comparison with the relabelling bar (D6)

D6 asks a synthetic set to beat the relabelling arm at share 0.1 on the hold-out and on val. On
chr21, share 0.10 ties the bar: hold-out +0.0001 [-0.0236, +0.0132] (7/14 wins), val +0.0039
[-0.0062, +0.0164]. Share 0.30 loses to the bar on the hold-out, -0.0237 [-0.0591, -0.0011]
(3/14 wins), and on imputation (-0.038 [0.018]) and correction (-0.080 [0.032]). Both synthetic
arms beat the bar on calibration (+0.140 [0.032] and +0.085 [0.033]). The bar is not cleared.
The bar itself is weaker on chr21 than on 3 chromosomes: against share 0 its hold-out paired
difference is +0.0075 [-0.0119, +0.0605] here, against +0.0318 [+0.0194, +0.0429] in
`results/t412_share01_control`.

## Reading

Synthetic data at either share raised calibration (the uncertainty gap closed) beyond 2 seed SE,
with the larger gain at 0.10. Imputation fell by about 0.03 at both shares, inside 2 SE.
Correction and the r_mu_obs metrics did not move beyond their seed noise. At 0.30 the hold-out
r_mu_obs and the D6 comparison got worse. The pre-registered rule gives "helps", carried by
calibration alone; the composite did not move. With 3 seeds and 4 scored regions this is a
pilot-scale signal, not evidence for the paper.

## Provenance (Solar)

- Code: `/project/compbio-lab/mfa76/t412/code_v6_C25` (VERSION 64525bcc; probe trained at 2a06fb82,
  same training code).
- Jobs: eval dir 513584; set generation and merge 513585; probe (share 0, seed 0, GPU, with GPU
  headline kept as `run/headline_gpu`) 513586; CPU headline of the probe 513633 (equal to the GPU
  headline to 1e-6). Training (GPU, `--skip-headline`) / headline (CPU, `mix_job.sh headline`):
  share 0 seeds 1, 2: 513611/513612, 513613/513614; share 0.10 seeds 0, 1, 2:
  513615/513616, 513621/513622, 513627/513628; share 0.30: 513617/513618, 513623/513624,
  513629/513630; bar: 513619/513620, 513625/513626, 513631/513632. Job 513610 was cancelled
  before it ran (wrong headline path).
- Cost: 6.33 GPU-h and 145.7 CPU-h (sacct ElapsedRaw x AllocCPUS over the jobs above).
- Runs: `/project/compbio-lab/mfa76/t412/fastloop_chr21/runs/<arm>/seed<k>`.

Verdict: helps
