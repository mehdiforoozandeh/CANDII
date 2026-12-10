# Register of training-set additions (t412)

This register lists every addition to the real EIC training rows that a t412 training arm uses,
and says what each addition contains. It has three categories:

1. **Augmentation of real tracks.** Real EIC reads or tracks, transformed or relabelled. Under D23
   these are augmentations. They are not synthetic data.
2. **Planted-biology synthetic (v3, label variation only).** D25 puts the label-only control arm
   in this category of its own. It is outside the Average framework of the v4 to v6 generators.
   It is the bar that the v6 generator must beat.
3. **Synthetic data.** Tracks that a generator simulates (the Average framework, v4 to v6). They
   are registered in `GENERATOR.md` and `FAST_LOOP.md`, not here.

All arms use EIC data only. The 15 paired-end fold experiments (`tools/t412/pefold_exclude.txt`)
are excluded from every arm.

## Category 1: augmentation of real tracks (D23)

| addition | what it contains | where | status |
|---|---|---|---|
| knob views (the "aug" of `original_aug`) | Views made from the reads of a real training row: depth 0.50 / 0.25 / 0.125, nodedup, MAPQ 0, read-length crop, single-end. Each view keeps the parent's biology and has its own, true covariate labels. | `fastloop/runs/original_aug/seed{0..5}/tables/eic_v1_3_2_c3` (Solar, `/project/compbio-lab/mfa76/t412`) | in use: the baseline arm `original_aug` |
| relabelled real tracks | Real tracks with synthetic covariate labels (D23). No t412 arm contains them at present. | none | not built |
| transformed real tracks | Real EIC tracks passed through validated covariate transforms (D17, comparison arm). | none yet | planned (D17) |

## Category 2: planted-biology synthetic (v3, label variation only)

| arm | what it contains | table | result |
|---|---|---|---|
| label-only control arm (v3, share 0.1), `v3_anchored_labelonly__real_aug_syn_f0.1` | Real training rows and their knob views (category 1), plus version-3 anchored planted-biology synthetic tracks generated with label-only priors (`priors_map.py --label-only`), at a synthetic window share of 0.1. Every per-view and per-lab shape variation of those tracks is zeroed, so the views of one synthetic track differ only in their covariate labels and in the read-length / run-type mappability those labels imply (`tools/t412/SYNTHGEN.md`, "Shape variation and the label-only control"). It is not real tracks with synthetic labels. | `/project/compbio-lab/mfa76/t412/data/arms/v3_anchored_labelonly__real_aug_syn_f0.1/tables/tables/eic_v1_3_2_c3_real_aug_syn` (Solar); checkpoints `fastloop/runs/v3_anchored_labelonly__real_aug_syn_f0.1/seed{0..5}/run/ckpt.pt` | Hold-out `r_mu_obs` +0.032 [+0.019, +0.043] against `original_aug`, 6 seeds (D6; `cruxvault/results/t412_share01_control`). Covariate-response test: `cruxvault/results/t412_relabel_response/RESULT.md` (see below). |

Naming against D23: the PI settled it in D25 (2026-12-10). The arm is registered in category 2,
not as relabelling and not as synthetic data of the Average framework.

### Covariate-response test of the label-only control arm

Run: Solar Slurm array 513298 (12 checkpoints: 6 seeds per arm, chr21, one 2080 Ti each,
about 16 min each), code sha c23ab865. Result: `cruxvault/results/t412_relabel_response/RESULT.md`.

- Read length (crop 36 and crop 50; 11 pairs, 6 experiments): both arms already respond.
  Pearson r of the predicted and real response is +0.751 [+0.603, +0.883] for the label-only
  arm and +0.752 [+0.480, +0.907] for `original_aug`. The r difference is -0.001
  [-0.155, +0.169]. The gain_none difference is +0.021 [+0.001, +0.042]. That interval lies
  just above 0, but it is the same size as the 3-seed noise floor of `original_aug` (+0.019
  [-0.010, +0.045]), and it rests on 6 experiments.
- Positive controls (35 experiments each): MAPQ 0 r = +0.976 (label-only) and +0.981
  (`original_aug`), so the test detects a response. For depth, nodedup and MAPQ 0, no arm
  difference has an interval above 0 on both metrics.

Verdict: mixed. The label-only arm does not add a read-length response beyond the baseline
that is clearly larger than seed noise.
