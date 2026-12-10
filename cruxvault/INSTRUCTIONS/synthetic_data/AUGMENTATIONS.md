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

Pending: Solar Slurm array 513298 (12 checkpoints, chr21) was running on 2026-12-10. The verdict line goes here once `cruxvault/results/t412_relabel_response/runall.sh` has run.
