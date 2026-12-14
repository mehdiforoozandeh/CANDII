# t434 C8: validation cores on the pilot chromosomes

Written by `runall.sh`. Run `base_mm_nd_trainonly` (train-only base, Max's head), seeds 0, 1, 2; 43 validation targets (`targets.tsv`; C34M02 and C50M02 have no target row in tables `eic_v1_3`); chr1, chr8, chr21; store Fir `/scratch/mforooz/t434/cores` (plan I2).

## Probe (task 0, C02M22, H3K4me3, count and control pass; existing Max-head seed 0 of runs_t408)

| CPUs | job | state | elapsed (s) | CPU-h | MaxRSS |
|---|---|---|---|---|---|
| 8 | 10528171_0 | COMPLETED | 1705 | 3.789 | 5698548K |
| 4 | 10528277_0 | COMPLETED | 1697 | 1.886 | 5321052K |
| 2 | 10528296_0 | COMPLETED | 1839 | 1.022 | 5104872K |

- chosen_cpus: 2
- probe_cpu_h: 1.022
- projection_cpu_h: 131.8
- available_cpu_h: 437.3

## Units check: core against a direct count prediction

The 8-CPU probe's core of C02M22, rendered by the head's own `render_nb` from mu0 = core x T x d / G_BP, against C6's direct count prediction of the same run, target and request (Fir `/scratch/mforooz/t434/proxy/pred/counts/C02M22.h5`, stored as float16, so 4.9e-4 bounds the relative difference). Target: `{"track": "C02M22", "measurement_id": "ENCSR234YIU.pooled.uniform.base", "T": 22286018.25464327, "d": 190.0, "dedup_active": true, "nd_per_tag": 0.9999998090891239}`.

| chrom | mu_bins | mu_max_rel | mu_median_rel | mu_f16_equal | n_bins | n_max_rel | n_median_rel | n_f16_equal |
|---|---|---|---|---|---|---|---|---|
| chr1 | 9958256 | 0.0004883525543435407 | 0.0001707713039052071 | 0.9999409535163587 | 9958256 | 0.000488246877113907 | 0.00017107469958422845 | 0.9999424598042067 |
| chr8 | 5805545 | 0.0004882895470752491 | 0.0001698834423604769 | 0.9999376458196431 | 5805545 | 0.00048826168146232085 | 0.00017126102615834063 | 0.999933684089952 |
| chr21 | 1868399 | 0.00048747264084081365 | 0.00017110996146184156 | 0.9999314921491609 | 1868399 | 0.0004882881805823303 | 0.00017457278029722474 | 0.99994968954704 |
| all | 17632200 | 0.0004883525543435407 | 0.0001704985546302949 | 0.9999388618550152 | 17632200 | 0.0004882881805823303 | 0.0001715567962639367 | 0.9999403364299406 |

## Store

| store | finished tracks (.h5.done) |
|---|---|
| rcp_combo_w2x_unet_ext_mm/seed0/val | 1 |
| base_mm_nd_trainonly/seed0/val | 0 |
| base_mm_nd_trainonly/seed1/val | 0 |
| base_mm_nd_trainonly/seed2/val | 0 |
| base_mm_nd_trainonly/ens_arithmetic/val | 0 |
| base_mm_nd_trainonly/ens_geometric/val | 0 |

## Jobs (JOBS.tsv)

| name | job id | array | CPUs | time | cap CPU-h |
|---|---|---|---|---|---|
| t434_core_rcp_combo_w2x_unet_ext_mm_s0_val_probe8 | 10528171 | 0 | 8 | 3:00:00 | 24 |
| t434_coreprogress_rcp_combo_w2x_unet_ext_mm_val_probe8 | 10528176 | - | 1 | 0:40:00 | 1 |
| t434_core_rcp_combo_w2x_unet_ext_mm_s0_val_probe4 | 10528277 | 0 | 4 | 3:00:00 | 12 |
| t434_core_rcp_combo_w2x_unet_ext_mm_s0_val_probe2 | 10528296 | 0 | 2 | 4:00:00 | 8 |
| t434_core_base_mm_nd_trainonly_s0_val | 10531016 | 0-42%12 | 2 | 1:00:58 | 52 |
| t434_core_base_mm_nd_trainonly_s1_val | 10531018 | 0-42%12 | 2 | 1:00:58 | 52 |
| t434_core_base_mm_nd_trainonly_s2_val | 10531019 | 0-42%12 | 2 | 1:00:58 | 52 |
| t434_coremean_base_mm_nd_trainonly_arithmetic_val | 10531021 | - | 2 | 1:00:00 | 2 |
| t434_coremean_base_mm_nd_trainonly_geometric_val | 10531073 | - | 2 | 1:00:00 | 2 |
| t434_coreprogress_base_mm_nd_trainonly_val | 10531076 | - | 1 | 0:40:00 | 1 |
