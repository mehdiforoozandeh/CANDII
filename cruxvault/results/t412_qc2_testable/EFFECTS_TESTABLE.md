# QC v2 covariate effects: testable strata only (D35)

## Rule

Every real and synthetic pair carries a run-type stratum: the parent's `run_type`. The real 5-95 % ranges are built per (effect, assay class, run type) stratum from the real training pairs. A synthetic pair is compared only with real pairs of its own stratum. A stratum with fewer than 15 real training pairs, or fewer than 3 synthetic pairs, is "not testable": its pairs never pass or fail. An effect passes when every testable stratum passes, fails when one fails, and is "not testable" when no stratum is testable. Read length is not a stratum: the scorer does not stratify by it.

Minimum count: 15 real training pairs. Reason: the calibration curve (`min_real_curve.py`, `min_real_curve.json`). It subsamples n training pairs of each stratum with at least 3 val pairs (12 strata), 200 draws per n, builds the ranges from the subset and scores the val pairs as if synthetic. 15 is the smallest n from which the mean held-out pass rate stays at or above 0.9 (D30):

| n real pairs | strata | held-out pass rate |
|---|---|---|
| 3 | 12 | 0.000 |
| 5 | 12 | 0.081 |
| 8 | 12 | 0.425 |
| 10 | 12 | 0.613 |
| 12 | 11 | 0.817 |
| 13 | 11 | 0.849 |
| 14 | 11 | 0.888 |
| 15 | 11 | 0.922 |
| 16 | 10 | 0.939 |
| 20 | 10 | 0.965 |
| 30 | 10 | 0.997 |
| 40 | 10 | 1.000 |
| 66 | 10 | 1.000 |
| 119 | 5 | 1.000 |

The strata in the curve change above n = 10 and n = 15 (the two read-length strata drop out), so the curve above 15 reflects the histone depth, nodedup and mapq0 strata only.

## Calibration (held-out real pairs, Slurm job 513514)

The val pairs scored as a synthetic set pass 1.000 of 11 testable (effect, class, run type) strata (191 val pairs). Band A1 [0.80, 0.97] status: too lax. Single val pair values fall inside their stratum's range at rate 0.889 (nominal 0.90). The old scorer (C15, one stratum per class, minimum 3) passed 0.917 of 12 cells. Its one failing cell (readlen, narrow_histone, 10 training pairs) is below the minimum and is now not testable. The final line uses D30's target (0.9); against band A1 the rate is too lax. With 11 strata, one failing stratum moves the rate by 0.09, so the rate is coarse; the per-pair rate above is the finer check.

| effect | class | run type | train pairs | val pairs | held-out |
|---|---|---|---|---|---|
| depth0.50 | accessibility_atac | paired-ended | 4 | 0 | not testable |
| depth0.50 | accessibility_dnase | mixed | 1 | 0 | not testable |
| depth0.50 | accessibility_dnase | paired-ended | 2 | 0 | not testable |
| depth0.50 | accessibility_dnase | single-ended | 13 | 1 | not testable |
| depth0.50 | broad_histone | single-ended | 66 | 14 | pass |
| depth0.50 | control | paired-ended | 2 | 0 | not testable |
| depth0.50 | control | single-ended | 33 | 1 | not testable |
| depth0.50 | narrow_histone | single-ended | 119 | 20 | pass |
| depth0.25 | accessibility_atac | paired-ended | 4 | 0 | not testable |
| depth0.25 | accessibility_dnase | mixed | 1 | 0 | not testable |
| depth0.25 | accessibility_dnase | paired-ended | 2 | 0 | not testable |
| depth0.25 | accessibility_dnase | single-ended | 13 | 1 | not testable |
| depth0.25 | broad_histone | single-ended | 66 | 14 | pass |
| depth0.25 | control | paired-ended | 2 | 0 | not testable |
| depth0.25 | control | single-ended | 33 | 1 | not testable |
| depth0.25 | narrow_histone | single-ended | 119 | 20 | pass |
| depth0.125 | accessibility_atac | paired-ended | 4 | 0 | not testable |
| depth0.125 | accessibility_dnase | mixed | 1 | 0 | not testable |
| depth0.125 | accessibility_dnase | paired-ended | 2 | 0 | not testable |
| depth0.125 | accessibility_dnase | single-ended | 13 | 1 | not testable |
| depth0.125 | broad_histone | single-ended | 66 | 14 | pass |
| depth0.125 | control | paired-ended | 2 | 0 | not testable |
| depth0.125 | control | single-ended | 33 | 1 | not testable |
| depth0.125 | narrow_histone | single-ended | 119 | 20 | pass |
| nodedup | accessibility_atac | paired-ended | 4 | 0 | not testable |
| nodedup | accessibility_dnase | mixed | 1 | 0 | not testable |
| nodedup | accessibility_dnase | paired-ended | 2 | 0 | not testable |
| nodedup | accessibility_dnase | single-ended | 13 | 1 | not testable |
| nodedup | broad_histone | single-ended | 66 | 14 | pass |
| nodedup | control | paired-ended | 2 | 0 | not testable |
| nodedup | control | single-ended | 33 | 1 | not testable |
| nodedup | narrow_histone | single-ended | 119 | 20 | pass |
| mapq0 | accessibility_dnase | mixed | 1 | 0 | not testable |
| mapq0 | accessibility_dnase | paired-ended | 2 | 0 | not testable |
| mapq0 | accessibility_dnase | single-ended | 13 | 1 | not testable |
| mapq0 | broad_histone | single-ended | 66 | 14 | pass |
| mapq0 | control | paired-ended | 2 | 0 | not testable |
| mapq0 | control | single-ended | 33 | 1 | not testable |
| mapq0 | narrow_histone | single-ended | 119 | 20 | pass |
| readlen | accessibility_atac | paired-ended | 6 | 0 | not testable |
| readlen | broad_histone | single-ended | 15 | 6 | pass |
| readlen | narrow_histone | single-ended | 10 | 5 | not testable |
| runtype | accessibility_atac | paired-ended | 4 | 0 | not testable |
| runtype | accessibility_dnase | mixed | 1 | 0 | not testable |
| runtype | accessibility_dnase | paired-ended | 2 | 0 | not testable |

## Round-4 sets rescored (chr21)

Old = round-4 `qc2_effects.py score` (`../t412_v6_r4/<set>/effects.json`). New = this scorer. Coverage = testable synthetic pairs / all synthetic pairs. Failing statistics are summed over the testable strata (34 statistics per stratum).

| effect | v6_r4 old | v6_r4 new | v6_r4 coverage | v6_r4_s6 old | v6_r4_s6 new | v6_r4_s6 coverage | v6_r4_ctrllv old | v6_r4_ctrllv new | v6_r4_ctrllv coverage |
|---|---|---|---|---|---|---|---|---|---|
| depth0.50 | fail | pass | 171/384 | fail | fail (1 stats) | 169/390 | fail | pass | 171/384 |
| depth0.25 | fail | pass | 171/384 | fail | pass | 169/390 | fail | pass | 171/384 |
| depth0.125 | fail | pass | 171/384 | fail | pass | 169/390 | fail | pass | 171/384 |
| nodedup | fail | fail (37 stats) | 171/384 | fail | fail (32 stats) | 169/390 | fail | fail (34 stats) | 171/384 |
| mapq0 | fail | fail (2 stats) | 171/384 | fail | fail (4 stats) | 169/390 | fail | fail (4 stats) | 171/384 |
| readlen | fail | fail (1 stats) | 44/77 | fail | fail (2 stats) | 50/97 | fail | fail (3 stats) | 44/77 |
| runtype | not testable | not testable | 0/0 | not testable | not testable | 0/0 | not testable | not testable | 0/0 |

Sets: `v6_r4` = default, seed 1; `v6_r4_s6` = default, seed 6; `v6_r4_ctrllv` = control library-variation test arm, seed 1.

### Per stratum (default set v6_r4, seed 1; seed 6 in brackets)

| effect | class | run type | real pairs | syn pairs | status | failing stats |
|---|---|---|---|---|---|---|
| depth0.50 | accessibility_atac | paired-ended | 4 | 4 | not testable [not testable] | 0 [0] |
| depth0.50 | accessibility_dnase | mixed | 1 | 0 | not testable [not testable] | 0 [0] |
| depth0.50 | accessibility_dnase | paired-ended | 2 | 10 | not testable [not testable] | 0 [0] |
| depth0.50 | accessibility_dnase | single-ended | 13 | 10 | not testable [not testable] | 0 [0] |
| depth0.50 | broad_histone | paired-ended | 0 | 84 | not testable [not testable] | 0 [0] |
| depth0.50 | broad_histone | single-ended | 66 | 78 | pass [pass] | 0 [0] |
| depth0.50 | control | paired-ended | 2 | 18 | not testable [not testable] | 0 [0] |
| depth0.50 | control | single-ended | 33 | 18 | pass [fail] | 0 [1] |
| depth0.50 | narrow_histone | paired-ended | 0 | 87 | not testable [not testable] | 0 [0] |
| depth0.50 | narrow_histone | single-ended | 119 | 75 | pass [pass] | 0 [0] |
| depth0.25 | accessibility_atac | paired-ended | 4 | 4 | not testable [not testable] | 0 [0] |
| depth0.25 | accessibility_dnase | mixed | 1 | 0 | not testable [not testable] | 0 [0] |
| depth0.25 | accessibility_dnase | paired-ended | 2 | 10 | not testable [not testable] | 0 [0] |
| depth0.25 | accessibility_dnase | single-ended | 13 | 10 | not testable [not testable] | 0 [0] |
| depth0.25 | broad_histone | paired-ended | 0 | 84 | not testable [not testable] | 0 [0] |
| depth0.25 | broad_histone | single-ended | 66 | 78 | pass [pass] | 0 [0] |
| depth0.25 | control | paired-ended | 2 | 18 | not testable [not testable] | 0 [0] |
| depth0.25 | control | single-ended | 33 | 18 | pass [pass] | 0 [0] |
| depth0.25 | narrow_histone | paired-ended | 0 | 87 | not testable [not testable] | 0 [0] |
| depth0.25 | narrow_histone | single-ended | 119 | 75 | pass [pass] | 0 [0] |
| depth0.125 | accessibility_atac | paired-ended | 4 | 4 | not testable [not testable] | 0 [0] |
| depth0.125 | accessibility_dnase | mixed | 1 | 0 | not testable [not testable] | 0 [0] |
| depth0.125 | accessibility_dnase | paired-ended | 2 | 10 | not testable [not testable] | 0 [0] |
| depth0.125 | accessibility_dnase | single-ended | 13 | 10 | not testable [not testable] | 0 [0] |
| depth0.125 | broad_histone | paired-ended | 0 | 84 | not testable [not testable] | 0 [0] |
| depth0.125 | broad_histone | single-ended | 66 | 78 | pass [pass] | 0 [0] |
| depth0.125 | control | paired-ended | 2 | 18 | not testable [not testable] | 0 [0] |
| depth0.125 | control | single-ended | 33 | 18 | pass [pass] | 0 [0] |
| depth0.125 | narrow_histone | paired-ended | 0 | 87 | not testable [not testable] | 0 [0] |
| depth0.125 | narrow_histone | single-ended | 119 | 75 | pass [pass] | 0 [0] |
| nodedup | accessibility_atac | paired-ended | 4 | 4 | not testable [not testable] | 0 [0] |
| nodedup | accessibility_dnase | mixed | 1 | 0 | not testable [not testable] | 0 [0] |
| nodedup | accessibility_dnase | paired-ended | 2 | 10 | not testable [not testable] | 0 [0] |
| nodedup | accessibility_dnase | single-ended | 13 | 10 | not testable [not testable] | 0 [0] |
| nodedup | broad_histone | paired-ended | 0 | 84 | not testable [not testable] | 0 [0] |
| nodedup | broad_histone | single-ended | 66 | 78 | fail [fail] | 11 [11] |
| nodedup | control | paired-ended | 2 | 18 | not testable [not testable] | 0 [0] |
| nodedup | control | single-ended | 33 | 18 | fail [fail] | 15 [10] |
| nodedup | narrow_histone | paired-ended | 0 | 87 | not testable [not testable] | 0 [0] |
| nodedup | narrow_histone | single-ended | 119 | 75 | fail [fail] | 11 [11] |
| mapq0 | accessibility_atac | paired-ended | 0 | 4 | not testable [not testable] | 0 [0] |
| mapq0 | accessibility_dnase | mixed | 1 | 0 | not testable [not testable] | 0 [0] |
| mapq0 | accessibility_dnase | paired-ended | 2 | 10 | not testable [not testable] | 0 [0] |
| mapq0 | accessibility_dnase | single-ended | 13 | 10 | not testable [not testable] | 0 [0] |
| mapq0 | broad_histone | paired-ended | 0 | 84 | not testable [not testable] | 0 [0] |
| mapq0 | broad_histone | single-ended | 66 | 78 | fail [fail] | 2 [3] |
| mapq0 | control | paired-ended | 2 | 18 | not testable [not testable] | 0 [0] |
| mapq0 | control | single-ended | 33 | 18 | pass [fail] | 0 [1] |
| mapq0 | narrow_histone | paired-ended | 0 | 87 | not testable [not testable] | 0 [0] |
| mapq0 | narrow_histone | single-ended | 119 | 75 | pass [pass] | 0 [0] |
| readlen | accessibility_atac | paired-ended | 6 | 0 | not testable [not testable] | 0 [0] |
| readlen | broad_histone | paired-ended | 0 | 3 | not testable [not testable] | 0 [0] |
| readlen | broad_histone | single-ended | 15 | 44 | fail [fail] | 1 [2] |
| readlen | control | single-ended | 0 | 6 | not testable [not testable] | 0 [0] |
| readlen | narrow_histone | paired-ended | 0 | 6 | not testable [not testable] | 0 [0] |
| readlen | narrow_histone | single-ended | 10 | 18 | not testable [not testable] | 0 [0] |
| runtype | accessibility_atac | paired-ended | 4 | 0 | not testable [not testable] | 0 [0] |
| runtype | accessibility_dnase | mixed | 1 | 0 | not testable [not testable] | 0 [0] |
| runtype | accessibility_dnase | paired-ended | 2 | 0 | not testable [not testable] | 0 [0] |

Calibration: calibrated (1.000)
