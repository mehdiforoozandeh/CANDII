# Max's measurement-model head against miniCANDI: per-axis result

Deck: https://claude.ai/artifact/XWDU6ANsZHvD1JhpzbtQqx (source `presentations/q98/`, built from `summary.json` in this folder).

## Design

- Both arms use the same U-Net, recipe, data (eic_v1_3 extension counts), 20,000 steps, 160,000 windows and 993,615 trained parameters. The head is the only difference. Max's head has no trained weight.
- miniCANDI uses the three seeds of the extension-counts retrain. Max's head uses three new seeds.
- Scoring uses the 256-region same-view confirmation set: 43 imputation targets and 102 correction pairs.
- A difference counts when the gap between seed means exceeds 2× the larger seed standard deviation (sample SD). A smaller gap is below the noise floor.

## Result (seed mean ± SD; Max's head minus miniCANDI)

| axis | metric | miniCANDI | Max's head | change | verdict |
|---|---|---|---|---|---|
| imputation | specific variance recovered above noise (up) | 0.508 ± 0.009 | 0.504 ± 0.011 | −0.8% | below noise floor |
| imputation | specific correlation (up) | 0.371 ± 0.002 | 0.370 ± 0.004 | −0.3% | below noise floor |
| imputation | count CRPS (down) | 1.292 ± 0.040 | 1.239 ± 0.022 | −4.1% | below noise floor |
| imputation | of which oracle-scaled | 1.210 ± 0.011 | 1.221 ± 0.018 | +0.9% | below noise floor |
| imputation | of which scale error | 0.082 ± 0.030 | 0.018 ± 0.005 | −78% | **Max better** |
| imputation | CRPS skill over position average (up) | 0.271 ± 0.040 | 0.324 ± 0.022 | +20% | below noise floor |
| correction | gap closed over depth-only rescaling (up) | 3.054 ± 0.198 | 3.144 ± 0.095 | +2.9% | below noise floor |
| correction | correction CRPS (down) | 0.807 ± 0.013 | 0.800 ± 0.004 | −0.9% | below noise floor |
| correction | of which oracle-scaled | 0.787 ± 0.010 | 0.788 ± 0.008 | +0.1% | below noise floor |
| correction | of which scale error | 0.020 ± 0.004 | 0.012 ± 0.005 | −40% | below noise floor |
| correction | gap closed on subset pairs (up) | 1.672 ± 0.039 | 1.696 ± 0.022 | +1.4% | below noise floor |
| correction | depth-law error, absolute log2 (down) | 0.195 ± 0.035 | 0.124 ± 0.003 | −36% | **Max better** |
| calibration | PIT deviation, pooled (down) | 0.043 ± 0.007 | 0.032 ± 0.009 | −25% | below noise floor |
| calibration | PIT deviation, worst stratum (down) | 0.099 ± 0.002 | 0.092 ± 0.004 | −6.7% | below noise floor |
| calibration | predicted over replicate variance (≥ 1, closer to 1 better) | 4.24 ± 0.45 | 2.36 ± 0.19 | −44% | **Max better** |

Correction CRPS references: depth-only rescaling 1.030; pseudoreplicate floor 0.935. Every seed of both arms scores below both.

## Reading

- Imputation: no headline metric moved. The count CRPS scale error fell 78%, and the oracle-scaled part did not move. So the head fixes the overall count scale and leaves the shape of the prediction unchanged.
- Correction: the depth-law error fell 36%. The other three headline metrics stayed below the noise floor.
- Calibration: the predictive variance is less over-wide (4.24 → 2.36 times the replicate variance, both still ≥ 1). The PIT deviations fell but stayed below the noise floor.
- No metric became worse beyond the noise floor.
- Limitations: (1) three seeds per arm, so the noise floor is itself uncertain; (2) one recipe and one confirmation set; (3) blind tracks were not scored. Blind scoring of a candidate goes through the blind-gap session.
