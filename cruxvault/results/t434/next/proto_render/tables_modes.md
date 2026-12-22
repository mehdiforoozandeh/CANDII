## M1. Count space against signal space (recipe v2 cores, 45 validation experiments)

Geometric mean over the experiments of the group. Count space: the core's count mean at the recorded processing (no tag cap) against the experiment's own count table. Signal space: recipe v2 against the official signal track.

| rendering | source | group | n | count: whole track | count: top 1 % | count: model / data at the model's top 1 % | signal: whole track | signal: top 1 % | signal top 1 %: min | max |
|---|---|---|---|---|---|---|---|---|---|---|
| model alone | ens | all | 31 | 0.99 | 0.73 | 0.98 | 0.78 | 0.53 | 0.11 | 2.77 |
| model alone | ens | narrow histone | 15 | 1.02 | 0.79 | 0.97 | 0.90 | 0.66 | 0.21 | 2.77 |
| model alone | ens | broad histone | 13 | 0.96 | 0.59 | 0.91 | 0.71 | 0.41 | 0.11 | 1.11 |
| model alone | ens | accessibility | 3 | 0.97 | 1.21 | 1.47 | 0.54 | 0.57 | 0.22 | 2.22 |
| model alone | seed0 | all | 31 | 0.98 | 0.73 | 0.98 | 0.76 | 0.52 | 0.10 | 2.80 |
| model alone | seed0 | narrow histone | 15 | 1.00 | 0.79 | 0.97 | 0.88 | 0.64 | 0.17 | 2.80 |
| model alone | seed0 | broad histone | 13 | 0.96 | 0.58 | 0.89 | 0.70 | 0.40 | 0.10 | 1.23 |
| model alone | seed0 | accessibility | 3 | 0.95 | 1.28 | 1.55 | 0.53 | 0.59 | 0.24 | 2.30 |
| model alone | seed1 | all | 31 | 1.00 | 0.77 | 1.06 | 0.81 | 0.58 | 0.13 | 3.05 |
| model alone | seed1 | narrow histone | 15 | 1.02 | 0.84 | 1.03 | 0.93 | 0.72 | 0.18 | 3.05 |
| model alone | seed1 | broad histone | 13 | 0.98 | 0.63 | 1.01 | 0.76 | 0.45 | 0.13 | 1.15 |
| model alone | seed1 | accessibility | 3 | 1.01 | 1.25 | 1.51 | 0.55 | 0.56 | 0.23 | 2.22 |
| model alone | seed2 | all | 31 | 1.00 | 0.69 | 0.93 | 0.77 | 0.49 | 0.10 | 2.70 |
| model alone | seed2 | narrow histone | 15 | 1.05 | 0.74 | 0.92 | 0.92 | 0.62 | 0.20 | 2.70 |
| model alone | seed2 | broad histone | 13 | 0.95 | 0.56 | 0.87 | 0.69 | 0.37 | 0.10 | 0.96 |
| model alone | seed2 | accessibility | 3 | 0.93 | 1.11 | 1.39 | 0.53 | 0.58 | 0.22 | 2.19 |
| blend, model share 0.25 | ens | all | 31 | 0.99 | 0.69 | 0.90 | 0.76 | 0.50 | 0.10 | 2.14 |
| blend, model share 0.25 | ens | narrow histone | 15 | 1.02 | 0.78 | 0.93 | 0.88 | 0.65 | 0.28 | 2.14 |
| blend, model share 0.25 | ens | broad histone | 13 | 0.96 | 0.57 | 0.85 | 0.72 | 0.38 | 0.10 | 1.00 |
| blend, model share 0.25 | ens | accessibility | 3 | 0.95 | 0.94 | 1.08 | 0.44 | 0.38 | 0.15 | 0.98 |
| blend, model share 0.25 | seed0 | all | 31 | 0.97 | 0.69 | 0.89 | 0.73 | 0.48 | 0.10 | 2.05 |
| blend, model share 0.25 | seed0 | narrow histone | 15 | 0.99 | 0.77 | 0.91 | 0.85 | 0.62 | 0.25 | 2.05 |
| blend, model share 0.25 | seed0 | broad histone | 13 | 0.95 | 0.56 | 0.83 | 0.70 | 0.38 | 0.10 | 1.06 |
| blend, model share 0.25 | seed0 | accessibility | 3 | 0.93 | 0.95 | 1.09 | 0.44 | 0.38 | 0.15 | 0.96 |
| blend, model share 0.25 | seed1 | all | 31 | 0.99 | 0.71 | 0.92 | 0.78 | 0.51 | 0.11 | 2.09 |
| blend, model share 0.25 | seed1 | narrow histone | 15 | 1.01 | 0.79 | 0.93 | 0.88 | 0.66 | 0.24 | 2.09 |
| blend, model share 0.25 | seed1 | broad histone | 13 | 0.97 | 0.58 | 0.87 | 0.76 | 0.40 | 0.11 | 1.04 |
| blend, model share 0.25 | seed1 | accessibility | 3 | 0.99 | 0.97 | 1.12 | 0.46 | 0.39 | 0.16 | 1.05 |
| blend, model share 0.25 | seed2 | all | 31 | 0.99 | 0.68 | 0.89 | 0.77 | 0.49 | 0.10 | 2.27 |
| blend, model share 0.25 | seed2 | narrow histone | 15 | 1.04 | 0.78 | 0.92 | 0.92 | 0.68 | 0.31 | 2.27 |
| blend, model share 0.25 | seed2 | broad histone | 13 | 0.95 | 0.56 | 0.83 | 0.71 | 0.37 | 0.10 | 0.91 |
| blend, model share 0.25 | seed2 | accessibility | 3 | 0.91 | 0.88 | 1.02 | 0.43 | 0.36 | 0.14 | 0.92 |

NB size of the 3-seed-mean core, median per experiment: median 5.532, range 3.393 to 9.813.

## M2. Every rendering variant against recipe v2

Primary = mean log(mse of the variant / mse of recipe v2), same source and blend. Signal ratios: geometric mean of rendered / measured.

| rendering | variant | group | n | seed 0 | seed 1 | seed 2 | 3-seed mean | noise floor | verdict | d_r | matched | experiments better | signal: top 1 % | signal: whole track |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| blend, model share 0.25 | recipe v2 (score of the mean) | all | 31 | +0.000 | +0.000 | +0.000 | +0.000 | 0.018 | reference | +0.0000 | +0.000 | 0 of 31 | 0.50 | 0.76 |
| blend, model share 0.25 | recipe v2 (score of the mean) | narrow histone | 15 | +0.000 | +0.000 | +0.000 | +0.000 | 0.024 | reference | +0.0000 | +0.000 | 0 of 15 | 0.65 | 0.88 |
| blend, model share 0.25 | recipe v2 (score of the mean) | broad histone | 13 | +0.000 | +0.000 | +0.000 | +0.000 | 0.022 | reference | +0.0000 | +0.000 | 0 of 13 | 0.38 | 0.72 |
| blend, model share 0.25 | recipe v2 (score of the mean) | accessibility | 3 | +0.000 | +0.000 | +0.000 | +0.000 | 0.016 | reference | +0.0000 | +0.000 | 0 of 3 | 0.38 | 0.44 |
| blend, model share 0.25 | expectation over the NB | all | 31 | +0.029 | +0.054 | +0.032 | +0.038 | 0.027 | worse | +0.0048 | +0.001 | 15 of 31 | 0.64 | 1.23 |
| blend, model share 0.25 | expectation over the NB | narrow histone | 15 | +0.068 | +0.099 | +0.080 | +0.081 | 0.031 | worse | -0.0036 | +0.018 | 5 of 15 | 0.83 | 1.39 |
| blend, model share 0.25 | expectation over the NB | broad histone | 13 | +0.013 | +0.043 | +0.011 | +0.021 | 0.036 | tie | +0.0097 | -0.005 | 7 of 13 | 0.50 | 1.20 |
| blend, model share 0.25 | expectation over the NB | accessibility | 3 | -0.090 | -0.118 | -0.111 | -0.102 | 0.029 | better | +0.0257 | -0.060 | 3 of 3 | 0.55 | 0.76 |
| blend, model share 0.25 | expectation, Poisson noise only | all | 31 | n/a | n/a | n/a | +0.014 | 0.018 | tie | +0.0005 | +0.014 | 17 of 31 | 0.56 | 1.14 |
| blend, model share 0.25 | expectation, Poisson noise only | narrow histone | 15 | n/a | n/a | n/a | +0.031 | 0.024 | worse | -0.0068 | +0.028 | 6 of 15 | 0.72 | 1.30 |
| blend, model share 0.25 | expectation, Poisson noise only | broad histone | 13 | n/a | n/a | n/a | +0.001 | 0.022 | tie | +0.0098 | -0.002 | 8 of 13 | 0.45 | 1.13 |
| blend, model share 0.25 | expectation, Poisson noise only | accessibility | 3 | n/a | n/a | n/a | -0.008 | 0.016 | tie | -0.0027 | +0.013 | 3 of 3 | 0.40 | 0.62 |
| blend, model share 0.25 | no tag cap | all | 31 | +0.184 | +0.244 | +0.164 | +0.198 | 0.083 | worse | -0.0002 | -0.008 | 9 of 31 | 0.76 | 0.88 |
| blend, model share 0.25 | no tag cap | narrow histone | 15 | +0.110 | +0.138 | +0.103 | +0.118 | 0.037 | worse | +0.0021 | -0.007 | 4 of 15 | 0.81 | 0.95 |
| blend, model share 0.25 | no tag cap | broad histone | 13 | +0.258 | +0.351 | +0.229 | +0.279 | 0.128 | worse | -0.0031 | -0.009 | 4 of 13 | 0.64 | 0.79 |
| blend, model share 0.25 | no tag cap | accessibility | 3 | +0.232 | +0.312 | +0.192 | +0.246 | 0.123 | worse | +0.0009 | -0.006 | 1 of 3 | 1.10 | 0.93 |
| blend, model share 0.25 | no tag cap, expectation | all | 31 | n/a | n/a | n/a | +0.392 | 0.018 | worse | +0.0045 | -0.007 | 12 of 31 | 0.98 | 1.42 |
| blend, model share 0.25 | no tag cap, expectation | narrow histone | 15 | n/a | n/a | n/a | +0.261 | 0.024 | worse | -0.0013 | +0.010 | 5 of 15 | 1.03 | 1.48 |
| blend, model share 0.25 | no tag cap, expectation | broad histone | 13 | n/a | n/a | n/a | +0.496 | 0.022 | worse | +0.0061 | -0.013 | 5 of 13 | 0.83 | 1.33 |
| blend, model share 0.25 | no tag cap, expectation | accessibility | 3 | n/a | n/a | n/a | +0.593 | 0.016 | worse | +0.0268 | -0.066 | 2 of 3 | 1.63 | 1.62 |
| blend, model share 0.25 | predicted control | all | 28 | +0.011 | +0.012 | +0.010 | +0.010 | 0.018 | tie | -0.0050 | +0.019 | 12 of 28 | 0.47 | 0.76 |
| blend, model share 0.25 | predicted control | narrow histone | 15 | +0.025 | +0.026 | +0.019 | +0.022 | 0.024 | tie | -0.0087 | +0.025 | 3 of 15 | 0.56 | 0.78 |
| blend, model share 0.25 | predicted control | broad histone | 13 | -0.006 | -0.005 | -0.000 | -0.005 | 0.022 | tie | -0.0007 | +0.011 | 9 of 13 | 0.38 | 0.73 |
| blend, model share 0.25 | no control | all | 28 | +0.104 | +0.115 | +0.098 | +0.108 | 0.018 | worse | -0.1444 | +0.268 | 6 of 28 | 0.30 | 0.74 |
| blend, model share 0.25 | no control | narrow histone | 15 | +0.049 | +0.053 | +0.040 | +0.049 | 0.024 | worse | -0.1043 | +0.259 | 4 of 15 | 0.44 | 0.85 |
| blend, model share 0.25 | no control | broad histone | 13 | +0.168 | +0.186 | +0.166 | +0.175 | 0.023 | worse | -0.1906 | +0.279 | 2 of 13 | 0.19 | 0.64 |
| blend, model share 0.25 | no deduplication step | all | 31 | +0.004 | +0.010 | -0.001 | +0.005 | 0.018 | tie | +0.0039 | -0.021 | 19 of 31 | 0.54 | 0.79 |
| blend, model share 0.25 | no deduplication step | narrow histone | 15 | +0.026 | +0.039 | +0.024 | +0.030 | 0.024 | worse | +0.0039 | -0.018 | 10 of 15 | 0.73 | 0.92 |
| blend, model share 0.25 | no deduplication step | broad histone | 13 | -0.003 | -0.000 | -0.006 | -0.004 | 0.022 | tie | +0.0003 | -0.006 | 8 of 13 | 0.42 | 0.74 |
| blend, model share 0.25 | no deduplication step | accessibility | 3 | -0.076 | -0.090 | -0.105 | -0.087 | 0.030 | better | +0.0192 | -0.100 | 1 of 3 | 0.41 | 0.46 |
| blend, model share 0.25 | corrected processing | all | 31 | +0.029 | +0.036 | +0.030 | +0.031 | 0.018 | worse | -0.0118 | +0.022 | 6 of 31 | 0.52 | 0.73 |
| blend, model share 0.25 | corrected processing | narrow histone | 15 | +0.037 | +0.045 | +0.036 | +0.039 | 0.024 | worse | +0.0045 | -0.015 | 4 of 15 | 0.76 | 0.86 |
| blend, model share 0.25 | corrected processing | broad histone | 13 | +0.001 | +0.004 | -0.000 | +0.001 | 0.022 | tie | +0.0049 | -0.006 | 1 of 13 | 0.41 | 0.70 |
| blend, model share 0.25 | corrected processing | accessibility | 3 | +0.114 | +0.130 | +0.128 | +0.124 | 0.017 | worse | -0.1658 | +0.326 | 1 of 3 | 0.22 | 0.36 |
| blend, model share 0.25 | mean of the seeds' signals | all | 31 | n/a | n/a | n/a | -0.003 | 0.018 | tie | +0.0028 | -0.006 | 25 of 31 | 0.49 | 0.76 |
| blend, model share 0.25 | mean of the seeds' signals | narrow histone | 15 | n/a | n/a | n/a | -0.004 | 0.024 | tie | +0.0024 | -0.007 | 11 of 15 | 0.65 | 0.88 |
| blend, model share 0.25 | mean of the seeds' signals | broad histone | 13 | n/a | n/a | n/a | -0.004 | 0.022 | tie | +0.0040 | -0.006 | 12 of 13 | 0.38 | 0.72 |
| blend, model share 0.25 | mean of the seeds' signals | accessibility | 3 | n/a | n/a | n/a | +0.003 | 0.016 | tie | -0.0005 | +0.003 | 2 of 3 | 0.38 | 0.44 |
| blend, model share 0.25 | mean of the seeds' expectation signals | all | 31 | n/a | n/a | n/a | +0.038 | 0.018 | worse | +0.0049 | +0.001 | 15 of 31 | 0.65 | 1.24 |
| blend, model share 0.25 | mean of the seeds' expectation signals | narrow histone | 15 | n/a | n/a | n/a | +0.081 | 0.024 | worse | -0.0037 | +0.019 | 5 of 15 | 0.83 | 1.39 |
| blend, model share 0.25 | mean of the seeds' expectation signals | broad histone | 13 | n/a | n/a | n/a | +0.021 | 0.022 | tie | +0.0098 | -0.005 | 7 of 13 | 0.50 | 1.20 |
| blend, model share 0.25 | mean of the seeds' expectation signals | accessibility | 3 | n/a | n/a | n/a | -0.109 | 0.016 | better | +0.0266 | -0.060 | 3 of 3 | 0.56 | 0.77 |
| model alone | recipe v2 (score of the mean) | all | 31 | +0.000 | +0.000 | +0.000 | +0.000 | 0.021 | reference | +0.0000 | +0.000 | 0 of 31 | 0.53 | 0.78 |
| model alone | recipe v2 (score of the mean) | narrow histone | 15 | +0.000 | +0.000 | +0.000 | +0.000 | 0.063 | reference | +0.0000 | +0.000 | 0 of 15 | 0.66 | 0.90 |
| model alone | recipe v2 (score of the mean) | broad histone | 13 | +0.000 | +0.000 | +0.000 | +0.000 | 0.025 | reference | +0.0000 | +0.000 | 0 of 13 | 0.41 | 0.71 |
| model alone | recipe v2 (score of the mean) | accessibility | 3 | +0.000 | +0.000 | +0.000 | +0.000 | 0.019 | reference | +0.0000 | +0.000 | 0 of 3 | 0.57 | 0.54 |
| model alone | expectation over the NB | all | 31 | +0.052 | +0.095 | +0.051 | +0.061 | 0.050 | worse | +0.0043 | +0.002 | 16 of 31 | 0.69 | 1.26 |
| model alone | expectation over the NB | narrow histone | 15 | +0.073 | +0.127 | +0.072 | +0.085 | 0.063 | worse | -0.0016 | +0.011 | 6 of 15 | 0.84 | 1.41 |
| model alone | expectation over the NB | broad histone | 13 | +0.024 | +0.063 | +0.014 | +0.029 | 0.051 | tie | +0.0071 | -0.000 | 8 of 13 | 0.53 | 1.20 |
| model alone | expectation over the NB | accessibility | 3 | +0.070 | +0.077 | +0.105 | +0.080 | 0.037 | worse | +0.0220 | -0.032 | 2 of 3 | 0.81 | 0.88 |
| model alone | expectation, Poisson noise only | all | 31 | n/a | n/a | n/a | +0.013 | 0.021 | tie | +0.0008 | +0.009 | 17 of 31 | 0.59 | 1.16 |
| model alone | expectation, Poisson noise only | narrow histone | 15 | n/a | n/a | n/a | +0.024 | 0.063 | tie | -0.0062 | +0.019 | 6 of 15 | 0.73 | 1.32 |
| model alone | expectation, Poisson noise only | broad histone | 13 | n/a | n/a | n/a | +0.003 | 0.025 | tie | +0.0098 | -0.003 | 9 of 13 | 0.47 | 1.13 |
| model alone | expectation, Poisson noise only | accessibility | 3 | n/a | n/a | n/a | +0.003 | 0.019 | tie | -0.0037 | +0.010 | 2 of 3 | 0.59 | 0.70 |
| model alone | no tag cap | all | 31 | +0.285 | +0.374 | +0.208 | +0.286 | 0.166 | worse | -0.0015 | -0.005 | 10 of 31 | 0.82 | 0.92 |
| model alone | no tag cap | narrow histone | 15 | +0.115 | +0.236 | +0.042 | +0.133 | 0.196 | tie | +0.0029 | -0.008 | 4 of 15 | 0.83 | 0.98 |
| model alone | no tag cap | broad histone | 13 | +0.383 | +0.458 | +0.290 | +0.369 | 0.168 | worse | -0.0076 | -0.002 | 5 of 13 | 0.69 | 0.79 |
| model alone | no tag cap | accessibility | 3 | +0.713 | +0.705 | +0.685 | +0.687 | 0.029 | worse | +0.0023 | -0.006 | 1 of 3 | 1.68 | 1.33 |
| model alone | no tag cap, expectation | all | 31 | n/a | n/a | n/a | +0.495 | 0.021 | worse | +0.0027 | -0.003 | 12 of 31 | 1.06 | 1.48 |
| model alone | no tag cap, expectation | narrow histone | 15 | n/a | n/a | n/a | +0.303 | 0.063 | worse | +0.0013 | +0.002 | 5 of 15 | 1.05 | 1.51 |
| model alone | no tag cap, expectation | broad histone | 13 | n/a | n/a | n/a | +0.576 | 0.025 | worse | -0.0005 | -0.002 | 6 of 13 | 0.89 | 1.33 |
| model alone | no tag cap, expectation | accessibility | 3 | n/a | n/a | n/a | +1.108 | 0.019 | worse | +0.0240 | -0.037 | 1 of 3 | 2.39 | 2.16 |
| model alone | predicted control | all | 28 | +0.006 | +0.002 | +0.012 | +0.008 | 0.021 | tie | -0.0061 | +0.017 | 11 of 28 | 0.49 | 0.76 |
| model alone | predicted control | narrow histone | 15 | +0.017 | +0.008 | +0.020 | +0.019 | 0.063 | tie | -0.0139 | +0.027 | 3 of 15 | 0.57 | 0.79 |
| model alone | predicted control | broad histone | 13 | -0.007 | -0.005 | +0.003 | -0.004 | 0.025 | tie | +0.0029 | +0.006 | 8 of 13 | 0.40 | 0.72 |
| model alone | no control | all | 28 | +0.074 | +0.049 | +0.074 | +0.074 | 0.029 | worse | -0.1341 | +0.233 | 8 of 28 | 0.31 | 0.75 |
| model alone | no control | narrow histone | 15 | +0.001 | -0.065 | +0.003 | -0.010 | 0.077 | tie | -0.0936 | +0.203 | 4 of 15 | 0.45 | 0.86 |
| model alone | no control | broad histone | 13 | +0.158 | +0.180 | +0.156 | +0.171 | 0.027 | worse | -0.1809 | +0.267 | 4 of 13 | 0.20 | 0.63 |
| model alone | no deduplication step | all | 31 | +0.011 | +0.048 | -0.002 | +0.012 | 0.051 | tie | +0.0040 | -0.018 | 21 of 31 | 0.59 | 0.81 |
| model alone | no deduplication step | narrow histone | 15 | +0.022 | +0.093 | +0.006 | +0.028 | 0.092 | tie | +0.0056 | -0.021 | 12 of 15 | 0.74 | 0.94 |
| model alone | no deduplication step | broad histone | 13 | +0.008 | +0.017 | +0.002 | +0.006 | 0.025 | tie | -0.0013 | -0.003 | 8 of 13 | 0.44 | 0.73 |
| model alone | no deduplication step | accessibility | 3 | -0.033 | -0.046 | -0.059 | -0.044 | 0.026 | better | +0.0187 | -0.062 | 1 of 3 | 0.60 | 0.55 |
| model alone | corrected processing | all | 31 | +0.019 | +0.021 | +0.014 | +0.016 | 0.021 | tie | -0.0110 | +0.012 | 7 of 31 | 0.55 | 0.74 |
| model alone | corrected processing | narrow histone | 15 | +0.055 | +0.058 | +0.048 | +0.051 | 0.063 | tie | +0.0044 | -0.012 | 4 of 15 | 0.77 | 0.88 |
| model alone | corrected processing | broad histone | 13 | +0.004 | +0.006 | +0.001 | +0.002 | 0.025 | tie | +0.0018 | -0.003 | 1 of 13 | 0.43 | 0.70 |
| model alone | corrected processing | accessibility | 3 | -0.099 | -0.095 | -0.105 | -0.097 | 0.019 | better | -0.1436 | +0.198 | 2 of 3 | 0.30 | 0.38 |
| model alone | mean of the seeds' signals | all | 31 | n/a | n/a | n/a | -0.003 | 0.021 | tie | +0.0034 | -0.006 | 24 of 31 | 0.53 | 0.78 |
| model alone | mean of the seeds' signals | narrow histone | 15 | n/a | n/a | n/a | -0.003 | 0.063 | tie | +0.0034 | -0.007 | 11 of 15 | 0.66 | 0.91 |
| model alone | mean of the seeds' signals | broad histone | 13 | n/a | n/a | n/a | -0.004 | 0.025 | tie | +0.0043 | -0.006 | 12 of 13 | 0.40 | 0.72 |
| model alone | mean of the seeds' signals | accessibility | 3 | n/a | n/a | n/a | +0.002 | 0.019 | tie | -0.0006 | +0.002 | 1 of 3 | 0.57 | 0.54 |
| model alone | mean of the seeds' expectation signals | all | 31 | n/a | n/a | n/a | +0.063 | 0.021 | worse | +0.0040 | +0.003 | 16 of 31 | 0.69 | 1.27 |
| model alone | mean of the seeds' expectation signals | narrow histone | 15 | n/a | n/a | n/a | +0.087 | 0.063 | worse | -0.0018 | +0.012 | 6 of 15 | 0.85 | 1.42 |
| model alone | mean of the seeds' expectation signals | broad histone | 13 | n/a | n/a | n/a | +0.030 | 0.025 | worse | +0.0069 | +0.000 | 8 of 13 | 0.53 | 1.20 |
| model alone | mean of the seeds' expectation signals | accessibility | 3 | n/a | n/a | n/a | +0.084 | 0.019 | worse | +0.0211 | -0.027 | 2 of 3 | 0.82 | 0.90 |

## M3. Jensen gap: expectation against the score of the mean, same core

| rendering | variant | group | n | top 1 %: variant / recipe v2 | whole track: variant / recipe v2 |
|---|---|---|---|---|---|
| model alone | expectation over the NB | all | 31 | 1.294 | 1.617 |
| model alone | expectation over the NB | narrow histone | 15 | 1.269 | 1.562 |
| model alone | expectation over the NB | broad histone | 13 | 1.298 | 1.679 |
| model alone | expectation over the NB | accessibility | 3 | 1.410 | 1.639 |
| model alone | expectation, Poisson noise only | all | 31 | 1.116 | 1.493 |
| model alone | expectation, Poisson noise only | narrow histone | 15 | 1.106 | 1.464 |
| model alone | expectation, Poisson noise only | broad histone | 13 | 1.147 | 1.577 |
| model alone | expectation, Poisson noise only | accessibility | 3 | 1.033 | 1.294 |
| model alone | mean of the seeds' signals | all | 31 | 0.998 | 1.005 |
| model alone | mean of the seeds' signals | narrow histone | 15 | 1.001 | 1.004 |
| model alone | mean of the seeds' signals | broad histone | 13 | 0.995 | 1.006 |
| model alone | mean of the seeds' signals | accessibility | 3 | 1.000 | 1.001 |
| model alone | mean of the seeds' expectation signals | all | 31 | 1.301 | 1.625 |
| model alone | mean of the seeds' expectation signals | narrow histone | 15 | 1.274 | 1.568 |
| model alone | mean of the seeds' expectation signals | broad histone | 13 | 1.303 | 1.684 |
| model alone | mean of the seeds' expectation signals | accessibility | 3 | 1.435 | 1.665 |
| blend, model share 0.25 | expectation over the NB | all | 31 | 1.301 | 1.620 |
| blend, model share 0.25 | expectation over the NB | narrow histone | 15 | 1.267 | 1.572 |
| blend, model share 0.25 | expectation over the NB | broad histone | 13 | 1.307 | 1.657 |
| blend, model share 0.25 | expectation over the NB | accessibility | 3 | 1.459 | 1.714 |
| blend, model share 0.25 | expectation, Poisson noise only | all | 31 | 1.121 | 1.499 |
| blend, model share 0.25 | expectation, Poisson noise only | narrow histone | 15 | 1.102 | 1.472 |
| blend, model share 0.25 | expectation, Poisson noise only | broad histone | 13 | 1.162 | 1.557 |
| blend, model share 0.25 | expectation, Poisson noise only | accessibility | 3 | 1.042 | 1.395 |
| blend, model share 0.25 | mean of the seeds' signals | all | 31 | 0.996 | 0.999 |
| blend, model share 0.25 | mean of the seeds' signals | narrow histone | 15 | 0.997 | 1.000 |
| blend, model share 0.25 | mean of the seeds' signals | broad histone | 13 | 0.995 | 0.999 |
| blend, model share 0.25 | mean of the seeds' signals | accessibility | 3 | 0.996 | 0.998 |
| blend, model share 0.25 | mean of the seeds' expectation signals | all | 31 | 1.304 | 1.624 |
| blend, model share 0.25 | mean of the seeds' expectation signals | narrow histone | 15 | 1.267 | 1.575 |
| blend, model share 0.25 | mean of the seeds' expectation signals | broad histone | 13 | 1.308 | 1.658 |
| blend, model share 0.25 | mean of the seeds' expectation signals | accessibility | 3 | 1.479 | 1.729 |

Rounding of the expectation: largest relative error on the samples 0.0349 (median 0.0086); distinct (mu, lambda, size) triples per render: median 5225663.
