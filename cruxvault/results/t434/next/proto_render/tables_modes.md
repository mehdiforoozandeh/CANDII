## M1. Count space against signal space (recipe v2 cores, 45 validation experiments)

Geometric mean over the experiments of the group. Count space: the core's count mean at the recorded processing (no tag cap) against the experiment's own count table. Signal space: recipe v2 against the official signal track.

| rendering | source | group | n | count: whole track | count: top 1 % | count: model / data at the model's top 1 % | signal: whole track | signal: top 1 % | signal top 1 %: min | max |
|---|---|---|---|---|---|---|---|---|---|---|
| model alone | ens | all | 33 | 0.99 | 0.72 | 0.98 | 0.78 | 0.53 | 0.11 | 2.77 |
| model alone | ens | narrow histone | 16 | 1.02 | 0.78 | 0.95 | 0.88 | 0.64 | 0.21 | 2.77 |
| model alone | ens | broad histone | 14 | 0.97 | 0.60 | 0.94 | 0.73 | 0.42 | 0.11 | 1.11 |
| model alone | ens | accessibility | 3 | 0.97 | 1.21 | 1.47 | 0.54 | 0.57 | 0.22 | 2.22 |
| model alone | seed0 | all | 33 | 0.98 | 0.73 | 0.98 | 0.76 | 0.53 | 0.10 | 2.80 |
| model alone | seed0 | narrow histone | 16 | 1.00 | 0.78 | 0.96 | 0.87 | 0.63 | 0.17 | 2.80 |
| model alone | seed0 | broad histone | 14 | 0.96 | 0.59 | 0.92 | 0.70 | 0.42 | 0.10 | 1.23 |
| model alone | seed0 | accessibility | 3 | 0.95 | 1.28 | 1.55 | 0.53 | 0.59 | 0.24 | 2.30 |
| model alone | seed1 | all | 33 | 1.00 | 0.77 | 1.06 | 0.81 | 0.58 | 0.13 | 3.05 |
| model alone | seed1 | narrow histone | 16 | 1.01 | 0.82 | 1.01 | 0.90 | 0.70 | 0.18 | 3.05 |
| model alone | seed1 | broad histone | 14 | 0.98 | 0.64 | 1.04 | 0.77 | 0.47 | 0.13 | 1.15 |
| model alone | seed1 | accessibility | 3 | 1.01 | 1.25 | 1.51 | 0.55 | 0.56 | 0.23 | 2.22 |
| model alone | seed2 | all | 33 | 0.99 | 0.68 | 0.93 | 0.77 | 0.49 | 0.10 | 2.70 |
| model alone | seed2 | narrow histone | 16 | 1.04 | 0.72 | 0.89 | 0.88 | 0.59 | 0.20 | 2.70 |
| model alone | seed2 | broad histone | 14 | 0.96 | 0.57 | 0.89 | 0.71 | 0.39 | 0.10 | 0.96 |
| model alone | seed2 | accessibility | 3 | 0.93 | 1.11 | 1.39 | 0.53 | 0.58 | 0.22 | 2.19 |
| blend, model share 0.25 | ens | all | 33 | 0.98 | 0.69 | 0.91 | 0.76 | 0.50 | 0.10 | 2.14 |
| blend, model share 0.25 | ens | narrow histone | 16 | 1.01 | 0.75 | 0.90 | 0.86 | 0.62 | 0.28 | 2.14 |
| blend, model share 0.25 | ens | broad histone | 14 | 0.96 | 0.59 | 0.89 | 0.74 | 0.41 | 0.10 | 1.07 |
| blend, model share 0.25 | ens | accessibility | 3 | 0.95 | 0.94 | 1.08 | 0.44 | 0.38 | 0.15 | 0.98 |
| blend, model share 0.25 | seed0 | all | 33 | 0.97 | 0.69 | 0.90 | 0.73 | 0.49 | 0.10 | 2.05 |
| blend, model share 0.25 | seed0 | narrow histone | 16 | 0.99 | 0.75 | 0.89 | 0.83 | 0.59 | 0.25 | 2.05 |
| blend, model share 0.25 | seed0 | broad histone | 14 | 0.95 | 0.58 | 0.87 | 0.71 | 0.41 | 0.10 | 1.06 |
| blend, model share 0.25 | seed0 | accessibility | 3 | 0.93 | 0.95 | 1.09 | 0.44 | 0.38 | 0.15 | 0.96 |
| blend, model share 0.25 | seed1 | all | 33 | 0.99 | 0.70 | 0.93 | 0.77 | 0.51 | 0.11 | 2.09 |
| blend, model share 0.25 | seed1 | narrow histone | 16 | 1.00 | 0.76 | 0.90 | 0.85 | 0.62 | 0.24 | 2.09 |
| blend, model share 0.25 | seed1 | broad histone | 14 | 0.98 | 0.60 | 0.92 | 0.78 | 0.43 | 0.11 | 1.15 |
| blend, model share 0.25 | seed1 | accessibility | 3 | 0.99 | 0.97 | 1.12 | 0.46 | 0.39 | 0.16 | 1.05 |
| blend, model share 0.25 | seed2 | all | 33 | 0.98 | 0.68 | 0.89 | 0.76 | 0.49 | 0.10 | 2.27 |
| blend, model share 0.25 | seed2 | narrow histone | 16 | 1.03 | 0.75 | 0.89 | 0.89 | 0.63 | 0.25 | 2.27 |
| blend, model share 0.25 | seed2 | broad histone | 14 | 0.95 | 0.58 | 0.87 | 0.72 | 0.39 | 0.10 | 1.05 |
| blend, model share 0.25 | seed2 | accessibility | 3 | 0.91 | 0.88 | 1.02 | 0.43 | 0.36 | 0.14 | 0.92 |

NB size of the 3-seed-mean core, median per experiment: median 5.505, range 3.393 to 9.813.

## M2. Every rendering variant against recipe v2

Primary = mean log(mse of the variant / mse of recipe v2), same source and blend. Signal ratios: geometric mean of rendered / measured.

| rendering | variant | group | n | seed 0 | seed 1 | seed 2 | 3-seed mean | noise floor | verdict | d_r | matched | experiments better | signal: top 1 % | signal: whole track |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| blend, model share 0.25 | recipe v2 (score of the mean) | all | 33 | +0.000 | +0.000 | +0.000 | +0.000 | 0.016 | reference | +0.0000 | +0.000 | 0 of 33 | 0.50 | 0.76 |
| blend, model share 0.25 | recipe v2 (score of the mean) | narrow histone | 16 | +0.000 | +0.000 | +0.000 | +0.000 | 0.024 | reference | +0.0000 | +0.000 | 0 of 16 | 0.62 | 0.86 |
| blend, model share 0.25 | recipe v2 (score of the mean) | broad histone | 14 | +0.000 | +0.000 | +0.000 | +0.000 | 0.015 | reference | +0.0000 | +0.000 | 0 of 14 | 0.41 | 0.74 |
| blend, model share 0.25 | recipe v2 (score of the mean) | accessibility | 3 | +0.000 | +0.000 | +0.000 | +0.000 | 0.016 | reference | +0.0000 | +0.000 | 0 of 3 | 0.38 | 0.44 |
| blend, model share 0.25 | expectation over the NB | all | 33 | +0.035 | +0.060 | +0.041 | +0.045 | 0.026 | worse | +0.0053 | +0.000 | 16 of 33 | 0.65 | 1.23 |
| blend, model share 0.25 | expectation over the NB | narrow histone | 16 | +0.060 | +0.088 | +0.072 | +0.072 | 0.028 | worse | -0.0033 | +0.017 | 6 of 16 | 0.78 | 1.35 |
| blend, model share 0.25 | expectation over the NB | broad histone | 14 | +0.034 | +0.066 | +0.038 | +0.045 | 0.035 | worse | +0.0106 | -0.005 | 7 of 14 | 0.54 | 1.23 |
| blend, model share 0.25 | expectation over the NB | accessibility | 3 | -0.090 | -0.118 | -0.111 | -0.102 | 0.029 | better | +0.0257 | -0.060 | 3 of 3 | 0.55 | 0.76 |
| blend, model share 0.25 | expectation, Poisson noise only | all | 33 | n/a | n/a | n/a | +0.018 | 0.016 | worse | +0.0013 | +0.012 | 18 of 33 | 0.56 | 1.14 |
| blend, model share 0.25 | expectation, Poisson noise only | narrow histone | 16 | n/a | n/a | n/a | +0.028 | 0.024 | worse | -0.0065 | +0.026 | 7 of 16 | 0.68 | 1.26 |
| blend, model share 0.25 | expectation, Poisson noise only | broad histone | 14 | n/a | n/a | n/a | +0.011 | 0.015 | tie | +0.0111 | -0.004 | 8 of 14 | 0.48 | 1.15 |
| blend, model share 0.25 | expectation, Poisson noise only | accessibility | 3 | n/a | n/a | n/a | -0.008 | 0.016 | tie | -0.0027 | +0.013 | 3 of 3 | 0.40 | 0.62 |
| blend, model share 0.25 | no tag cap | all | 33 | +0.169 | +0.227 | +0.151 | +0.183 | 0.079 | worse | -0.0003 | -0.007 | 10 of 33 | 0.76 | 0.87 |
| blend, model share 0.25 | no tag cap | narrow histone | 16 | +0.092 | +0.119 | +0.086 | +0.100 | 0.035 | worse | +0.0020 | -0.006 | 5 of 16 | 0.80 | 0.93 |
| blend, model share 0.25 | no tag cap | broad histone | 14 | +0.245 | +0.332 | +0.217 | +0.264 | 0.119 | worse | -0.0031 | -0.008 | 4 of 14 | 0.67 | 0.80 |
| blend, model share 0.25 | no tag cap | accessibility | 3 | +0.232 | +0.312 | +0.192 | +0.246 | 0.123 | worse | +0.0009 | -0.006 | 1 of 3 | 1.10 | 0.93 |
| blend, model share 0.25 | no tag cap, expectation | all | 33 | n/a | n/a | n/a | +0.375 | 0.016 | worse | +0.0049 | -0.007 | 13 of 33 | 0.99 | 1.42 |
| blend, model share 0.25 | no tag cap, expectation | narrow histone | 16 | n/a | n/a | n/a | +0.231 | 0.024 | worse | -0.0010 | +0.009 | 6 of 16 | 1.01 | 1.45 |
| blend, model share 0.25 | no tag cap, expectation | broad histone | 14 | n/a | n/a | n/a | +0.492 | 0.015 | worse | +0.0070 | -0.013 | 5 of 14 | 0.87 | 1.34 |
| blend, model share 0.25 | no tag cap, expectation | accessibility | 3 | n/a | n/a | n/a | +0.593 | 0.016 | worse | +0.0268 | -0.066 | 2 of 3 | 1.63 | 1.62 |
| blend, model share 0.25 | predicted control | all | 30 | +0.013 | +0.014 | +0.012 | +0.012 | 0.016 | tie | -0.0050 | +0.018 | 12 of 30 | 0.47 | 0.75 |
| blend, model share 0.25 | predicted control | narrow histone | 16 | +0.027 | +0.027 | +0.019 | +0.023 | 0.024 | tie | -0.0094 | +0.026 | 3 of 16 | 0.53 | 0.75 |
| blend, model share 0.25 | predicted control | broad histone | 14 | -0.003 | -0.000 | +0.004 | -0.000 | 0.015 | tie | +0.0002 | +0.009 | 9 of 14 | 0.41 | 0.75 |
| blend, model share 0.25 | no control | all | 30 | +0.096 | +0.103 | +0.089 | +0.098 | 0.016 | worse | -0.1404 | +0.257 | 7 of 30 | 0.29 | 0.74 |
| blend, model share 0.25 | no control | narrow histone | 16 | +0.057 | +0.059 | +0.046 | +0.056 | 0.024 | worse | -0.1048 | +0.254 | 4 of 16 | 0.40 | 0.82 |
| blend, model share 0.25 | no control | broad histone | 14 | +0.141 | +0.153 | +0.138 | +0.146 | 0.016 | worse | -0.1810 | +0.262 | 3 of 14 | 0.20 | 0.65 |
| blend, model share 0.25 | no deduplication step | all | 33 | +0.003 | +0.009 | -0.001 | +0.004 | 0.016 | tie | +0.0036 | -0.019 | 20 of 33 | 0.55 | 0.78 |
| blend, model share 0.25 | no deduplication step | narrow histone | 16 | +0.021 | +0.033 | +0.020 | +0.025 | 0.024 | worse | +0.0038 | -0.017 | 11 of 16 | 0.69 | 0.90 |
| blend, model share 0.25 | no deduplication step | broad histone | 14 | +0.000 | +0.003 | -0.002 | -0.000 | 0.015 | tie | -0.0000 | -0.005 | 8 of 14 | 0.45 | 0.76 |
| blend, model share 0.25 | no deduplication step | accessibility | 3 | -0.076 | -0.090 | -0.105 | -0.087 | 0.030 | better | +0.0192 | -0.100 | 1 of 3 | 0.41 | 0.46 |
| blend, model share 0.25 | corrected processing | all | 33 | +0.028 | +0.034 | +0.028 | +0.029 | 0.016 | worse | -0.0111 | +0.021 | 6 of 33 | 0.52 | 0.73 |
| blend, model share 0.25 | corrected processing | narrow histone | 16 | +0.035 | +0.042 | +0.034 | +0.036 | 0.024 | worse | +0.0042 | -0.014 | 4 of 16 | 0.71 | 0.84 |
| blend, model share 0.25 | corrected processing | broad histone | 14 | +0.001 | +0.004 | -0.000 | +0.001 | 0.015 | tie | +0.0045 | -0.005 | 1 of 14 | 0.44 | 0.72 |
| blend, model share 0.25 | corrected processing | accessibility | 3 | +0.114 | +0.130 | +0.128 | +0.124 | 0.017 | worse | -0.1658 | +0.326 | 1 of 3 | 0.22 | 0.36 |
| blend, model share 0.25 | mean of the seeds' signals | all | 33 | n/a | n/a | n/a | -0.003 | 0.016 | tie | +0.0027 | -0.005 | 26 of 33 | 0.50 | 0.76 |
| blend, model share 0.25 | mean of the seeds' signals | narrow histone | 16 | n/a | n/a | n/a | -0.004 | 0.024 | tie | +0.0023 | -0.006 | 11 of 16 | 0.62 | 0.86 |
| blend, model share 0.25 | mean of the seeds' signals | broad histone | 14 | n/a | n/a | n/a | -0.004 | 0.015 | tie | +0.0038 | -0.006 | 13 of 14 | 0.41 | 0.74 |
| blend, model share 0.25 | mean of the seeds' signals | accessibility | 3 | n/a | n/a | n/a | +0.003 | 0.016 | tie | -0.0005 | +0.003 | 2 of 3 | 0.38 | 0.44 |
| blend, model share 0.25 | mean of the seeds' expectation signals | all | 33 | n/a | n/a | n/a | +0.044 | 0.016 | worse | +0.0053 | +0.001 | 16 of 33 | 0.65 | 1.23 |
| blend, model share 0.25 | mean of the seeds' expectation signals | narrow histone | 16 | n/a | n/a | n/a | +0.072 | 0.024 | worse | -0.0034 | +0.017 | 6 of 16 | 0.78 | 1.35 |
| blend, model share 0.25 | mean of the seeds' expectation signals | broad histone | 14 | n/a | n/a | n/a | +0.045 | 0.015 | worse | +0.0107 | -0.005 | 7 of 14 | 0.54 | 1.23 |
| blend, model share 0.25 | mean of the seeds' expectation signals | accessibility | 3 | n/a | n/a | n/a | -0.109 | 0.016 | better | +0.0266 | -0.060 | 3 of 3 | 0.56 | 0.77 |
| model alone | recipe v2 (score of the mean) | all | 33 | +0.000 | +0.000 | +0.000 | +0.000 | 0.021 | reference | +0.0000 | +0.000 | 0 of 33 | 0.53 | 0.78 |
| model alone | recipe v2 (score of the mean) | narrow histone | 16 | +0.000 | +0.000 | +0.000 | +0.000 | 0.058 | reference | +0.0000 | +0.000 | 0 of 16 | 0.64 | 0.88 |
| model alone | recipe v2 (score of the mean) | broad histone | 14 | +0.000 | +0.000 | +0.000 | +0.000 | 0.019 | reference | +0.0000 | +0.000 | 0 of 14 | 0.42 | 0.73 |
| model alone | recipe v2 (score of the mean) | accessibility | 3 | +0.000 | +0.000 | +0.000 | +0.000 | 0.019 | reference | +0.0000 | +0.000 | 0 of 3 | 0.57 | 0.54 |
| model alone | expectation over the NB | all | 33 | +0.053 | +0.097 | +0.055 | +0.063 | 0.050 | worse | +0.0048 | +0.001 | 17 of 33 | 0.69 | 1.26 |
| model alone | expectation over the NB | narrow histone | 16 | +0.065 | +0.115 | +0.064 | +0.076 | 0.058 | worse | -0.0014 | +0.010 | 7 of 16 | 0.82 | 1.38 |
| model alone | expectation over the NB | broad histone | 14 | +0.035 | +0.080 | +0.032 | +0.044 | 0.054 | tie | +0.0083 | -0.002 | 8 of 14 | 0.55 | 1.22 |
| model alone | expectation over the NB | accessibility | 3 | +0.070 | +0.077 | +0.105 | +0.080 | 0.037 | worse | +0.0220 | -0.032 | 2 of 3 | 0.81 | 0.88 |
| model alone | expectation, Poisson noise only | all | 33 | n/a | n/a | n/a | +0.015 | 0.021 | tie | +0.0015 | +0.008 | 18 of 33 | 0.59 | 1.16 |
| model alone | expectation, Poisson noise only | narrow histone | 16 | n/a | n/a | n/a | +0.022 | 0.058 | tie | -0.0058 | +0.018 | 7 of 16 | 0.71 | 1.29 |
| model alone | expectation, Poisson noise only | broad histone | 14 | n/a | n/a | n/a | +0.011 | 0.019 | tie | +0.0110 | -0.004 | 9 of 14 | 0.49 | 1.15 |
| model alone | expectation, Poisson noise only | accessibility | 3 | n/a | n/a | n/a | +0.003 | 0.019 | tie | -0.0037 | +0.010 | 2 of 3 | 0.59 | 0.70 |
| model alone | no tag cap | all | 33 | +0.270 | +0.351 | +0.192 | +0.266 | 0.159 | worse | -0.0016 | -0.005 | 11 of 33 | 0.82 | 0.92 |
| model alone | no tag cap | narrow histone | 16 | +0.109 | +0.216 | +0.030 | +0.118 | 0.187 | tie | +0.0027 | -0.007 | 5 of 16 | 0.83 | 0.97 |
| model alone | no tag cap | broad histone | 14 | +0.358 | +0.428 | +0.271 | +0.345 | 0.158 | worse | -0.0072 | -0.002 | 5 of 14 | 0.70 | 0.80 |
| model alone | no tag cap | accessibility | 3 | +0.713 | +0.705 | +0.685 | +0.687 | 0.029 | worse | +0.0023 | -0.006 | 1 of 3 | 1.68 | 1.33 |
| model alone | no tag cap, expectation | all | 33 | n/a | n/a | n/a | +0.473 | 0.021 | worse | +0.0032 | -0.004 | 13 of 33 | 1.06 | 1.47 |
| model alone | no tag cap, expectation | narrow histone | 16 | n/a | n/a | n/a | +0.281 | 0.058 | worse | +0.0013 | +0.002 | 6 of 16 | 1.05 | 1.49 |
| model alone | no tag cap, expectation | broad histone | 14 | n/a | n/a | n/a | +0.556 | 0.019 | worse | +0.0009 | -0.003 | 6 of 14 | 0.90 | 1.34 |
| model alone | no tag cap, expectation | accessibility | 3 | n/a | n/a | n/a | +1.108 | 0.019 | worse | +0.0240 | -0.037 | 1 of 3 | 2.39 | 2.16 |
| model alone | predicted control | all | 30 | +0.007 | +0.004 | +0.012 | +0.010 | 0.021 | tie | -0.0058 | +0.017 | 11 of 30 | 0.49 | 0.76 |
| model alone | predicted control | narrow histone | 16 | +0.020 | +0.011 | +0.020 | +0.020 | 0.058 | tie | -0.0142 | +0.028 | 3 of 16 | 0.55 | 0.78 |
| model alone | predicted control | broad histone | 14 | -0.007 | -0.003 | +0.003 | -0.002 | 0.019 | tie | +0.0039 | +0.005 | 8 of 14 | 0.42 | 0.73 |
| model alone | no control | all | 30 | +0.076 | +0.050 | +0.073 | +0.075 | 0.029 | worse | -0.1306 | +0.224 | 9 of 30 | 0.30 | 0.74 |
| model alone | no control | narrow histone | 16 | +0.018 | -0.047 | +0.011 | +0.004 | 0.071 | tie | -0.0940 | +0.201 | 4 of 16 | 0.42 | 0.83 |
| model alone | no control | broad histone | 14 | +0.144 | +0.161 | +0.144 | +0.156 | 0.020 | worse | -0.1724 | +0.251 | 5 of 14 | 0.21 | 0.64 |
| model alone | no deduplication step | all | 33 | +0.008 | +0.043 | -0.003 | +0.009 | 0.048 | tie | +0.0037 | -0.017 | 22 of 33 | 0.59 | 0.81 |
| model alone | no deduplication step | narrow histone | 16 | +0.016 | +0.082 | +0.003 | +0.022 | 0.085 | tie | +0.0053 | -0.020 | 13 of 16 | 0.72 | 0.93 |
| model alone | no deduplication step | broad histone | 14 | +0.008 | +0.018 | +0.003 | +0.006 | 0.019 | tie | -0.0014 | -0.002 | 8 of 14 | 0.46 | 0.75 |
| model alone | no deduplication step | accessibility | 3 | -0.033 | -0.046 | -0.059 | -0.044 | 0.026 | better | +0.0187 | -0.062 | 1 of 3 | 0.60 | 0.55 |
| model alone | corrected processing | all | 33 | +0.018 | +0.020 | +0.013 | +0.015 | 0.021 | tie | -0.0104 | +0.011 | 7 of 33 | 0.55 | 0.74 |
| model alone | corrected processing | narrow histone | 16 | +0.051 | +0.054 | +0.045 | +0.047 | 0.058 | tie | +0.0041 | -0.011 | 4 of 16 | 0.74 | 0.86 |
| model alone | corrected processing | broad histone | 14 | +0.004 | +0.005 | +0.001 | +0.002 | 0.019 | tie | +0.0016 | -0.003 | 1 of 14 | 0.45 | 0.71 |
| model alone | corrected processing | accessibility | 3 | -0.099 | -0.095 | -0.105 | -0.097 | 0.019 | better | -0.1436 | +0.198 | 2 of 3 | 0.30 | 0.38 |
| model alone | mean of the seeds' signals | all | 33 | n/a | n/a | n/a | -0.003 | 0.021 | tie | +0.0033 | -0.005 | 25 of 33 | 0.53 | 0.78 |
| model alone | mean of the seeds' signals | narrow histone | 16 | n/a | n/a | n/a | -0.003 | 0.058 | tie | +0.0032 | -0.007 | 11 of 16 | 0.64 | 0.89 |
| model alone | mean of the seeds' signals | broad histone | 14 | n/a | n/a | n/a | -0.005 | 0.019 | tie | +0.0043 | -0.006 | 13 of 14 | 0.42 | 0.73 |
| model alone | mean of the seeds' signals | accessibility | 3 | n/a | n/a | n/a | +0.002 | 0.019 | tie | -0.0006 | +0.002 | 1 of 3 | 0.57 | 0.54 |
| model alone | mean of the seeds' expectation signals | all | 33 | n/a | n/a | n/a | +0.065 | 0.021 | worse | +0.0046 | +0.002 | 17 of 33 | 0.69 | 1.26 |
| model alone | mean of the seeds' expectation signals | narrow histone | 16 | n/a | n/a | n/a | +0.078 | 0.058 | worse | -0.0015 | +0.011 | 7 of 16 | 0.82 | 1.38 |
| model alone | mean of the seeds' expectation signals | broad histone | 14 | n/a | n/a | n/a | +0.046 | 0.019 | worse | +0.0080 | -0.001 | 8 of 14 | 0.56 | 1.22 |
| model alone | mean of the seeds' expectation signals | accessibility | 3 | n/a | n/a | n/a | +0.084 | 0.019 | worse | +0.0211 | -0.027 | 2 of 3 | 0.82 | 0.90 |

## M3. Jensen gap: expectation against the score of the mean, same core

| rendering | variant | group | n | top 1 %: variant / recipe v2 | whole track: variant / recipe v2 |
|---|---|---|---|---|---|
| model alone | expectation over the NB | all | 33 | 1.295 | 1.619 |
| model alone | expectation over the NB | narrow histone | 16 | 1.266 | 1.561 |
| model alone | expectation over the NB | broad histone | 14 | 1.304 | 1.684 |
| model alone | expectation over the NB | accessibility | 3 | 1.410 | 1.639 |
| model alone | expectation, Poisson noise only | all | 33 | 1.115 | 1.494 |
| model alone | expectation, Poisson noise only | narrow histone | 16 | 1.102 | 1.460 |
| model alone | expectation, Poisson noise only | broad histone | 14 | 1.149 | 1.581 |
| model alone | expectation, Poisson noise only | accessibility | 3 | 1.033 | 1.294 |
| model alone | mean of the seeds' signals | all | 33 | 0.998 | 1.004 |
| model alone | mean of the seeds' signals | narrow histone | 16 | 1.001 | 1.004 |
| model alone | mean of the seeds' signals | broad histone | 14 | 0.995 | 1.006 |
| model alone | mean of the seeds' signals | accessibility | 3 | 1.000 | 1.001 |
| model alone | mean of the seeds' expectation signals | all | 33 | 1.301 | 1.626 |
| model alone | mean of the seeds' expectation signals | narrow histone | 16 | 1.270 | 1.567 |
| model alone | mean of the seeds' expectation signals | broad histone | 14 | 1.310 | 1.689 |
| model alone | mean of the seeds' expectation signals | accessibility | 3 | 1.435 | 1.665 |
| blend, model share 0.25 | expectation over the NB | all | 33 | 1.301 | 1.623 |
| blend, model share 0.25 | expectation over the NB | narrow histone | 16 | 1.266 | 1.575 |
| blend, model share 0.25 | expectation over the NB | broad histone | 14 | 1.309 | 1.660 |
| blend, model share 0.25 | expectation over the NB | accessibility | 3 | 1.459 | 1.714 |
| blend, model share 0.25 | expectation, Poisson noise only | all | 33 | 1.119 | 1.501 |
| blend, model share 0.25 | expectation, Poisson noise only | narrow histone | 16 | 1.100 | 1.472 |
| blend, model share 0.25 | expectation, Poisson noise only | broad histone | 14 | 1.160 | 1.558 |
| blend, model share 0.25 | expectation, Poisson noise only | accessibility | 3 | 1.042 | 1.395 |
| blend, model share 0.25 | mean of the seeds' signals | all | 33 | 0.996 | 0.999 |
| blend, model share 0.25 | mean of the seeds' signals | narrow histone | 16 | 0.996 | 0.999 |
| blend, model share 0.25 | mean of the seeds' signals | broad histone | 14 | 0.995 | 0.999 |
| blend, model share 0.25 | mean of the seeds' signals | accessibility | 3 | 0.996 | 0.998 |
| blend, model share 0.25 | mean of the seeds' expectation signals | all | 33 | 1.303 | 1.626 |
| blend, model share 0.25 | mean of the seeds' expectation signals | narrow histone | 16 | 1.266 | 1.578 |
| blend, model share 0.25 | mean of the seeds' expectation signals | broad histone | 14 | 1.310 | 1.661 |
| blend, model share 0.25 | mean of the seeds' expectation signals | accessibility | 3 | 1.479 | 1.729 |

Rounding of the expectation: largest relative error on the samples 0.0383 (median 0.0087); distinct (mu, lambda, size) triples per render: median 5213663.
