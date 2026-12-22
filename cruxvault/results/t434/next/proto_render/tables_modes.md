## M1. Count space against signal space (recipe v2 cores, 45 validation experiments)

Geometric mean over the experiments of the group. Count space: the core's count mean at the recorded processing (no tag cap) against the experiment's own count table. Signal space: recipe v2 against the official signal track.

| rendering | source | group | n | count: whole track | count: top 1 % | count: model / data at the model's top 1 % | signal: whole track | signal: top 1 % | signal top 1 %: min | max |
|---|---|---|---|---|---|---|---|---|---|---|
| model alone | ens | all | 5 | 1.03 | 0.96 | 1.41 | 0.94 | 0.84 | 0.37 | 2.77 |
| model alone | ens | narrow histone | 2 | 1.03 | 1.98 | 2.56 | 1.31 | 2.67 | 2.58 | 2.77 |
| model alone | ens | broad histone | 2 | 1.03 | 0.51 | 0.92 | 0.84 | 0.39 | 0.38 | 0.41 |
| model alone | ens | accessibility | 1 | 1.02 | 0.82 | 1.00 | 0.60 | 0.37 | 0.37 | 0.37 |
| model alone | seed0 | all | 5 | 1.03 | 0.96 | 1.40 | 0.93 | 0.84 | 0.37 | 2.80 |
| model alone | seed0 | narrow histone | 2 | 1.01 | 1.98 | 2.56 | 1.28 | 2.69 | 2.58 | 2.80 |
| model alone | seed0 | broad histone | 2 | 1.04 | 0.50 | 0.88 | 0.85 | 0.39 | 0.37 | 0.41 |
| model alone | seed0 | accessibility | 1 | 1.03 | 0.86 | 1.04 | 0.60 | 0.38 | 0.38 | 0.38 |
| model alone | seed1 | all | 5 | 1.00 | 0.99 | 1.47 | 0.93 | 0.87 | 0.35 | 3.05 |
| model alone | seed1 | narrow histone | 2 | 1.01 | 2.03 | 2.64 | 1.33 | 2.80 | 2.57 | 3.05 |
| model alone | seed1 | broad histone | 2 | 1.00 | 0.54 | 1.01 | 0.83 | 0.43 | 0.38 | 0.48 |
| model alone | seed1 | accessibility | 1 | 0.96 | 0.79 | 0.95 | 0.57 | 0.35 | 0.35 | 0.35 |
| model alone | seed2 | all | 5 | 1.06 | 0.94 | 1.38 | 0.97 | 0.81 | 0.36 | 2.70 |
| model alone | seed2 | narrow histone | 2 | 1.08 | 1.93 | 2.51 | 1.36 | 2.56 | 2.43 | 2.70 |
| model alone | seed2 | broad histone | 2 | 1.04 | 0.49 | 0.89 | 0.86 | 0.37 | 0.36 | 0.38 |
| model alone | seed2 | accessibility | 1 | 1.06 | 0.83 | 1.02 | 0.64 | 0.40 | 0.40 | 0.40 |
| blend, model share 0.25 | ens | all | 5 | 1.02 | 0.93 | 1.38 | 0.93 | 0.80 | 0.36 | 2.14 |
| blend, model share 0.25 | ens | narrow histone | 2 | 1.03 | 1.66 | 2.14 | 1.21 | 2.04 | 1.94 | 2.14 |
| blend, model share 0.25 | ens | broad histone | 2 | 1.02 | 0.55 | 1.02 | 0.88 | 0.46 | 0.36 | 0.58 |
| blend, model share 0.25 | ens | accessibility | 1 | 1.01 | 0.85 | 1.02 | 0.60 | 0.38 | 0.38 | 0.38 |
| blend, model share 0.25 | seed0 | all | 5 | 1.01 | 0.93 | 1.36 | 0.90 | 0.79 | 0.36 | 2.05 |
| blend, model share 0.25 | seed0 | narrow histone | 2 | 1.00 | 1.63 | 2.11 | 1.14 | 1.97 | 1.90 | 2.05 |
| blend, model share 0.25 | seed0 | broad histone | 2 | 1.03 | 0.55 | 1.01 | 0.87 | 0.46 | 0.36 | 0.58 |
| blend, model share 0.25 | seed0 | accessibility | 1 | 1.02 | 0.88 | 1.05 | 0.61 | 0.39 | 0.39 | 0.39 |
| blend, model share 0.25 | seed1 | all | 5 | 0.99 | 0.91 | 1.35 | 0.90 | 0.78 | 0.35 | 2.09 |
| blend, model share 0.25 | seed1 | narrow histone | 2 | 1.00 | 1.64 | 2.12 | 1.18 | 2.01 | 1.93 | 2.09 |
| blend, model share 0.25 | seed1 | broad histone | 2 | 0.99 | 0.55 | 1.03 | 0.87 | 0.45 | 0.35 | 0.59 |
| blend, model share 0.25 | seed1 | accessibility | 1 | 0.95 | 0.80 | 0.96 | 0.57 | 0.35 | 0.35 | 0.35 |
| blend, model share 0.25 | seed2 | all | 5 | 1.05 | 0.95 | 1.40 | 0.97 | 0.81 | 0.36 | 2.27 |
| blend, model share 0.25 | seed2 | narrow histone | 2 | 1.07 | 1.70 | 2.20 | 1.30 | 2.13 | 2.00 | 2.27 |
| blend, model share 0.25 | seed2 | broad histone | 2 | 1.03 | 0.55 | 1.03 | 0.89 | 0.45 | 0.36 | 0.57 |
| blend, model share 0.25 | seed2 | accessibility | 1 | 1.04 | 0.87 | 1.04 | 0.62 | 0.38 | 0.38 | 0.38 |

NB size of the 3-seed-mean core, median per experiment: median 4.673, range 3.593 to 9.813.

## M2. Every rendering variant against recipe v2

Primary = mean log(mse of the variant / mse of recipe v2), same source and blend. Signal ratios: geometric mean of rendered / measured.

| rendering | variant | group | n | seed 0 | seed 1 | seed 2 | 3-seed mean | noise floor | verdict | d_r | matched | experiments better | signal: top 1 % | signal: whole track |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| blend, model share 0.25 | recipe v2 (score of the mean) | all | 5 | +0.000 | +0.000 | +0.000 | +0.000 | 0.072 | reference | +0.0000 | +0.000 | 0 of 5 | 0.80 | 0.93 |
| blend, model share 0.25 | recipe v2 (score of the mean) | narrow histone | 2 | +0.000 | +0.000 | +0.000 | +0.000 | 0.174 | reference | +0.0000 | +0.000 | 0 of 2 | 2.04 | 1.21 |
| blend, model share 0.25 | recipe v2 (score of the mean) | broad histone | 2 | +0.000 | +0.000 | +0.000 | +0.000 | 0.005 | reference | +0.0000 | +0.000 | 0 of 2 | 0.46 | 0.88 |
| blend, model share 0.25 | recipe v2 (score of the mean) | accessibility | 1 | +0.000 | +0.000 | +0.000 | +0.000 | 0.074 | reference | +0.0000 | +0.000 | 0 of 1 | 0.38 | 0.60 |
| blend, model share 0.25 | expectation over the NB | all | 5 | +0.198 | +0.184 | +0.170 | +0.183 | 0.072 | worse | +0.0079 | -0.007 | 1 of 5 | 1.04 | 1.51 |
| blend, model share 0.25 | expectation over the NB | narrow histone | 2 | +0.498 | +0.506 | +0.456 | +0.481 | 0.174 | worse | +0.0054 | -0.003 | 0 of 2 | 2.56 | 1.96 |
| blend, model share 0.25 | expectation over the NB | broad histone | 2 | +0.056 | +0.046 | +0.064 | +0.056 | 0.018 | worse | +0.0143 | -0.014 | 0 of 2 | 0.60 | 1.44 |
| blend, model share 0.25 | expectation over the NB | accessibility | 1 | -0.120 | -0.183 | -0.192 | -0.158 | 0.078 | better | +0.0001 | -0.000 | 1 of 1 | 0.52 | 0.98 |
| blend, model share 0.25 | expectation, Poisson noise only | all | 5 | n/a | n/a | n/a | +0.055 | 0.072 | tie | +0.0065 | -0.003 | 2 of 5 | 0.88 | 1.37 |
| blend, model share 0.25 | expectation, Poisson noise only | narrow histone | 2 | n/a | n/a | n/a | +0.112 | 0.174 | tie | +0.0065 | -0.009 | 0 of 2 | 2.16 | 1.77 |
| blend, model share 0.25 | expectation, Poisson noise only | broad histone | 2 | n/a | n/a | n/a | +0.030 | 0.005 | worse | +0.0131 | -0.013 | 1 of 2 | 0.53 | 1.33 |
| blend, model share 0.25 | expectation, Poisson noise only | accessibility | 1 | n/a | n/a | n/a | -0.010 | 0.074 | tie | -0.0065 | +0.028 | 1 of 1 | 0.39 | 0.86 |
| blend, model share 0.25 | no tag cap | all | 5 | +0.006 | +0.007 | +0.007 | +0.007 | 0.072 | tie | -0.0004 | +0.001 | 0 of 5 | 0.83 | 0.94 |
| blend, model share 0.25 | no tag cap | narrow histone | 2 | +0.000 | +0.000 | +0.000 | +0.000 | 0.174 | tie | +0.0000 | +0.000 | 0 of 2 | 2.04 | 1.21 |
| blend, model share 0.25 | no tag cap | broad histone | 2 | +0.016 | +0.019 | +0.017 | +0.017 | 0.005 | worse | -0.0009 | +0.001 | 0 of 2 | 0.50 | 0.92 |
| blend, model share 0.25 | no tag cap | accessibility | 1 | +0.000 | +0.000 | +0.000 | +0.000 | 0.074 | tie | +0.0000 | +0.000 | 0 of 1 | 0.38 | 0.60 |
| blend, model share 0.25 | no tag cap, expectation | all | 5 | n/a | n/a | n/a | +0.202 | 0.072 | worse | +0.0076 | -0.007 | 1 of 5 | 1.08 | 1.53 |
| blend, model share 0.25 | no tag cap, expectation | narrow histone | 2 | n/a | n/a | n/a | +0.481 | 0.174 | worse | +0.0054 | -0.003 | 0 of 2 | 2.56 | 1.96 |
| blend, model share 0.25 | no tag cap, expectation | broad histone | 2 | n/a | n/a | n/a | +0.102 | 0.005 | worse | +0.0136 | -0.013 | 0 of 2 | 0.66 | 1.50 |
| blend, model share 0.25 | no tag cap, expectation | accessibility | 1 | n/a | n/a | n/a | -0.158 | 0.074 | better | +0.0001 | -0.000 | 1 of 1 | 0.52 | 0.98 |
| blend, model share 0.25 | predicted control | all | 4 | -0.074 | -0.069 | -0.059 | -0.069 | 0.072 | tie | -0.0025 | +0.010 | 3 of 4 | 0.94 | 0.99 |
| blend, model share 0.25 | predicted control | narrow histone | 2 | -0.150 | -0.138 | -0.121 | -0.139 | 0.174 | tie | -0.0094 | +0.016 | 2 of 2 | 1.89 | 1.09 |
| blend, model share 0.25 | predicted control | broad histone | 2 | +0.001 | +0.000 | +0.002 | +0.001 | 0.005 | tie | +0.0044 | +0.003 | 1 of 2 | 0.46 | 0.89 |
| blend, model share 0.25 | no control | all | 4 | -0.337 | -0.348 | -0.406 | -0.366 | 0.074 | better | -0.0822 | +0.110 | 2 of 4 | 0.49 | 0.87 |
| blend, model share 0.25 | no control | narrow histone | 2 | -0.826 | -0.848 | -0.960 | -0.882 | 0.174 | better | -0.0404 | +0.088 | 2 of 2 | 1.05 | 1.10 |
| blend, model share 0.25 | no control | broad histone | 2 | +0.152 | +0.151 | +0.148 | +0.150 | 0.005 | worse | -0.1240 | +0.132 | 0 of 2 | 0.23 | 0.69 |
| blend, model share 0.25 | no deduplication step | all | 5 | +0.055 | +0.048 | +0.037 | +0.048 | 0.072 | tie | +0.0089 | -0.056 | 2 of 5 | 0.88 | 0.96 |
| blend, model share 0.25 | no deduplication step | narrow histone | 2 | +0.239 | +0.242 | +0.238 | +0.239 | 0.174 | worse | -0.0027 | +0.004 | 0 of 2 | 2.23 | 1.26 |
| blend, model share 0.25 | no deduplication step | broad histone | 2 | +0.011 | +0.013 | +0.012 | +0.012 | 0.005 | worse | -0.0038 | +0.006 | 1 of 2 | 0.48 | 0.90 |
| blend, model share 0.25 | no deduplication step | accessibility | 1 | -0.227 | -0.270 | -0.316 | -0.261 | 0.089 | better | +0.0575 | -0.300 | 1 of 1 | 0.46 | 0.64 |
| blend, model share 0.25 | corrected processing | all | 5 | +0.165 | +0.168 | +0.166 | +0.166 | 0.072 | worse | +0.0006 | -0.002 | 1 of 5 | 0.90 | 0.94 |
| blend, model share 0.25 | corrected processing | narrow histone | 2 | +0.445 | +0.445 | +0.445 | +0.445 | 0.174 | worse | -0.0008 | +0.001 | 0 of 2 | 2.45 | 1.25 |
| blend, model share 0.25 | corrected processing | broad histone | 2 | +0.003 | +0.003 | +0.003 | +0.003 | 0.005 | tie | +0.0015 | -0.001 | 0 of 2 | 0.48 | 0.86 |
| blend, model share 0.25 | corrected processing | accessibility | 1 | -0.068 | -0.058 | -0.063 | -0.065 | 0.074 | tie | +0.0017 | -0.007 | 1 of 1 | 0.43 | 0.62 |
| blend, model share 0.25 | mean of the seeds' signals | all | 5 | n/a | n/a | n/a | -0.003 | 0.072 | tie | +0.0017 | +0.000 | 4 of 5 | 0.79 | 0.92 |
| blend, model share 0.25 | mean of the seeds' signals | narrow histone | 2 | n/a | n/a | n/a | -0.007 | 0.174 | tie | +0.0003 | -0.000 | 2 of 2 | 2.04 | 1.21 |
| blend, model share 0.25 | mean of the seeds' signals | broad histone | 2 | n/a | n/a | n/a | -0.005 | 0.005 | tie | +0.0052 | -0.005 | 2 of 2 | 0.45 | 0.88 |
| blend, model share 0.25 | mean of the seeds' signals | accessibility | 1 | n/a | n/a | n/a | +0.010 | 0.074 | tie | -0.0024 | +0.010 | 0 of 1 | 0.37 | 0.60 |
| blend, model share 0.25 | mean of the seeds' expectation signals | all | 5 | n/a | n/a | n/a | +0.184 | 0.072 | worse | +0.0070 | -0.004 | 1 of 5 | 1.04 | 1.51 |
| blend, model share 0.25 | mean of the seeds' expectation signals | narrow histone | 2 | n/a | n/a | n/a | +0.482 | 0.174 | worse | +0.0049 | -0.002 | 0 of 2 | 2.56 | 1.97 |
| blend, model share 0.25 | mean of the seeds' expectation signals | broad histone | 2 | n/a | n/a | n/a | +0.055 | 0.005 | worse | +0.0145 | -0.015 | 0 of 2 | 0.60 | 1.44 |
| blend, model share 0.25 | mean of the seeds' expectation signals | accessibility | 1 | n/a | n/a | n/a | -0.156 | 0.074 | better | -0.0036 | +0.016 | 1 of 1 | 0.52 | 0.99 |
| model alone | recipe v2 (score of the mean) | all | 5 | +0.000 | +0.000 | +0.000 | +0.000 | 0.089 | reference | +0.0000 | +0.000 | 0 of 5 | 0.84 | 0.94 |
| model alone | recipe v2 (score of the mean) | narrow histone | 2 | +0.000 | +0.000 | +0.000 | +0.000 | 0.207 | reference | +0.0000 | +0.000 | 0 of 2 | 2.67 | 1.31 |
| model alone | recipe v2 (score of the mean) | broad histone | 2 | +0.000 | +0.000 | +0.000 | +0.000 | 0.028 | reference | +0.0000 | +0.000 | 0 of 2 | 0.39 | 0.84 |
| model alone | recipe v2 (score of the mean) | accessibility | 1 | +0.000 | +0.000 | +0.000 | +0.000 | 0.058 | reference | +0.0000 | +0.000 | 0 of 1 | 0.37 | 0.60 |
| model alone | expectation over the NB | all | 5 | +0.168 | +0.166 | +0.158 | +0.163 | 0.089 | worse | +0.0040 | -0.001 | 2 of 5 | 1.08 | 1.53 |
| model alone | expectation over the NB | narrow histone | 2 | +0.444 | +0.459 | +0.439 | +0.446 | 0.207 | worse | +0.0066 | -0.002 | 0 of 2 | 3.29 | 2.06 |
| model alone | expectation over the NB | broad histone | 2 | +0.018 | +0.025 | +0.028 | +0.021 | 0.028 | tie | +0.0012 | +0.006 | 1 of 2 | 0.52 | 1.41 |
| model alone | expectation over the NB | accessibility | 1 | -0.086 | -0.139 | -0.146 | -0.118 | 0.066 | better | +0.0045 | -0.013 | 1 of 1 | 0.51 | 0.99 |
| model alone | expectation, Poisson noise only | all | 5 | n/a | n/a | n/a | +0.045 | 0.089 | tie | +0.0033 | +0.002 | 2 of 5 | 0.91 | 1.38 |
| model alone | expectation, Poisson noise only | narrow histone | 2 | n/a | n/a | n/a | +0.093 | 0.207 | tie | +0.0072 | -0.008 | 0 of 2 | 2.80 | 1.85 |
| model alone | expectation, Poisson noise only | broad histone | 2 | n/a | n/a | n/a | +0.023 | 0.028 | tie | +0.0050 | +0.001 | 1 of 2 | 0.46 | 1.30 |
| model alone | expectation, Poisson noise only | accessibility | 1 | n/a | n/a | n/a | -0.009 | 0.058 | tie | -0.0078 | +0.022 | 1 of 1 | 0.39 | 0.87 |
| model alone | no tag cap | all | 5 | -0.014 | -0.012 | -0.012 | -0.013 | 0.089 | tie | +0.0004 | -0.001 | 1 of 5 | 0.87 | 0.95 |
| model alone | no tag cap | narrow histone | 2 | +0.000 | +0.000 | +0.000 | +0.000 | 0.207 | tie | +0.0000 | +0.000 | 0 of 2 | 2.67 | 1.31 |
| model alone | no tag cap | broad histone | 2 | -0.036 | -0.030 | -0.030 | -0.034 | 0.028 | better | +0.0009 | -0.002 | 1 of 2 | 0.43 | 0.87 |
| model alone | no tag cap | accessibility | 1 | +0.000 | +0.000 | +0.000 | +0.000 | 0.058 | tie | +0.0000 | +0.000 | 0 of 1 | 0.37 | 0.60 |
| model alone | no tag cap, expectation | all | 5 | n/a | n/a | n/a | +0.156 | 0.089 | worse | +0.0045 | -0.002 | 2 of 5 | 1.12 | 1.55 |
| model alone | no tag cap, expectation | narrow histone | 2 | n/a | n/a | n/a | +0.446 | 0.207 | worse | +0.0066 | -0.002 | 0 of 2 | 3.29 | 2.06 |
| model alone | no tag cap, expectation | broad histone | 2 | n/a | n/a | n/a | +0.003 | 0.028 | tie | +0.0023 | +0.004 | 1 of 2 | 0.57 | 1.46 |
| model alone | no tag cap, expectation | accessibility | 1 | n/a | n/a | n/a | -0.118 | 0.058 | better | +0.0045 | -0.013 | 1 of 1 | 0.51 | 0.99 |
| model alone | predicted control | all | 4 | -0.078 | -0.069 | -0.058 | -0.069 | 0.089 | tie | -0.0001 | +0.012 | 3 of 4 | 0.99 | 1.00 |
| model alone | predicted control | narrow histone | 2 | -0.154 | -0.142 | -0.128 | -0.144 | 0.207 | tie | -0.0083 | +0.013 | 2 of 2 | 2.49 | 1.17 |
| model alone | predicted control | broad histone | 2 | -0.001 | +0.005 | +0.013 | +0.006 | 0.028 | tie | +0.0081 | +0.010 | 1 of 2 | 0.40 | 0.84 |
| model alone | no control | all | 4 | -0.427 | -0.481 | -0.437 | -0.451 | 0.089 | better | -0.0983 | +0.165 | 3 of 4 | 0.51 | 0.89 |
| model alone | no control | narrow histone | 2 | -1.063 | -1.150 | -1.056 | -1.097 | 0.207 | better | -0.0469 | +0.101 | 2 of 2 | 1.35 | 1.16 |
| model alone | no control | broad histone | 2 | +0.209 | +0.188 | +0.182 | +0.195 | 0.028 | worse | -0.1498 | +0.229 | 1 of 2 | 0.20 | 0.69 |
| model alone | no deduplication step | all | 5 | +0.087 | +0.074 | +0.054 | +0.073 | 0.089 | tie | +0.0102 | -0.038 | 2 of 5 | 0.92 | 0.98 |
| model alone | no deduplication step | narrow histone | 2 | +0.280 | +0.262 | +0.235 | +0.259 | 0.207 | worse | -0.0021 | -0.001 | 0 of 2 | 2.95 | 1.38 |
| model alone | no deduplication step | broad histone | 2 | -0.012 | -0.008 | -0.011 | -0.011 | 0.028 | tie | -0.0004 | -0.001 | 1 of 2 | 0.41 | 0.86 |
| model alone | no deduplication step | accessibility | 1 | -0.100 | -0.137 | -0.176 | -0.131 | 0.077 | better | +0.0561 | -0.187 | 1 of 1 | 0.44 | 0.64 |
| model alone | corrected processing | all | 5 | +0.180 | +0.179 | +0.174 | +0.178 | 0.089 | worse | -0.0044 | +0.001 | 1 of 5 | 0.95 | 0.97 |
| model alone | corrected processing | narrow histone | 2 | +0.457 | +0.453 | +0.445 | +0.453 | 0.207 | worse | -0.0007 | -0.000 | 0 of 2 | 3.22 | 1.39 |
| model alone | corrected processing | broad histone | 2 | +0.014 | +0.015 | +0.013 | +0.015 | 0.028 | tie | -0.0112 | +0.007 | 0 of 2 | 0.42 | 0.84 |
| model alone | corrected processing | accessibility | 1 | -0.044 | -0.041 | -0.048 | -0.046 | 0.058 | tie | +0.0020 | -0.006 | 1 of 1 | 0.42 | 0.62 |
| model alone | mean of the seeds' signals | all | 5 | n/a | n/a | n/a | -0.002 | 0.089 | tie | +0.0013 | +0.000 | 4 of 5 | 0.84 | 0.95 |
| model alone | mean of the seeds' signals | narrow histone | 2 | n/a | n/a | n/a | -0.002 | 0.207 | tie | +0.0005 | -0.001 | 2 of 2 | 2.67 | 1.32 |
| model alone | mean of the seeds' signals | broad histone | 2 | n/a | n/a | n/a | -0.007 | 0.028 | tie | +0.0045 | -0.003 | 2 of 2 | 0.39 | 0.85 |
| model alone | mean of the seeds' signals | accessibility | 1 | n/a | n/a | n/a | +0.007 | 0.058 | tie | -0.0037 | +0.011 | 0 of 1 | 0.37 | 0.60 |
| model alone | mean of the seeds' expectation signals | all | 5 | n/a | n/a | n/a | +0.165 | 0.089 | worse | +0.0033 | +0.001 | 2 of 5 | 1.09 | 1.53 |
| model alone | mean of the seeds' expectation signals | narrow histone | 2 | n/a | n/a | n/a | +0.450 | 0.207 | worse | +0.0065 | -0.002 | 0 of 2 | 3.30 | 2.07 |
| model alone | mean of the seeds' expectation signals | broad histone | 2 | n/a | n/a | n/a | +0.021 | 0.028 | tie | +0.0010 | +0.007 | 1 of 2 | 0.52 | 1.41 |
| model alone | mean of the seeds' expectation signals | accessibility | 1 | n/a | n/a | n/a | -0.118 | 0.058 | better | +0.0015 | -0.004 | 1 of 1 | 0.52 | 1.00 |

## M3. Jensen gap: expectation against the score of the mean, same core

| rendering | variant | group | n | top 1 %: variant / recipe v2 | whole track: variant / recipe v2 |
|---|---|---|---|---|---|
| model alone | expectation over the NB | all | 5 | 1.293 | 1.624 |
| model alone | expectation over the NB | narrow histone | 2 | 1.230 | 1.565 |
| model alone | expectation over the NB | broad histone | 2 | 1.321 | 1.675 |
| model alone | expectation over the NB | accessibility | 1 | 1.366 | 1.643 |
| model alone | expectation, Poisson noise only | all | 5 | 1.089 | 1.469 |
| model alone | expectation, Poisson noise only | narrow histone | 2 | 1.046 | 1.407 |
| model alone | expectation, Poisson noise only | broad histone | 2 | 1.154 | 1.551 |
| model alone | expectation, Poisson noise only | accessibility | 1 | 1.051 | 1.438 |
| model alone | mean of the seeds' signals | all | 5 | 0.997 | 1.006 |
| model alone | mean of the seeds' signals | narrow histone | 2 | 1.000 | 1.007 |
| model alone | mean of the seeds' signals | broad histone | 2 | 0.996 | 1.009 |
| model alone | mean of the seeds' signals | accessibility | 1 | 0.992 | 0.999 |
| model alone | mean of the seeds' expectation signals | all | 5 | 1.298 | 1.631 |
| model alone | mean of the seeds' expectation signals | narrow histone | 2 | 1.232 | 1.572 |
| model alone | mean of the seeds' expectation signals | broad histone | 2 | 1.326 | 1.680 |
| model alone | mean of the seeds' expectation signals | accessibility | 1 | 1.382 | 1.655 |
| blend, model share 0.25 | expectation over the NB | all | 5 | 1.301 | 1.628 |
| blend, model share 0.25 | expectation over the NB | narrow histone | 2 | 1.255 | 1.618 |
| blend, model share 0.25 | expectation over the NB | broad histone | 2 | 1.311 | 1.634 |
| blend, model share 0.25 | expectation over the NB | accessibility | 1 | 1.378 | 1.636 |
| blend, model share 0.25 | expectation, Poisson noise only | all | 5 | 1.095 | 1.474 |
| blend, model share 0.25 | expectation, Poisson noise only | narrow histone | 2 | 1.056 | 1.457 |
| blend, model share 0.25 | expectation, Poisson noise only | broad histone | 2 | 1.160 | 1.512 |
| blend, model share 0.25 | expectation, Poisson noise only | accessibility | 1 | 1.049 | 1.432 |
| blend, model share 0.25 | mean of the seeds' signals | all | 5 | 0.994 | 0.997 |
| blend, model share 0.25 | mean of the seeds' signals | narrow histone | 2 | 0.997 | 0.997 |
| blend, model share 0.25 | mean of the seeds' signals | broad histone | 2 | 0.994 | 0.997 |
| blend, model share 0.25 | mean of the seeds' signals | accessibility | 1 | 0.989 | 0.996 |
| blend, model share 0.25 | mean of the seeds' expectation signals | all | 5 | 1.304 | 1.632 |
| blend, model share 0.25 | mean of the seeds' expectation signals | narrow histone | 2 | 1.255 | 1.623 |
| blend, model share 0.25 | mean of the seeds' expectation signals | broad histone | 2 | 1.311 | 1.634 |
| blend, model share 0.25 | mean of the seeds' expectation signals | accessibility | 1 | 1.391 | 1.644 |

Rounding of the expectation: largest relative error on the samples 0.0349 (median 0.0087); distinct (mu, lambda, size) triples per render: median 5636771.
