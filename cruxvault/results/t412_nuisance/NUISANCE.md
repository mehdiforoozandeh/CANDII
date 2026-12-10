# Nuisance bounds (t412, chunk C17)

Measured on 240 fold-free uniform-layer `in_eic = train` pooled base rows of `eic_v1_3_2_c3` (15 fold experiments excluded), chromosomes chr1, chr8, chr21. Slurm jobs: 513291, 513305. Code: `tools/t412/nuisance.py` at 7bacb9d14d659ca5cc2d322318f79cc30ce275fa.

Model: assay fixed effects + log2 depth, read length and run type + lab random effect (+ platform random effect for the GC slope and the dispersion), REML-EM. The group effects are the BLUPs (shrunk by their sampling error). `sd` is their SD over groups with >= 3 tracks; `lo` and `hi` are their 5th and 95th percentiles. The noise floor is the same SD after the group labels are permuted within assay (200 permutations). Log-scale parameters are in natural-log units.

| param | statistic | version-4 SD | measured SD | lo | hi | n groups | n tracks | tau (REML) | null SD median | null SD q95 | above floor |
|---|---|---|---|---|---|---|---|---|---|---|---|
| `lab.snr` | log_top1 | 0.224 | 0.167 | -0.176 | 0.124 | 3 | 118 | 0.186 | 0.00301 | 0.119 | yes |
| `lab.gc_lin` | gc_slope | 2.59 | 1.69 | -1.84 | 1.48 | 4 | 154 | 1.8 | 0.00926 | 0.478 | yes |
| `lab.frag_shift_bp` | ext_bp | 25 | 17.9 | -26.6 | 10.3 | 4 | 154 | 28.5 | 0.146 | 5.11 | yes |
| `platform.gc_lin` | gc_slope | 0.4 | 1.1 | -1.57 | 1.15 | 6 | 223 | 1.4 | 0.0171 | 0.384 | yes |
| `platform.nb_size_mult` | log_phi | 0.2 | 0.0745 | -0.0785 | 0.105 | 6 | 157 | 0.155 | 0.00663 | 0.247 | no |

Shrunken group effects (effect, tracks):

- `lab.snr`: Bradley Bernstein, Broad -0.0162 (53); Bing Ren, UCSD -0.194 (48); John Stamatoyannopoulos, UW +0.139 (17); Peggy Farnham, USC +0.071 (2); Michael Snyder, Stanford -6.66e-16 (0)
- `lab.gc_lin`: Bradley Bernstein, Broad -2.09 (67); Bing Ren, UCSD +1.3 (59); John Stamatoyannopoulos, UW -0.445 (25); Peggy Farnham, USC +1.52 (3); Michael Snyder, Stanford -0.283 (1)
- `lab.frag_shift_bp`: Bradley Bernstein, Broad +1.33 (67); Bing Ren, UCSD -28.5 (59); John Stamatoyannopoulos, UW -15.7 (25); Peggy Farnham, USC +11.9 (3); Michael Snyder, Stanford +31 (1)
- `platform.gc_lin`: OBI:0002001 +1.54 (86.5); OBI:0000703 -0.676 (39.3); OBI:0002002 -1.87 (38.3); OBI:0002000 -0.296 (32); NTR:0004974 -0.0385 (24); OBI:0002049 -0.141 (3); OBI:0002027 +0.658 (2.33); OBI:0002128 +0.669 (1); OBI:0002021 +0.152 (0.5)
- `platform.nb_size_mult`: OBI:0002001 +0.005 (75.5); OBI:0000703 -0.0417 (34); OBI:0002000 +0.13 (26); NTR:0004974 -0.0908 (12.5); OBI:0002002 +0.0327 (6); OBI:0002049 -0.00541 (3); OBI:0002027 -0.0233 (1); OBI:0002128 -0.00619 (1)

Nuisance bounds: 5 of 5 parameters measured
