# Depth transform (`log2_depth`): research, transform, validation

Code: `tools/t412/covfx/depth.py` (transform), `tools/t412/covfx/validate_depth.py` (scorer
driver), `tests/test_t412_covfx_depth.py`. Validation: Solar Slurm array 513074 (three tasks,
one per depth level), code at commit e86505d8. Date: 2026-12-10.

## Sources

1. Real depth arms of this table. `tools/onion_data/align_views.py::thin_nested` builds each
   arm from the parent's final pseudoreplicate halves (after the MAPQ filter and the
   duplicate removal). One seeded permutation ranks the fragments, and level q keeps the
   fragments of rank < round(q x n). The arms are nested, exact-size subsets. Checked on Solar:
   `ENCSR000AKP.pooled.uniform` base has `depth_reads` 90,955,258, and depth0.125 has
   11,369,408 (ratio 0.125000).
2. Counting rule (the `count_rule` field of each `provenance.json` on Solar): bin i counts the
   fragments that cover base 25i+12, as MACS2 `treat_pileup` without `--SPMR`. MACS2:
   <https://github.com/macs3-project/MACS>.
3. ENCODE ChIP-seq pipeline. Picard MarkDuplicates (or sambamba markdup) removes duplicates in
   `encode_task_filter.py`, which also computes the library-complexity QC (NRF, PBC1, PBC2):
   <https://github.com/ENCODE-DCC/chip-seq-pipeline2/blob/master/src/encode_task_filter.py>.
   Read subsampling in the pipeline is a random line subset of a tagAlign (`shuf`), as in
   `subsample_ta_se`:
   <https://github.com/ENCODE-DCC/chip-seq-pipeline2/blob/master/src/encode_lib_genomic.py>,
   <https://github.com/ENCODE-DCC/chip-seq-pipeline2/blob/master/src/encode_task_subsample_ctl.py>.
4. ENCODE library-complexity standards (NRF, PBC): Landt et al. 2012, Genome Research,
   <https://doi.org/10.1101/gr.136184.111>.
5. Binomial thinning of read counts as a model of lower depth: Robinson and Storey 2014
   (subSeq), Bioinformatics, <https://doi.org/10.1093/bioinformatics/btu552>.
6. Library saturation when more reads come from one library. Lander and Waterman 1988,
   Genomics, <https://doi.org/10.1016/0888-7543(88)90007-9>. Picard
   EstimateLibraryComplexity:
   <https://broadinstitute.github.io/picard/command-line-overview.html#EstimateLibraryComplexity>.
   preseq: Daley and Smith 2013, Nature Methods, <https://doi.org/10.1038/nmeth.2375>.

## Mechanism

Sequencing samples reads from a library. A lower depth of the same library keeps a random
subset of the fragments. In the real arms the subset comes from the final, deduplicated
tagAlign (source 1). Each fragment that covers a bin centre is kept or dropped as one unit. So,
given the parent count c of a bin, the view count is hypergeometric, i.e. Binomial(c, q) up to
terms of order 1/n_fragments. Fragment overlap correlates neighbouring bins, but it does not
change the per-bin marginal.

A real resequencing at lower depth differs in one way. It samples before the duplicate
removal. With fewer reads, fewer reads are duplicates, so the kept share is above q. The
Lander-Waterman / preseq curve gives this: distinct fragments = C (1 - exp(-N / C)) for a
library of C distinct molecules (source 6). The arms of this table do not contain this effect.
The real data cannot test it, and the transform does not model it.

## Formula

    q = 2^(log2_depth_to - log2_depth_from) x fraction_scale
    q <= 1, integer x:   E = q x;   draw = Binomial(x, q)
    q > 1,  integer x:   E = q x;   draw = x + Poisson((q - 1) x)     (untested; no saturation)
    non-integer x (an Average):     draw = Poisson(q x)

`log2_depth` is read from the row, or computed as log2 of `depth_reads`. The random transform
uses a uniform random `fraction` in [0.0625, 1] in place of q.

## Measured parameters

| parameter | value | n | where from |
|---|---|---|---|
| `fraction_scale` (count share per read share) | 1.00008 (0.50), 0.99987 (0.25), 0.99976 (0.125); committed 1.0 | 60 training experiments per level, chr1 | `depth.fit`, median over pairs; job 513074 |

## Validation table

Primary metric `m_ks25_raw` (KS distance of raw counts at 25 bp, valid bins of chr8 and
chr21; lower is better). Identity = parent counts unchanged. Random = binomial thinning with a
random fraction (mean of 20 draws). The transform prediction is one seeded integer draw.
Held-out experiments are the `in_eic = val` experiments.

| part | mode | n_fit | n_held | transform | identity | random | gain vs identity [95% CI] | gain vs random [95% CI] | verdict |
|---|---|---|---|---|---|---|---|---|---|
| depth0.50 | val | 60 | 42 | 0.0002956 | 0.2199 | 0.1383 | 0.2196 [0.1905, 0.2504] | 0.138 [0.1192, 0.1575] | pass |
| depth0.25 | val | 60 | 42 | 0.0003651 | 0.3708 | 0.1985 | 0.3704 [0.3273, 0.4155] | 0.1982 [0.1698, 0.2292] | pass |
| depth0.125 | val | 60 | 42 | 0.0003048 | 0.4759 | 0.2893 | 0.4756 [0.4252, 0.5268] | 0.289 [0.2506, 0.3295] | pass |

Seed noise. The KS distance between two independent draws of the transform (the seed-noise
floor of the metric) had a mean of 0.00020 at every level (max 0.00039, 0.00060, 0.00054). The
transform's KS to the real view (mean 0.0003 to 0.0004; max 0.0012 over 126 held pairs) is at
that floor. The gains are about 500 to 1,500 times the floor.

Secondary (`common.metrics`, mean over held-out experiments):

| part | zero_frac_err transform / identity / random | top1_err transform / identity | lr_rmse transform / identity |
|---|---|---|---|
| depth0.50 | 0.0002 / 0.1431 / 0.1097 | 0.0011 / 0.0832 | 0.0013 / 0.0394 |
| depth0.25 | 0.0003 / 0.2936 / 0.1656 | 0.0017 / 0.2088 | 0.0017 / 0.0944 |
| depth0.125 | 0.0003 / 0.4235 / 0.2549 | 0.0022 / 0.3855 | 0.0020 / 0.1599 |

Caveat on `ks25` of `common.metrics` (CPM scale). It was 0.16 to 0.22 for the transform, above
identity at depth0.50. This is an artifact of the CPM scale on discrete counts. The draw and
the real view have slightly different totals, so one count k maps to two CPM values, and the KS
statistic jumps by the mass of one atom. The raw-scale metric and the zero fraction do not have
this artifact. `r25` is low for the transform because the draw is independent of the real
view's own sampling; it does not measure the marginal.

Cost: sacct TotalCPU 26:58 + 31:16 + 34:16 = 92.5 CPU-minutes = 1.54 CPU-h (8 cores allocated
per task: 44,816 allocated core-seconds = 12.4 core-h). Wall time per held pair: 34.6 s,
40.1 s, 43.8 s.

## Wiring note for C9a

- Stage `units`. `synthgen.ViewSim.files` already thins the depth arms binomially, but it thins
  the units **before** `_dedup`, so a synthetic depth arm also gets a lower duplicate cap. The
  real arms thin **after** the duplicate removal (source 1). To match the real arms, thin the
  deduplicated units. This is a change in `ViewSim.files`.
- `to_priors` key: `depth.fraction_scale` (1.0), a multiplier on q. The base-view depth draw
  (`depth.<class>.log2_mean`, `depth.<class>.log2_sd`) is unchanged.
- Not tested: q > 1 (more depth than the parent) and the saturation of a real resequencing. No
  pair of this table has either.

Verdict: pass

## Review notes (foreman, 2026-12-10)

- The real depth arms were made by `thin_nested` (`tools/onion_data/align_views.py`), which keeps an exact-size subset of the parent's final fragments. The pass therefore checks that the transform reproduces this construction (whole-fragment units, realized fraction equal to the `depth_reads` ratio). It says nothing about a real resequencing at lower depth.
- The random arm is fair under the contract but weak: any rule with the correct q (for example Poisson(q·x)) would also beat it.
- The random-arm column holds the first draw's metrics (`common.score`), not a mean over draws.
- The sacct CPU figures and the ENCSR000AKP ratio come from Solar logs; they are not in result.json.
