# Covariate transform: PCR-duplicate removal (`dedup_on`), chunk C2

Code: `tools/t412/covfx/dedup.py` (transform), `tools/t412/covfx/validate_dedup.py` (validation).
Validation run: Solar Slurm job 513104 at commit `4c02747e`. It ran for 1 h 14 min on 8 cores (`sacct -j 513104 -o Elapsed,NCPUS`); the log is `/project/compbio-lab/mfa76/t412/covfx_work/dedup/out/val_513104.log`.

## Sources

1. samtools markdup marks duplicates from each read's position and orientation (single-end). For paired-end reads, it uses the template start and end:
   http://www.htslib.org/doc/samtools-markdup.html
2. Picard MarkDuplicates matches reads on the 5' position and orientation, and for pairs on both mates. It keeps the read with the highest base-quality sum:
   https://broadinstitute.github.io/picard/command-line-overview.html#MarkDuplicates
3. The ENCODE ChIP-seq pipeline marks duplicates with Picard (`REMOVE_DUPLICATES=FALSE`). It then removes them with `samtools view -F 1804` (single-end) or `-F 1804 -f 2` (paired-end), and `--no-dup-removal` keeps them:
   https://github.com/ENCODE-DCC/chip-seq-pipeline2/blob/master/src/encode_task_filter.py
   (`mark_dup_picard`, `rm_dup_se`, `rm_dup_pe`).
4. ENCODE library complexity in `pbc_qc_se` of the same file: positions are (chrom, start, end, strand). mt is the number of reads. m0 is the number of distinct positions. m1 and m2 are the numbers of positions with exactly 1 and exactly 2 reads. NRF = m0/mt, PBC1 = m1/m0, PBC2 = m1/m2.
5. Landt et al. 2012 define NRF and note that NRF falls as depth increases, because a library's complexity is exhausted: https://pmc.ncbi.nlm.nih.gov/articles/PMC3431496/
6. The DNase-seq pipeline also marks duplicates with Picard MarkDuplicates (test fixture `MarkDuplicates.picard`): https://github.com/ENCODE-DCC/dnase-seq-pipeline
7. Max's sprint 27 report says that single-end dedup keeps at most one read per position and strand, so strong peaks saturate. `cruxvault/INSTRUCTIONS/synthetic_data/GENERATOR.md` section 4 models this.

## Mechanism

Dedup keeps one read per (5' position, strand) for single-end data and one per fragment-end pair for paired-end data. This has two effects on a coverage track:

1. Library-wide PCR copies are removed. If the copy number does not depend on the signal, this is a uniform thinning, and it does not change CPM.
2. A 25 bp bin holds at most about 25 distinct 5' positions per strand (single-end). In a strong peak, many distinct molecules share a position, so the deduplicated count saturates. This lowers the top signal strata relative to the rest. Paired-end data has far more distinct end pairs per bin, so it saturates much less.

The data also show a third effect. Duplicates are slightly over-represented in high-count bins (signal exponent > 0). Possible causes are PCR jackpots and selection on the nodedup count.

## Formula

Per bin, x is the nodedup coverage and e is the extension in bins (the counts.h5 `ext_extsize` divided by 25).

    n = x / (2e)                       # 5' ends per strand and bin
    u = n / (1 + r w),  w = (x/xbar)^s, scaled so the x-weighted mean of w is 1
    k = Pe (1 - exp(-u / Pe)),  Pe = P (single-end) or P * pe_mult (paired-end)
    y = 2e k                           # deduplicated coverage, expected value

r >= 0 is solved per chromosome so that sum(y) = g sum(x). Here g = depth_reads(base) / depth_reads(nodedup) of the pair. When either row has no depth_reads, g = 1 - dup.<class>.rate. The term `u` matches the generator's nodedup arm, and `k` matches `ViewSim._dedup`. With rng, the draw is Binomial(x, y/x). The on to off direction is the approximate inverse; it is not validated.

## Measured parameters

`fit` used 60 `in_eic = train` experiments, stratified by class, on chr1. It ran a grid search on the pinned metric. The rates are medians of 1 - g by class.

| parameter | value | from |
|---|---|---|
| P (positions per bin and strand, single-end) | 40 | grid 2..1e4; single-end pairs |
| pe_mult | 4 | grid 1..1000; paired-end train pairs only (see caveat) |
| dup rate: DNase / ATAC / broad / narrow / control | 0.160 / 0.131 / 0.041 / 0.124 / 0.030 | median over the class's selected pairs |
| signal exponent: DNase / ATAC / broad / narrow / control | 1.0 / 0.0 / 0.25 / 0.25 / 1.0 | grid {0, 0.25, 0.5, 1} |

The fitted P = 40 is above the physical cap of about 25 distinct 5' positions per strand per 25 bp bin. The real data therefore saturate less than the physical cap predicts. The coverage approximation does not explain the gap. Capping window-averaged ends under-saturates a peak (the synthgen test below measured about 9% for a 6-bin peak), so a coverage fit should give a lower P, not a higher one. A likely cause is that mappable 5' positions are spread over more than one bin per strand.

The signal exponent and the cap are confounded. Both lower the share of the top strata. On train chr1, 58 single-end experiments were fit one at a time on a grid of (P, exponent), and the best P varied widely:

| best P | 2-8 | 12-25 | 40 | 64-100 | no cap (1e4) |
|---|---|---|---|---|---|
| experiments | 10 | 9 | 16 | 11 | 12 |

12 of 58 fit best with no cap, which means the exponent alone carries the shape there. Libraries with low complexity (g 0.3 to 0.65) preferred P = 2 and exponent 1. One shared P is a compromise. Source: `/project/compbio-lab/mfa76/t412/covfx_work/dedup/scratch/explore2.log` (Solar job 513082, train pairs only).

Caveat for pe_mult: no held-out pair is paired-end (`by_run_type` in result.json holds single-ended only). pe_mult = 4 comes from the few paired-end train pairs in the fit selection, so it is weakly identified and untested on held-out data.

## Validation

Pairs: nodedup view (dedup off) to base parent (dedup on). Metric: m_lr_signal (pinned). Identity: the nodedup track unchanged. Random: `random_params` (20 draws). Mode: val. Held-out experiments: 42, all single-end (21 narrow histone, 19 broad histone, 1 control, 1 DNase).

| part | mode | n_fit | n_held | transform | identity | random | gain vs identity [95% CI] | gain vs random [95% CI] | verdict |
|---|---|---|---|---|---|---|---|---|---|
| nodedup | val | 60 | 42 | 0.04437 | 0.07429 | 0.1216 | 0.02992 [0.02031, 0.04072] | 0.07725 [0.04797, 0.1066] | pass |
| nodedup_classrate (secondary) | val | 60 | 42 | 0.0554 | 0.07429 | 0.2971 | 0.01889 [0.01277, 0.02648] | 0.2417 [0.1955, 0.2888] | pass |

- Gain vs identity is the binding test. Gain vs random proves little: the random range of the exponent is 0 to 2 while the fit grid stops at 1, and the random arm (0.122) is worse than identity (0.074).
- The transform is deterministic (rng=None), so the transform and identity arms have no seed noise. The intervals are bootstrap intervals over the 42 experiments, which is between-experiment noise. The random arm averages 20 seeded draws.
- Per experiment, the transform beat identity in 41 of 42 experiments. The exception is ENCSR941QJQ, at 0.065 against 0.057. It beat random in 38 of 42.
- By class (transform / identity): narrow histone 0.067 / 0.105 (n 21), broad histone 0.022 / 0.040 (n 19), control 0.0056 / 0.0080 (n 1), DNase 0.039 / 0.139 (n 1).
- Secondary `common.metrics`, transform / identity: top1_err 0.043 / 0.086; lr_rmse 0.0035 / 0.0091; r25 0.982 / 0.980.
- Secondary `nodedup_classrate` blanks depth_reads, so g comes from the class rate. It still passes, which shows that the gain does not depend on the true kept fraction of the pair. That fraction does help: 0.030 against 0.019.
- Single-end against paired-end: all 42 held-out experiments are single-end. The paired-end row is not testable here.

## Wiring note for C9a

- STAGE "units". `to_priors` emits `dedup.positions_per_bin`, `dedup.pe_position_mult`, `dup.<class>.rate` and `dup.<class>.signal_exp`.
- `dup.<class>.rate` is synthgen's r in nodedup = u + Poisson(r u w). `to_priors` therefore emits r = d / (1 - d) from the duplicate share d = 1 - g: DNase 0.191, ATAC 0.151, broad 0.042, narrow 0.141, control 0.031.
- Advice: set `dedup.positions_per_bin` = 40 on units. Keep `dedup.pe_position_mult` at the version-4 value 100, because 4 is untested on held-out paired-end data.
- `tests/test_t412_covfx_dedup.py::test_to_priors_drive_synthgen_like_apply` feeds the `to_priors` keys to `ViewSim` (nodedup arm and `_dedup`). It compares the peak share with `dedup.apply` on the same nodedup track. With the cap alone, the two agreed within 12% (apply under-saturates by about 9%). With the fitted exponent (1.0 for DNase), they agreed within 25% only. The cause is that apply weights duplicates by the observed x, while synthgen weights them by the true rate.
- No `ViewSim` / `_gen_view` code change is needed. `signal_exp` > 0 already enables `dup_w`.

Verdict: pass
