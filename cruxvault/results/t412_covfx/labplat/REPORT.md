# C6: lab and platform transform (`lab_id`, `platform_id`)

Code: `tools/t412/covfx/labplat.py`, `tools/t412/covfx/validate_labplat.py`. Solar jobs: 513090 and 513091 (dev, training only), 513137 (held-out run). Work directory: `/project/compbio-lab/mfa76/t412/covfx_work/labplat/`.

## Sources

- Benjamini & Speed 2012, NAR 40:e72, [doi:10.1093/nar/gks001](https://doi.org/10.1093/nar/gks001). The GC bias of Illumina libraries is a unimodal function of the GC of the whole fragment. Fragments that are AT-rich or GC-rich are both under-represented. PCR is the main cause. The curve differs between libraries, even from one sample.
- Aird et al. 2011, Genome Biology 12:R18, [doi:10.1186/gb-2011-12-2-r18](https://doi.org/10.1186/gb-2011-12-2-r18). Library PCR (the polymerase, and the thermocycler ramp rate) sets most of the GC bias. A changed PCR protocol flattens the curve.
- Ross et al. 2013, Genome Biology 14:R51, [doi:10.1186/gb-2013-14-5-r51](https://doi.org/10.1186/gb-2013-14-5-r51). This study compared sequencing platforms and library preps. The GC-coverage curve depends on both.
- Dohm et al. 2008, NAR 36:e105, [doi:10.1093/nar/gkn425](https://doi.org/10.1093/nar/gkn425). The Illumina Genome Analyzer over-represents GC-rich regions.
- Teng & Irizarry 2017, Genome Research 27:1930, [doi:10.1101/gr.220673.117](https://doi.org/10.1101/gr.220673.117). ChIP-seq GC bias differs between labs and batches in ENCODE. A GC correction raised agreement between labs. GC also correlates with real binding, so a naive correction can remove signal.
- Platform ids, from the OBI ontology on EBI OLS: [OBI:0000703](https://www.ebi.ac.uk/ols4/api/ontologies/obi/terms?iri=http://purl.obolibrary.org/obo/OBI_0000703) Illumina Genome Analyzer II; [OBI:0002000](https://www.ebi.ac.uk/ols4/api/ontologies/obi/terms?iri=http://purl.obolibrary.org/obo/OBI_0002000) Genome Analyzer IIx; [OBI:0002027](https://www.ebi.ac.uk/ols4/api/ontologies/obi/terms?iri=http://purl.obolibrary.org/obo/OBI_0002027) Genome Analyzer IIe; [OBI:0002128](https://www.ebi.ac.uk/ols4/api/ontologies/obi/terms?iri=http://purl.obolibrary.org/obo/OBI_0002128) Genome Analyzer; [OBI:0002001](https://www.ebi.ac.uk/ols4/api/ontologies/obi/terms?iri=http://purl.obolibrary.org/obo/OBI_0002001) HiSeq 2000; [OBI:0002002](https://www.ebi.ac.uk/ols4/api/ontologies/obi/terms?iri=http://purl.obolibrary.org/obo/OBI_0002002) HiSeq 2500; [OBI:0002049](https://www.ebi.ac.uk/ols4/api/ontologies/obi/terms?iri=http://purl.obolibrary.org/obo/OBI_0002049) HiSeq 4000. COVSTUDY.md does not name the instrument of OBI:0002049; it is a HiSeq 4000. NTR:0004974 is an ENCODE new-term placeholder. I did not resolve it, because the ENCODE portal refused the fetch (HTTP 403).
- The counts are MACS2 fragment pileups with no GC normalization (`cruxvault/results/t412/covstudy/COVSTUDY.md`, counting rule). Thus the library's GC curve passes into the track. COVSTUDY.md section B gives a between-lab GC-slope SD of 2.6. That value is confounded with cell type, and depth adds -0.88 per doubling.

## Mechanism

PCR amplification during library preparation, and to a smaller degree the sequencer, multiply each fragment's rate by a smooth function of its GC fraction. The function depends on the lab protocol (polymerase, cycle number, ramp rate) and on the instrument. Labs also differ in ChIP enrichment, i.e. signal-to-noise. The platform can also change the NB dispersion at the sampling stage.

## Formula

The transform acts on the expected rate (`STAGE = "rate"`). It goes from setup f to setup t, with z = gc225(i) - 0.42:

    out(i) = x(i) * exp(c1 z + c2 z^2)
    c1 = (lab_t.gc_lin + plat_t.gc_lin) - (lab_f.gc_lin + plat_f.gc_lin),   c2 = lab_t.gc_quad - lab_f.gc_quad

- The Average has no lab, so its effects are 0.
- A label with no fitted value adds 0.
- The optional SNR step (`use_snr = 1`) is `S = max(b + k (x - b), 0.02 m)`, with `k = exp(log_snr_t - log_snr_f)`, `b` the control Average and `m` the mean of x. It is implemented and tested, but it is switched off (see the dev check).

Fit, per training experiment, on chr1: (1) form 20 GC-quantile bins; (2) take the log ratio of the bin-mean CPM, experiment over Average; (3) fit a quadratic by weighted least squares, giving (gc_lin, gc_quad). The lab effect is the median over the lab's experiments. The platform gc_lin comes from median backfitting of gc_lin = lab + platform, with the platform effects centred to a weighted mean of 0. A lab or platform label with fewer than 5 fit experiments gets no fixed effect.

## Measured parameters (job 513137; 214 training experiments, chr1; relative to the assay Average)

| label | gc_lin (SE) | gc_quad (SE) | n |
|---|---|---|---|
| lab Bing Ren, UCSD | 3.09 (0.51) | -11.8 (2.4) | 112 |
| lab Bradley Bernstein, Broad | -1.66 (0.32) | 0.10 (1.25) | 62 |
| lab Joseph Costello, UCSF | -1.29 (0.36) | -0.92 (1.75) | 23 |
| lab John Stamatoyannopoulos, UW | 2.06 (0.65) | -2.42 (2.93) | 17 |
| platform OBI:0002001 (HiSeq 2000) | 0.91 (0.52) | | 94 |
| platform OBI:0000703 (GA II) | -2.62 (0.74) | | 36 |
| platform OBI:0002000 (GA IIx) | 1.17 (0.77) | | 28 |
| platform OBI:0002002 (HiSeq 2500) | -1.37 (0.48) | | 27 |
| platform NTR:0004974 | 1.01 (0.60) | | 13 |

The per-experiment SD is 4.3 for gc_lin and 17.2 for gc_quad. The within-lab spread is therefore much larger than the differences between labs. `nb_size_mult` was not fitted. Here the reference is the Average, so a dispersion estimate would measure the biological difference between cells, not the read-level dispersion.

## Validation

Rows: pooled histone base rows (narrow and broad) of both layers, in the (class, lab) cells with at least 5 training experiments. No experiment has rows in both layers. The `uniform` layer alone gives 33 val experiments; with the `native` layer (Costello) there are the pinned 39. Design: `common.score_between`, metric `m_gc_curve` on chr8 + chr21, identity = the Average unchanged, random = 20 swaps of the (`lab`, `platform`) labels. Lower is better.

**Dev check (training rows only; experiments split in half by hash; 5 swaps; the form was frozen before the held-out run).** n fit 108, n held 106.

| form | transform | identity | random | gain vs identity [95% CI] | gain vs random [95% CI] |
|---|---|---|---|---|---|
| GC only (`use_snr = 0`) | 0.361 | 0.427 | 0.488 | 0.065 [0.029, 0.100] | 0.127 [0.090, 0.163] |
| GC + SNR (`use_snr = 1`) | 0.367 | 0.427 | 0.486 | 0.060 [0.021, 0.099] | 0.119 [0.085, 0.151] |

The SNR step added nothing, so the GC-only form was frozen (commit d60a3e39).

**Held-out (job 513137; 39 val experiments).**

| part | mode | n_fit | n_held | transform | identity | random | gain vs identity [95% CI] | gain vs random [95% CI] | verdict |
|---|---|---|---|---|---|---|---|---|---|
| signal | val | 214 | 39 | 0.393 | 0.4563 | 0.5076 | 0.06336 [-0.008551, 0.1334] | 0.1146 [0.0489, 0.1778] | fail |

- The transform beat identity in 22 of the 39 experiments. The mean gain (0.063) equals the dev gain (0.065), but its interval includes 0, so the part fails the pinned rule.
- Secondary (means over held-out experiments). `top1_err`: transform 0.546, identity 0.557, random 0.541. `r1k`: transform 0.712, identity 0.681.

**Fairness of the random arm.** The random arm is worse than identity: 0.508 against 0.456, and worse in 30 of 39 experiments. Swapped labels apply another lab's fitted curve, which hurts more than no curve. So "beats random" is an easy bar here. The informative comparison is the one against identity, and that one fails.

**Direct checks (control pairs, chr8 + chr21, `m_gc_curve` of one control against the other; not scored).**

| cell | what differs | identity | transform (a to b / b to a) |
|---|---|---|---|
| C18 | platform only (GA IIx vs HiSeq 2000; Ren lab, same donor) | 0.748 | 0.769 / 0.773 |
| C32 | nothing recorded (null) | 0.167 | 0.167 (no change) |
| C46 | nothing recorded (null) | 1.030 | 1.030 (no change) |

- In C18, the platform effect made the curve slightly worse.
- The two null pairs span 0.17 to 1.03. Thus the C18 difference (0.75) is inside the null range, and the platform effect cannot be separated from replicate noise in these pairs.

## Wiring note for C9a

- Stage `rate`. `to_priors` keys: `lab.<lab>.gc_lin`, `lab.<lab>.gc_quad`, `platform.<id>.gc_lin`, each with `_se`. No `snr` key (`use_snr = 0`). No `nb_size_mult` key, so both stay per-view nuisance draws in `view_effects`.
- The values are relative to the assay Average. `_gen_view` adds `P["gc_lin.<assay>"]` and the lab terms on top of `eta`. So C9a must not add an absolute lab curve, and the `lab.gc_quad_mean` of -4 must not be applied on top of a fitted value.
- The z of the fit uses `gc225 - 0.42`. `_gen_view` uses `box_mean(gc, 7) - 0.42`. These are close, but they are not the same window.
- Because the verdict is fail, my recommendation is to keep the version-4 nuisance draws for lab and platform. The fitted values could serve at most as the mean and SD of the draws.

Verdict: fail
