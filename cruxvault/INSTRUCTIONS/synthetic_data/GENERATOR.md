# The average-transform generator

Index `i` is a 25 bp bin, `a` an assay, `l` one synthetic library (one track). Code:
`tools/t412/synthgen.py generate --biology average`. Version 6 is the current version. Its
priors file comes from `tools/t412/priors_v6.py build`. The technical details are in
`tools/t412/SYNTHGEN.md`, section "Version 6".

## 1. The ground truth

    eta_a(i) = A_a(i) / mean_i A_a(i)

`A_a` is the Average of assay `a`: the mean over training cells of counts per million reads
(`synthgen.py average`, which wraps `minicandi.dataset.build_average_h5`), with the paired-end
fold excluded. `eta_a` has mean 1, so it is a fold enrichment over the genome mean. The control
track `A_ctrl` (chipseq-control) gives the background shape `b(i)`, normalized the same way.

Known limit. `A_a` is built from processed counts: reads extended to the fragment, deduplicated,
mostly at the typical training setup (36 bp single-end). So `eta_a` already carries one
extension blur and the deduplication cap of strong peaks. Two cleaner sources exist and are the
planned upgrades: (1) the Average of the read-start store (unextended read starts), (2) the
Average of the no-deduplication arm rows. The quality checks (`QUALITY.md`) measure how much the
double blur costs.

Assays with few training cells (for example H2AK9ac, H3K9me2 and H4K12ac with one cell) have a
noisy average. That noise passes into the synthetic tracks of that assay.

## 2. Library variation (latent, not a covariate)

Real libraries of one assay differ in ways that no covariate records. Nothing here is tied to
a cell type: the parameters are per assay, and each synthetic library gets its own random draw.

1. Enrichment strength `s_l`: `log s_l ~ Normal(0, sigma_s)`. The value of `sigma_s` is per
   class: 0.745 for histone marks and 0.157 for DNase-seq and ATAC-seq. It was measured on real
   training libraries.
2. Library field `z_l(i)`, mean 1. It has two parts. The first part changes the height of each
   peak, with a log SD and a correlation length per assay. The second part is a broad domain
   field, with a log SD and a correlation length between 10 kb and 1 Mb. Both were fitted on
   232 real training tracks: each track was compared with the Average of the other training
   cells, after its global enrichment was removed, and the sampling noise of the track (from
   its two pseudoreplicates) was subtracted. An assay with fewer than 10 training cells takes
   the values of its assay class.

The signal of library `l` is `S_l(i) = eta_a(i) * z_l(i)`, renormalized to mean 1. The input
(control) library of a synthetic cell gets its own field in the same way, and the background
`b(i)` of the cell follows it.

The library field is the default. A control arm turns it off (`--library-var off`): the signal
is then the Average alone, and every other random draw stays the same. Round 1 of the generator
scores both arms. The reason: in the first check of the field, 13 of 23 assays were inside the
real range with the field, and 18 of 23 with the Average alone. That check used Poisson noise
only, and the fitted count noise below can change the result.

Before version 6, the field was one smooth log-normal field with a correlation length of 2 kb
and a hand-set SD.

## 3. One transform per covariate

The expected count of a fragment midpoint (or a DNase/ATAC cut) in bin `i` is

    lambda_l(i) = (D_l / G) * [ f_l * S_l(i) + (1 - f_l) * b(i) ] * g_l(i) * m_l(i)

| covariate (CANDI input) | transform | measured on |
|---|---|---|
| `log2_depth` | `D_l` scales `lambda`; reads are drawn, so low depth gives more noise and more zero bins. Depth arms are binomial thinning of the drawn units. | depth distribution per class, training base rows |
| signal fraction (latent, set by lab and antibody) | `f_l = f_a * s_l * snr(lab)`: how much of the library is signal, against background | FRiP-like share per assay, lab SNR |
| `read_length` | mappability `m_l(i)`: the kept fraction per mappability stratum as a function of `1/L` | covariate study, map strata |
| `run_type_pe` | single-end: each fragment gives one read on one strand, extended by an estimate `e = fragment + error` (error SD 40 bp); paired-end: both mates, true fragment (error 20 bp); paired-end also rescues mappability (mate rescue) | covariate study: extension model, SE to PE step |
| fragment length (via lab, QC `frag_len`) | fragments in 4 length classes around the library mean; each spreads its count over the bins it covers | measured extsize spread by lab |
| `dedup_on` | on: a read position can hold one read per strand; strong peaks saturate (section 4). Off: PCR duplicates are added, weighted toward high-count bins | Max sprint 27 (saturation); duplicate rate per class |
| `mapq_threshold` | 0: the reads that the MAPQ filter removes (low-mappability bins) are added back | mappability model |
| `lab_id` | GC curve `g_l(i) = exp(c1 x + c2 x^2)`, `x = GC(i) - 0.42`; SNR; fragment shift | measured per lab where the data allow; else drawn as a nuisance |
| `platform_id` | GC slope term (version 6: no NB dispersion multiplier, see section 4) | measured where possible; else nuisance |
| `pipeline_id`, `pipeline_version_id` | the counting rule of the pipeline (ChIP or DNase/ATAC) | fixed per class |
| `antibody_id` | changes `s_l` (enrichment strength); empty for unknown | nuisance |
| `donor_id` | unknown donor (id 0); the field `z_l` carries donor-like shape changes | none |

A label with a measured effect gets that effect in every view. A label with no measured effect
gets a random effect per view, so the model learns it as noise and no false effect is tied to a
real lab name. In version 6 each random lab and platform effect is clipped to the range of the
real lab and platform effects. That range was measured on real training tracks: GC slope per
lab and per platform, signal-to-noise per lab, and fragment-length shift per lab. Each range
comes from 3 to 6 labs or platforms, so many draws reach the limits.

The sequencing setups of the views follow the allocation in version 6: after the first view
(a typical training setup), each view takes one covariate cell of the blind test design, with
its lab, platform, read length, run type and a depth inside the cell's depth band
(`--allocation`). An assay with no such cell keeps the setups of section 5.

### As implemented in version 4 (commit 26684fea)

- The Average already holds the typical training setup's mappability. The generator divides
  it out first (`eta / max(m_typical, 0.05)`), so the view's own mappability acts once.
- The Average already is a real library mixture of signal and background, so `f_l` is not
  applied again. Enrichment acts around the background instead:
  `S_l(i) = max(b(i) + k_l * (eta_a(i) z_l(i) - b(i)), 0.02)`, with
  `k_l = s_l * snr(lab) * view jitter`. `k_l = 1` gives back the Average.

## 3b. Per-covariate research (2026-12-10)

The PI asked for one research agent per covariate. Each agent studies the mechanism (papers,
ENCODE pipeline documents and code, real data), writes the transform, and validates it on real
pairs that isolate the covariate (same experiment, one covariate changed). A transform is kept
only if it beats both no transform and a random transform on held-out experiments. Results go
to `cruxvault/results/t412_covfx/<covariate>/REPORT.md`; code to `tools/t412/covfx/`.

Version 5 wires the transforms that passed into `--biology average` under
`tools/t412/priors_covfx_v5.json`. Under the version-4 priors the output is unchanged, bit for
bit. Details and keys: `tools/t412/SYNTHGEN.md`, section "Version 5".

Wired:
- depth: depth arms thin the deduplicated base units, so each arm is a nested subset of the base.
- read length: the measured mappability slope per map stratum (`map.se_beta`, `map.pe_beta`).
- MAPQ: kept fraction per stratum, and MAPQ-0 reads = a local part (x the kept rate) plus a
  uniform part (x the mean rate). One key picks one parameter set for both: the k-scaled set
  by default, or least squares.
- deduplication: the cap `P (1 - exp(-n / P))` with P = 40 per strand, the paired-end multiplier
  100, and the measured duplicate rate per class.
  The duplicate weighting exponent (`dup.<class>.signal_exp`) keeps its version-4 value.
- library enrichment spread (prior only): log SD 0.745 for histone, 0.157 for accessibility.

Not wired:
- lab and platform: failed; the per-view nuisance draws stay.
- library transform: failed against a fair random transform.
- run type (single-end vs paired-end, and extension): did not beat a depth-matched null.
- pipeline and pipeline version: label only; no pair isolates them.

## 4. Sampling

1. Units (fragments or cuts) per bin: `N_l(i) ~ NB(mean = lambda_l(i), size)`. In version 6 the
   size is set per bin, so that the count of the bin has the dispersion
   `phi(mu) = a0 + a1 / mu` (variance `mu + phi mu^2`) at its mean `mu`. The values `a0` and
   `a1` were fitted per assay on 158 real replicate pairs (two biological replicates of one
   experiment), on chr1 and chr8. Seven assays have their own fit; the others take the fit of
   their assay class. ATAC-seq has no replicate pair and takes the DNase-seq class. As a
   check, the same estimator on the two pseudoreplicates of one library gave a dispersion
   near 0. A test of the zero counts found no excess zeros in any assay, so there is no zero
   inflation. Before version 6, the size was one hand-set constant per assay family.
2. Deduplication (when on). A bin holds `P` distinct read positions per strand (`P = 40` for
   single-end 5' ends; for paired-end the pair of ends gives 100 times more positions). With
   `n` reads the expected number of distinct positions is `P * (1 - exp(-n / P))`. The kept
   count is drawn as `Binomial(P, 1 - exp(-n / P))`. Single-end strong peaks then flatten;
   paired-end peaks do not.
3. Coverage. Each unit adds one count to every bin its read (or fragment, or 150 bp cut window)
   covers, as the ENCODE pipelines count it.
4. Pseudoreplicates `pr1`, `pr2` are binomial halves of the units, so `pr1 + pr2 = counts`.

Paired-end ChIP-seq in step 1. Real tracks count both reads of a paired-end fragment, and
each read is extended by the fragment length, so most fragments count twice. The noise fit used
single-end replicate pairs, so its dispersion holds no such doubling. The generator gives the
fragments the fitted dispersion of the same library read single-end, and the coverage step then
counts both reads, as the real tracks do. On real chr21 tracks, the variance-to-mean ratio at a
local mean of 0.4 was 1.36 for single-end controls (12 tracks) and 3.15 for paired-end controls
(2 tracks), so the real doubling is large.

### Not wired, and why

- The platform effect on count noise. Its spread between platforms was not larger than the
  spread after the platform labels were shuffled. The generator does not apply it.
- Run type (single-end against paired-end). No transform did better than a depth-matched null.
- Pipeline and pipeline version. They are labels only; no real pair changes only them.

### Quality-check sets

`--chroms chr21` makes a set with only chr21, for the quality checks. Such a set is not a part
of a full set: the Average and the library field are normalized over chr21 only.

## 5. Views and coverage of the covariate space

Each synthetic track gets several views of the same library: one at the class's typical setup,
one at the blind setup (100 bp paired-end, Snyder lab) with probability 0.5, and the rest at
random setups (read length in {36, 50, 75, 76, 100, 101, 150}, single-end or paired-end, any lab
and platform). Depth, deduplication and MAPQ arms add more views. The model then sees pure
covariate contrasts on the same ground truth.

## 6. Controls

- Label-only: the same rows and labels, with every covariate transform set to the typical setup
  (only the labels vary). It tests whether the modeled effects matter, or only extra data.
- Average-copy: `lambda = eta` with no transforms and Poisson noise only. It tests whether the
  gain is the Average itself.
- Shuffled: bins permuted within each track. It tests model capacity (the null of h111).
