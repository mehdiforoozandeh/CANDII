# The average-transform generator

Index `i` is a 25 bp bin, `a` an assay, `l` one synthetic library (one track). Code:
`tools/t412/synthgen.py generate --biology average` (version 4).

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

Real libraries of one assay differ in two ways that no covariate records.

1. Enrichment strength `s_l`. Max's sprint 27 measured a factor of about 2.5 (one SD) between
   libraries of one assay. Model: `log s_l ~ Normal(0, sigma_s)`.
2. Local shape. A smooth log-normal field `z_l(i)` with log SD `sigma_z` and correlation length
   `L_z` (2 kb). It stands for the biology that differs between two cells or donors.

The signal of library `l` is `S_l(i) = eta_a(i) * z_l(i)`, renormalized to mean 1.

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
| `platform_id` | GC slope term; NB dispersion multiplier | measured where possible; else nuisance |
| `pipeline_id`, `pipeline_version_id` | the counting rule of the pipeline (ChIP or DNase/ATAC) | fixed per class |
| `antibody_id` | changes `s_l` (enrichment strength); empty for unknown | nuisance |
| `donor_id` | unknown donor (id 0); the field `z_l` carries donor-like shape changes | none |

A label with a measured effect gets that effect in every view. A label with no measured effect
gets a random effect per view, so the model learns it as noise and no false effect is tied to a
real lab name.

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

1. Units (fragments or cuts) per bin: `N_l(i) ~ NB(mean = lambda_l(i), size = r_a)`. The NB
   size `r_a` is per assay; the platform multiplies it.
2. Deduplication (when on). A bin holds `P` distinct read positions per strand (`P = 25` for
   single-end 5' ends; for paired-end the pair of ends gives far more positions). With `n`
   reads the expected number of distinct positions is `P * (1 - exp(-n / P))`. The kept count
   is drawn as `Binomial(P, 1 - exp(-n / P))`. Single-end strong peaks then flatten; paired-end
   peaks do not.
3. Coverage. Each unit adds one count to every bin its read (or fragment, or 150 bp cut window)
   covers, as the ENCODE pipelines count it.
4. Pseudoreplicates `pr1`, `pr2` are binomial halves of the units, so `pr1 + pr2 = counts`.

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
