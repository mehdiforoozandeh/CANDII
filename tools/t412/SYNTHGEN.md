# Synthetic training data for miniCANDI (t412)

Code: `tools/t412/synthgen.py`. Tests: `tests/test_t412_synthgen.py`. Solar job:
`tools/t412/synthgen_job.sh`. Design review and the ranked plan: `tools/t412/SYNTHGEN_REVIEW.md`.

## Rule

The generator builds every count from scratch. It reads no real experiment's counts. It reads two
real inputs: (1) the genome subset (`dna.h5`, `mask.h5`, `chrom_sizes.json`; real hg38 chr1, chr8,
chr21), so the DNA that miniCANDI reads is real; (2) the real `covariates.json`, whose vocabulary
holds every synthetic categorical value. Priors may come from measurements on `in_eic = train`
rows only (PI ruling). One optional third input exists: `--anchor-average`, an Average h5 over
`in_eic = train` rows. It is an aggregate of training rows, so it is a prior under the ruling. It
is off by default, because it ends the "reads no real counts" property; the PI decides its use.

## Model, in order

1. **Genome features** per 25 bp bin, from `dna.h5`: GC fraction, CpG count, k-mer uniqueness
   (fraction of positions whose canonical 24-mer occurs once in the chromosome), validity
   (`mask.h5`). Cached in `ROOT/synthgen/features.h5`.
2. **Shared annotation** per chromosome: an A/B compartment field (~1 Mb, tied to GC);
   TAD-like domains (log-normal, median 400 kb) with CTCF-like sites at the boundaries; genes at
   CpG-rich A-compartment bins (classes: housekeeping, tissue, Polycomb target; one tissue group
   each); enhancers near genes (Laplace offset, 20 kb scale) or in A; H3K9me3 heterochromatin
   in repeat-rich, B-compartment bins (12 % of bins).
   With `--anchor-average` (review item 1) the elements sit where real training cells have them:
   TSSs are drawn with weight (Average H3K4me3 / mean)^`anchor.power`; enhancers with the weight
   of Average H3K27ac + H3K4me1 divided by (1 + Average H3K4me3), linked to the nearest gene
   within 5 x `annot.enh_gene_dist_bp`; the gene body goes to the side with more Average
   H3K36me3; Average H3K9me3 adds to the heterochromatin score. A track that the Average lacks
   falls back to the DNA rule. Cell programs, emissions and reads are unchanged.
3. **Cell types** (`syn_c000`, ...) in tissue groups. Per cell: genes on or off (group-specific
   probability plus a TAD co-regulation term, so genes in one domain switch together), an
   expression level, active and primed enhancers, a compartment field (shared + group + cell), a
   copy-number field. Polycomb targets that are off carry an H3K27me3 domain and a bivalent TSS.
4. **Components**, i.e. the chromatin-state fields: impulses `tss enh enh_weak biv ctcf`
   (smoothed per assay to its peak width) and domains `body body3` (3'-ramped) `body5`
   (5'-decaying) `pc het bcomp`. The signal of assay a is
   `(floor + sum_c emission[a,c] * F_c) * exp(comp_beta[a] * compartment)`, normalized to mean 1.
   Each (cell, assay) signal is multiplied by its own smooth log-normal field (log sd
   `signal.assay_jitter_sd`, correlation length `signal.jitter_scale_bp`), shared by the views of
   the track. Each view multiplies the signal by a second field (log sd `view.rep_jitter_sd`),
   which stands for the biology that differs between two experiments on one cell type. Without
   these fields, two assays of one family were exact copies up to read noise, and two views
   differed by Poisson-like noise only.
5. **Reads** per view (one sequencing setup of one track). Expected units per bin:
   `lambda = D/lines / bins_total * [f * S + (1-f) * B] * gc_curve * mappability`, with
   `f = signal_frac[a] * lab snr`, `B` = copy number x (1 + open-chromatin bias), the GC curve
   `exp(gc_lin x + gc_quad x^2)` (x = GC - 0.42; lab + platform + view terms) and mappability
   `1 - repeat * exp(-(R_eff - k) / lambda_bp)` (`R_eff` = read length, + 120 bp for PE mate
   rescue). Units are ChIP fragment midpoints in 4 length classes, or DNase/ATAC cuts, drawn
   NB(lambda, nb_size). Counts follow the real ENCODE/MACS2 rule (pileup at bin centres): SE
   ChIP gives one strand per fragment, extended by the xcor estimate (true length + error, 40 bp
   SE, 20 bp PE); PE ChIP gives both mates (`depth_reads` = 2 x fragments, as in real PE rows);
   DNase/ATAC cuts cover 150 bp. `pr1`, `pr2` are binomial halves of the units, so
   `pr1 + pr2 = counts` exactly.
6. **Arms** (optional, `--arms`): `depth0.50/0.25/0.125` are binomial subsets of the base units;
   `mapq0` adds the reads the MAPQ filter removed; `nodedup` adds PCR duplicates (`dup.rate`).

## Sequencing setups (domain randomization)

Each track gets `--views` views of the same synthetic biology, so the model sees pure covariate
contrasts. View 0 is a training-typical setup of the class (count-weighted from eic_v1_3_1 train
base rows). View 1 is the blind setup with probability `setup.blind_view_frac` (default 0.5):
100 bp PE, "Michael Snyder, Stanford", OBI:0002049; DNase 76 bp PE, "John Stamatoyannopoulos,
UW", OBI:0002049. Every other view is randomized: read length in {36, 50, 75, 76, 100, 101, 150},
SE or PE, any lab and any single-term platform of the vocabulary, for every class. Lab and
platform effect strengths (`view_effects`): a value that the priors file fixes
(`lab.<lab name>.<param>`, `platform.<id>.<param>`, e.g. measured on training rows) holds for
every view of that label. Every other value is drawn per view from the `lab.*` and `platform.*`
distributions. An unmeasured effect is then a nuisance that no label predicts, and no fabricated
effect is tied to a real lab name. (Version 1 drew one random effect per label per seed.) The
effects of each view are in `synthgen/setups.tsv`. A blind view has an empty antibody with
probability `setup.blind_antibody_unknown_frac` (36 of 51 blind targets, COVSHIFT.md result 6).

## Controls (`--biology`)

`planted` is the default. `shifted` moves each assay of a cell along the chromosome by its own
offset: cross-assay and DNA-to-signal relations are destroyed, and the views of one track still
share their signal, so the covariate contrasts stay. `single` gives each cell one assay: the
sampler then forms view pairs only, with no cross-assay input.

## Covariates

Every row has real-vocabulary pipeline, version, lab, platform and antibody (the most frequent
antibody of the assay in eic_v1_3_1 train rows); `check_vocab` refuses anything else. Donors are
new strings (`syn_d000`, ...). The CovariateEncoder maps an unknown donor to id 0, so every
synthetic row has `donor_id = 0`. All synthetic rows have `in_eic = train`, `unit = pooled`,
`layer = uniform`. Views are base rows (`arm_knob` empty) with their own `experiment`, as real
br1/br2 base rows are; the sampler forms kind 2 pairs between views of one track and kind 3 pairs
within a view. View 0 has the smallest id, so it is the track's base view for `train_base` and
`two_step`. QC columns: `nsc`, `rsc` are heuristics of the realized signal fraction, `nrf`,
`pbc*` of `dup.rate`; `frip` is empty, as in real rows.

## Output

`ROOT/genome` (a symlink to `--genome`), `ROOT/measurements/<mid>/{counts,pr1,pr2}.h5` (uint32,
gzip, chunks 4096), `ROOT/tables/<name>/{measurements.tsv, pairs.tsv, withheld.tsv,
covariates.json}`, and the planted truth in `ROOT/synthgen/` (`priors_used.json`, `cells.tsv`,
`setups.tsv` with the effects of each view, `genes.tsv`, `features.h5`). Size: about 1 byte per bin
per measurement (0.98 measured); chr1 + chr8 + chr21 hold 17.6 M bins, so 18 MB per measurement.
The default (32 cells, about 11 assays per cell, 2 views) is about 680 measurements, i.e. 12 GB.
`generate --dry-run` prints the estimate. Speed: 0.56 us per bin per measurement on one core.

## Merge

`synthgen.py merge --real-tables T --syn-tables S --out ROOT --mix M [--syn-frac f]`.
Mixes: `synthetic` (synthetic rows only; score on the real tables, whose `covariates.json` is the
same file), `real_base` (real training rows keep base views only), `real_aug` (all real rows),
`real_base_syn`, `real_aug_syn`. Real validation and blind rows are kept unchanged.
`covariates.json` and `withheld.tsv` are copied byte-identical from the real tables.
`--syn-frac f` sets the synthetic share of training windows: the sampler draws a training cell
uniformly, so the share is `n_syn / (n_syn + n_real)` over training cells, and merge keeps the
first `round(f * n_real / (1 - f))` synthetic cells. `build_info.json` records the realized share.
Tune f on validation. `--rewrite-real-prefix OLD=NEW` moves real `counts_path`s to a copy.

## Average (`average_h5`)

The Average sums training-cell base rates per position. Policy: (1) synthetic-only tables: build
it over the synthetic tables (`synthgen.py average`; the job script does this). (2) Mixed tables:
keep the real run's `average_h5`, so real cells see the baseline Average. Synthetic cells then get
the real-cell Average, which carries no information about their synthetic gene layout. The
alternative is to build the Average over the merged tables; that gives synthetic cells a useful
Average, and it changes the Average of the real cells. The choice is an experiment arm.

## PRIORS schema

A flat dict of dotted keys. A priors file (`--priors`) may be flat or nested (nested keys are
joined with `.`); keys starting with `_` are ignored; numbers only. Missing keys keep the
defaults below. `priors_used.json` records the merged dict and any unknown keys. Defaults are
plausible values, not measurements, unless marked "measured".

| key | default | meaning |
|---|---|---|
| `genome.bins_total` | 1.24e8 | hg38 bins; depth refers to the whole genome |
| `genome.map_k` | 24 | k-mer length of the uniqueness proxy |
| `genome.map_lambda_bp` | 60 | repeat fraction decays with read length on this scale |
| `genome.pe_rescue_bp` | 120 | PE mate rescue, added to the read length |
| `annot.genes_per_mb` | 8 | gene density |
| `annot.gene_len_median_bp`, `annot.gene_len_sigma` | 20000, 1.1 | log-normal gene length |
| `annot.frac_housekeeping`, `annot.frac_pcg_target` | 0.35, 0.15 | gene classes |
| `annot.enh_per_mb`, `annot.enh_near_gene_frac`, `annot.enh_gene_dist_bp`, `annot.enh_ubiquitous_frac` | 40, 0.7, 20000, 0.2 | enhancers |
| `annot.ctcf_random_per_mb` | 10 | CTCF-like sites beyond TAD boundaries |
| `annot.tad_len_median_bp`, `annot.tad_len_sigma` | 400000, 0.5 | domains |
| `annot.comp_scale_bp` | 1e6 | compartment correlation length |
| `annot.het_frac` | 0.12 | heterochromatin share of bins |
| `annot.pc_domain_median_bp`, `annot.body5_decay_bp` | 20000, 5000 | Polycomb domain, 5' decay |
| `cells.n_groups` | 6 | tissue groups |
| `cells.p_on_housekeeping`, `cells.p_on_in_group`, `cells.p_on_out_group`, `cells.p_flip` | 0.95, 0.7, 0.05, 0.03 | expression program |
| `cells.tad_coreg` | 1.0 | logit weight of the domain co-regulation term |
| `cells.expr_sigma`, `cells.cell_expr_sigma` | 1.0, 0.3 | log expression level, gene and cell |
| `cells.p_enh_active_in`, `_out`, `_ubiq`, `cells.p_enh_primed`, `cells.p_ctcf` | 0.6, 0.05, 0.5, 0.5, 0.95 | enhancer and CTCF occupancy |
| `cells.comp_group_weight`, `cells.comp_cell_weight` | 0.5, 0.3 | compartment perturbation |
| `cells.cnv_sigma`, `cells.cnv_scale_bp` | 0.10, 5e6 | copy-number field (log sd, scale) |
| `signal.floor`, `background.open_bias` | 0.05, 0.25 | signal floor; input enrichment at open chromatin |
| `signal.assay_jitter_sd`, `view.rep_jitter_sd`, `signal.jitter_scale_bp` | 0.3, 0.2, 2000 | log sd of the per-(cell, assay) field and of the per-view field; their correlation length |
| `anchor.power` | 2 | exponent of the Average in the element weights (`--anchor-average`) |
| `emission.<assay>.<component>` | per family | weight of a component in an assay (36 x 11) |
| `width.<assay>` | 2 to 30 | peak width sd in bins for impulse components |
| `comp_beta.<assay>` | -0.3 to 0.2 | compartment modulation |
| `signal_frac.<assay>` | 0 to 0.55 | FRiP-like share of reads from signal (control 0) |
| `nb_size.<assay>` | 3 to 10 | NB size of unit counts per bin (all fragment length classes together). A count sums the units of about 7 bins (fragment length / 25 bp), so the NB size of a count is about 7 times larger |
| `depth.<class>.log2_mean`, `.log2_sd` | measured | log2 reads of base views, eic_v1_3_1 train |
| `frag.<chip class>.mean_bp`, `frag.sd_bp` | 180/200/200, 50 | ChIP fragment length |
| `xcor.err_se_bp`, `xcor.err_pe_bp` | 40, 20 | error of the extension estimate |
| `dup.rate` | 0.10 | PCR duplicate rate (nodedup arm, NRF/PBC) |
| `lab.snr_sd`, `lab.gc_lin_mean`, `lab.gc_lin_sd`, `lab.gc_quad_mean`, `lab.gc_quad_sd`, `lab.frag_sd_bp` | 0.25, 0, 1.5, -4, 3, 25 | distributions of the unmeasured lab effects (drawn per view) |
| `lab.<lab name>.snr`, `.gc_lin`, `.gc_quad`, `.frag_shift_bp` | absent | fix one lab's effect for all its views (a measured one) |
| `platform.gc_lin_sd`, `platform.nb_size_mult_sd` | 0.4, 0.2 | distributions of the unmeasured platform effects (drawn per view) |
| `platform.<id>.gc_lin`, `.nb_size_mult` | absent | fix one platform's effect |
| `view.snr_sd`, `view.gc_lin_sd` | 0.1, 0.2 | per-view jitter |
| `setup.blind_view_frac`, `setup.random_view_frac` | 0.5, 1.0 | view mix (see Sequencing setups) |
| `setup.blind_antibody_unknown_frac` | 0.7 | share of blind views with an empty antibody |
| `setup_weight.<class>.<i>` | measured counts | weight of typical setup i of a class |

Mapping for the covariate study (`cruxvault/results/t412/covstudy/priors.json`): a measured lab
GC curve goes to `lab.<lab>.gc_lin` / `gc_quad`; a measured lab signal-to-noise ratio, relative
to the mean lab, to `lab.<lab>.snr`; a measured FRiP-like share per assay to `signal_frac.<assay>`;
a measured read-length effect in repeats to `genome.map_lambda_bp`; a measured depth spread to
`depth.<class>.*`; an NB size per assay to `nb_size.<assay>`; the log sd of the ratio of two
experiments on one cell and assay (after depth scaling, above the Poisson part) to
`view.rep_jitter_sd`. The order of calibration is in `SYNTHGEN_REVIEW.md`, question 5.
