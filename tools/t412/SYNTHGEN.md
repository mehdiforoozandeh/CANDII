# Synthetic training data for miniCANDI (t412)

Code: `tools/t412/synthgen.py`. Measured priors: `tools/t412/priors_map.py`. Realism gate:
`tools/t412/synth_gate.py`. Tests: `tests/test_t412_synthgen.py`. Job (Solar or Fir):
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
   `(floor + sum_c emission[a,c] * F_c) * exp(comp_beta[a] * compartment)`, normalized to mean 1;
   for a broad mark it is then `(1 - w) S + w D_a`, with `w = emission.<a>.dom` the domain share
   (0-0.95) and `D_a` the assay's **activity domains** (`domain_field`, mean 1): a genome-tied partition into segments of log-normal length (median
   `dom.len_bins.<a>`, 40-4000 bins = 1-100 kb), shared by all cells; in each cell the segments
   with the highest mean of the family's driver component (H3K36me3: `body3`; H3K79me2: `body5`;
   H3K27me3: `pc`; H3K9me3: `het`; H3K4me1: `enh` + `enh_weak`) are on until they cover
   `dom.cov.<a>` of the bins, each with a log-normal amplitude. The domain draws use their own
   random stream, so a priors file without domain weights gives the version-3 counts bit for bit.
   Each (cell, assay) signal is multiplied by its own smooth log-normal field (log sd
   `signal.assay_jitter_sd`, correlation length `signal.jitter_scale_bp`), shared by the views of
   the track. Each view multiplies the signal by a second field (log sd `view.rep_jitter_sd`),
   which stands for the biology that differs between two experiments on one cell type. Without
   these fields, two assays of one family were exact copies up to read noise, and two views
   differed by Poisson-like noise only.
5. **Reads** per view (one sequencing setup of one track). Expected units per bin:
   `lambda = D/lines / bins_total * [f * S + (1-f) * B] * gc_curve * mappability`, with
   `f = signal_frac[a] * lab snr`, `B` = copy number x (1 + open-chromatin bias), the GC curve
   `exp(gc_lin x + gc_quad x^2)` (x = GC - 0.42; lab + platform + view terms + the assay's
   calibrated `gc_lin.<a>`) and mappability.
   With `--features` (the covstudy features h5) mappability is the measured kept fraction per
   map stratum of the empirical proxy (`map_table`, see "Measured priors"); without it, the
   fallback `1 - repeat * exp(-(R_eff - k) / lambda_bp)` (`R_eff` = read length, + 120 bp for PE
   mate rescue). The kept rate is renormalized so that the realized reads equal the drawn depth
   (`depth_reads` counts reads after the MAPQ filter). Units are ChIP fragment midpoints in 4 length classes, or DNase/ATAC cuts, drawn
   NB(lambda, nb_size). Counts follow the real ENCODE/MACS2 rule (pileup at bin centres): SE
   ChIP gives one strand per fragment, extended by the xcor estimate (with `ext.empirical`: the
   measured extsize model, `draw_extension`; else true length + error, 40 bp SE, 20 bp PE); PE ChIP gives both mates (`depth_reads` = 2 x fragments, as in real PE rows);
   DNase/ATAC cuts cover 150 bp. `pr1`, `pr2` are binomial halves of the units, so
   `pr1 + pr2 = counts` exactly.
6. **Arms** (optional, `--arms`): `depth0.50/0.25/0.125` are binomial subsets of the base units;
   `mapq0` adds the reads the MAPQ filter removed; `nodedup` adds PCR duplicates
   (`dup.<class>.rate`, weighted per bin by (local rate)^`dup.<class>.signal_exp`).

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
| `signal.floor`, `background.open_bias`, `background.open_q` | 0.05, 1.0, 0.995 | signal floor; input enrichment at open chromatin: the open-chromatin field is scaled to 1 at its `open_q` quantile and capped there, so input is at most (1 + open_bias) x at open sites (version 2 divided by the field's mean and made input peaks of 10-100x: the control's top-1 % share was 0.20 against 0.04 measured, gate round 0, Fir job 9312880) |
| `background.field_sd`, `background.field_scale_bp` | 0, 1000 | log sd and correlation length of a smooth coverage field shared by every cell, assay and view (broad coverage structure that real tracks share). Added after gate round 0 (Fir job 9317413): without it the 1 kb cross-assay Pearson was 0.28 below measured and same-assay-across-cells 0.21 below |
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
| `map.empirical`, `map.floor_emp` | 0, 1e-3 | use the measured map-stratum model (needs `--features`); its floor |
| `map.base_log.<class>.<s>` | 0 | log kept fraction per map stratum s (0..8) at the class's typical setup |
| `map.typ_len.<class>`, `map.typ_pe.<class>` | 36 / 0 (ATAC 100 / 1) | the typical setup |
| `map.se_beta.<s>`, `map.pe_beta.<s>` (+ `_sd`) | 0 | 1/L read-length coefficient, single-end and paired-end parents |
| `map.sepe.<fam>.<s>` (+ `map.sepe_sd`), `map.sepe_anchor.<fam>` | 0; 76 / 36 / 100 | SE -> PE step at the anchor read length; fam chip, dnase, atac |
| `dup.<class>.rate`, `dup.<class>.signal_exp` | `dup.rate`, 0 | nodedup arm |
| `ext.empirical`, `ext.<class>.median_bp`, `ext.between_lab_logsd`, `ext.within_lab_logsd`, `ext.lab_tail_frac`, `ext.track_tail_frac`, `ext.tail_lo_bp`, `ext.tail_hi_bp` | 0, ... | extension model (`draw_extension`) |
| `lab.<lab>.ext_median_bp.<class>` | absent | a measured lab's median extension |
| `lab.<lab>.<param>_se` | absent | per-view SD around a fixed lab or platform value (log scale for `snr`, `nb_size_mult`) |
| `emission.<assay>.dom`, `dom.len_bins.<assay>`, `dom.cov.<assay>` | 0, 800, 0.08 | activity-domain share of the signal (0-0.95), median segment length (bins), coverage (`domain_field`) |
| `dom.len_sigma`, `dom.amp_sd`, `dom.select_sd`, `dom.edge_sd` | 0.8, 0.5, 0.5, 4 | log sd of segment lengths, of domain amplitude, of the per-cell selection noise; edge smoothing (bins). Choices, not measured |
| `gc_lin.<assay>` | 0 | per-assay GC slope added to every view's GC curve (calibrated) |

Mapping for the covariate study (`cruxvault/results/t412/covstudy/priors.json`): a measured lab
GC curve goes to `lab.<lab>.gc_lin` / `gc_quad`; a measured lab signal-to-noise ratio, relative
to the mean lab, to `lab.<lab>.snr`; a measured FRiP-like share per assay to `signal_frac.<assay>`;
a measured read-length effect in repeats to `genome.map_lambda_bp`; a measured depth spread to
`depth.<class>.*`; an NB size per assay to `nb_size.<assay>`; the log sd of the ratio of two
experiments on one cell and assay (after depth scaling, above the Poisson part) to
`view.rep_jitter_sd`. The order of calibration is in `SYNTHGEN_REVIEW.md`, question 5.

## Measured priors (`priors_map.py`)

`priors_map.py --priors priors.json --track-stats track_stats.tsv --out mapped.json` writes the
flat keys above from the covariate study (`cruxvault/results/t412/covstudy/`, prior rows only:
in_eic = train minus the shifted-setup holdout). The file's `_doc` repeats this table.

| generator keys | measured source (priors.json unless noted) | rule |
|---|---|---|
| `map.se_beta.<s>` | `covariate_effects.read_length.by_run_type.single-ended.inv_L.beta` (25 crop pairs) | g_SE(L) = b (1/L - 1/36); SD = pred 36to76 sd_boot / (1/36 - 1/76) |
| `map.pe_beta.<s>` | same, `paired-ended` (13 pairs) | read length under PE: weak |
| `map.sepe.chip.<s>` | `blind_setup_path.histone.steps.76SE_to_76PE` (11 se views) | PE: g = g_SE(76) + d + b_PE (1/L - 1/76); narrow, broad, control |
| `map.sepe.dnase.<s>` | `blind_setup_path.accessibility_dnase.steps.36SE_to_36PE` (3 se views) | anchor 36 bp |
| `map.sepe.atac.<s>` | minus `knobs.se\|1\|prior\|accessibility_atac.map_logratio` | anchor 100 bp; SE = sd / sqrt(n) |
| `map.base_log.<class>.<s>` | minus `knobs.mapq\|0\|prior\|<class>.map_logratio` | the MAPQ-0 view = kept + removed reads, so log kept = - log ratio; a missing top stratum = previous - 1.0; ATAC (no MAPQ-0 view) = narrow-histone value moved to 100 bp PE by the model |
| `map.typ_*.<class>` | `typical_setup` | |
| `lab.snr_sd` | `between_experiment.top1pct_frac.assay_fe.lab_effect_sd` = 0.24 | unmeasured lab (Snyder, Farnham) and every view: SNR drawn per view |
| `lab.gc_lin_sd`, `lab.gc_lin_mean` | gc_slope lab_effect_sd (2.6); control gc_slope median | |
| `lab.<lab>.snr`, `.gc_lin` (+ `_se`) | lab coefficients of the assay-FE model, labs with >= 5 prior histone/DNase tracks (Ren, Bernstein, UW, Costello) | centred on the lab mean; drawn per view within the coefficient's bootstrap SD |
| `dup.<class>.rate`, `.signal_exp` | `knobs.nodedup\|\|prior\|<class>` log_cov_ratio median; signal_logratio | rate = exp(median) - 1; exponent by a grid fit of log((1 + r w_k)/(1 + r)) |
| `ext.*`, `lab.<lab>.ext_median_bp.<class>` | `track_stats.tsv` extsize of prior ChIP tracks | lab medians for labs with >= 5 tracks in the class; other labs draw a median (between-lab log SD), replaced with probability 0.15 by U(300, max observed) (the heavy tail; the held-out Snyder H3K27ac had 402 bp against a median of 191, and that value is not planted); per-track tail 2 / 270 tracks >= 300 bp |
| `signal_frac.<assay>` | `biology.per_assay.<assay>.top1pct_frac` | calibrated by the gate, one step per round: x (top1_meas - 0.03) / (top1_syn - 0.03), step <= 2.5 |
| `floor.<assay>` | `top1pct_frac` | calibrated only when `signal_frac.<assay>` is at its cap 0.95 and top1 is still low: / the top1 correction (the shared floor 0.05 had capped DNase-seq, H3K4me3, H3K4me2 and H2A.Z near half their measured top-1 % share) |
| `width.<assay>` | `peak_len_bins_mean`, `acf_len_bins` | calibrated (assays with an impulse emission): x the measured / synthetic peak length ratio, only in rounds where the top-1 % share passes (a weak signal also shortens the called peaks); the autocorrelation length is reported only |
| `signal.assay_jitter_sd` | `biology.cross_assay_corr` (1 kb) | calibrated: + 1.5 x median (synthetic - measured) Pearson |
| `background.field_sd` | `biology.same_assay_across_cells` (1 kb) | starts at 0.5; calibrated: - 2.0 x median (synthetic - measured) Pearson |
| `dom.len_bins.<a>`, `dom.cov.<a>` (H3K36me3, H3K27me3, H3K9me3, H3K79me2, H3K4me1) | `biology.per_assay.<a>.acf_median` minus the input control's, `domain_frac` | tau = decay length of log(acf - acf_control) over lags 16-400; length = tau / (1 - cov), clipped 40-4000 bins; cov = median domain_frac |
| `emission.<a>.dom` | `acf_median` at lag 32 | starts at 0.5; calibrated: + 2 x (measured - synthetic), clipped to [0.02, 0.95] (a bounded share: a multiplicative weight grew without bound against the top-1 % calibration of `signal_frac`) |
| `gc_lin.<a>` | `gc_slope` | calibrated: + (measured - synthetic), step <= 6, assays with >= 3 measured tracks |
| shape donors | | an assay with no measured prior track (H3F3A once the paired-end fold is held out) copies `signal_frac`, `floor`, `width`, `gc_lin`, `nb_size` from its family's best-measured assay, else from H2AFZ (`_source.shape_donors`) |

Left at their defaults (not measured, or the measurement is not usable): `emission.*`,
`comp_beta.*`, `nb_size.*` (`nb_phi_local` is a coverage-level statistic and unreliable,
COVSTUDY.md B), `annot.*`, `cells.*`, `view.rep_jitter_sd`, `signal.jitter_scale_bp`,
`platform.*` (no platform effect is estimable for histone or DNase-seq), `lab.gc_quad_*`,
`xcor.err_*`, `frag.*` (unused when `ext.empirical`), `depth.*` (already measured),
`genome.map_*` (k-mer fallback only). The depth arms need nothing: the study confirmed binomial
thinning (variance ratio median 1.00).

Domain randomization within the measured uncertainty: each view draws three standard-normal
shifts (`map_z_se`, `map_z_pe`, `map_z_sepe` in `setups.tsv`), each moving its mappability term by
z x its SE for all strata together; a measured lab effect moves by its bootstrap SD per view; the
lab and platform effects for histone and DNase-seq that no prior row measures (Snyder, the blind
platform OBI:0002049) are drawn per view (log SD 0.24 on the signal share, SD 2.6 on the GC slope).

## Realism gate (`synth_gate.py`)

`synth_gate.py --tables ROOT/tables/<name> --features features.h5 --priors priors.json --out
gate.json` computes on the synthetic view-0 tracks the covariate study's own statistics
(`covstudy.profile_stats`, `biology`, `strat_sums`, `stratum_logratio`) and compares them with
priors.json. It prints a table (synthetic / measured, ratio or difference, pass or warn) and
writes it to `gate.txt` beside the JSON. Tolerances are in its docstring: top-1 % share within
x1.5, autocorrelation and peak length within x2, the median autocorrelation at lag 32 and 400
bins (0.8 and 10 kb: the broad-domain plateau and its decay) within 0.10, the domain fraction
within x1.5, zero fraction within 0.05, GC and map slope
within one between-lab SD, extension and coverage per million reads within x1.25, cross-assay and
same-assay-across-cells Pearson at 1 kb within 0.15 per pair (the statistic passes when the
median |diff| <= 0.10 and >= 70 % of pairs pass), read-length contrasts within 0.3 per map stratum
1-7 (the tail noise floor of the covariate study). A set written with `--counts-root` (another
cluster's paths) is read from ROOT/measurements/.

Calibration (`synthgen_job.sh` with `MAP=1 ROUNDS=k`): round r generates `CAL_CELLS` cells with
`priors_r<r>.json`, gates them, and `priors_map.py --prev priors_r<r>.json --calib gate_r<r>.json`
writes `priors_r<r+1>.json`; the last one is `ROOT/priors_final.json`, used for the set.

The gate also compares the within-assay spread across tracks (pooled robust SD of the residual
from the assay median; synthetic tracks of views 0 and 1 against the prior tracks of
`track_stats.tsv`): log top-1 % share (measured 0.48), log extension of ChIP tracks (0.21) and
zero fraction (0.068). The spread of log top1 calibrates `view.snr_sd`, and the spread of log
extension calibrates `ext.within_lab_logsd` (each: sqrt(old^2 + measured^2 - synthetic^2)).

## Held-out fold (`--exclude-experiments`)

The PI's paired-end fold (`tools/t412/pefold_exclude.txt`, 15 experiments) is removed from every
input that real data reaches: (1) the covariate study (`COVSTUDY_EXCLUDE=<file>` in covstudy.py,
run into its own `COVSTUDY_OUT`; priors.json records the list in `source.exclude_experiments`;
the fold's ENCSR539TKY has a MAPQ-0 view without a crop arm, so the mapproxy feature changes);
(2) `priors_map.py --exclude-experiments` (drops its track_stats.tsv rows and refuses a priors.json
aggregated with another list); (3) `synth_gate.py --exclude-experiments` (same check; spreads);
(4) `synthgen.py average --exclude-experiments` (the anchor Average); (5) `synthgen.py merge
--exclude-experiments` (every real row and view of those experiments, any in_eic, and their
pairs; `build_info.json` lists what was removed). The job script passes `EXCLUDE` to (2) and (3).
A row is excluded when its experiment, or the experiment prefix of its measurement id, parent or
subset source, is listed.

## Shape variation and the label-only control

A parent-session check (2026-12-08) re-predicted 42 validation targets with only the blind
covariate labels: median gwcorr fell 0.009 (95 % CI -0.025 to -0.002), against a blind gap of
0.36 vs 0.72. So the generator's variation budget goes into signal shape, which varies per view
independent of the labels: signal concentration (`view.snr_sd`, calibrated to the measured
within-assay spread of log top1; the between-lab SD alone is 0.24), extension (lab medians, the
per-view within-lab spread, and the heavy upper tail; the held-out Snyder H3K27ac had 402 bp
against a median of 191 and is not planted), and the background level (the signal share f, set by
the same per-view SNR draw). All ranges are measured on EIC training rows only.

The control arm is `priors_map.py --label-only calibrated.json --out control.json` (job:
`LABELONLY=1`, or `SET=<set>_labelonly` on Solar): every per-view and per-lab shape variation is
zeroed and the lab-tied effects are dropped, so the views of one track differ only in their
covariate labels and in the read-length / run-type mappability those labels imply.

## Calibrated sets and their reproduction on Solar

The calibrated priors are in the repo: `tools/t412/priors_calibrated_anchored.json` and
`tools/t412/priors_calibrated_unanchored.json` (the `priors_final.json` of the Fir calibration
runs). Each set (32 cells, 2 views, about 680 measurements, 8.8 GB of measurements) is generated
on Solar with seed 0 from `/project/compbio-lab/mfa76/t412/data/{genome,
aux/t412_covstudy_features.h5, aux/eic_v1_3_1_c3_average.h5, tables/eic_v1_3_1_c3/}`:

    cd /project/compbio-lab/mfa76/t412/code
    SET=anchored sbatch -w cs-venus-03 tools/t412/synthgen_job.sh
    SET=unanchored sbatch -w cs-venus-03 tools/t412/synthgen_job.sh
    SET=anchored_labelonly sbatch -w cs-venus-03 tools/t412/synthgen_job.sh
    SET=unanchored_labelonly sbatch -w cs-venus-03 tools/t412/synthgen_job.sh

The label-only priors (`priors_calibrated_<set>_labelonly.json`) equal `priors_map.py
--label-only priors_calibrated_<set>.json` byte for byte. The job needs `genome/{dna.h5, mask.h5,
chrom_sizes.json}` and `tables/eic_v1_3_1_c3/{covariates.json, withheld.tsv}` under the data
root. The realism gate runs only where `cruxvault/results/t412/covstudy/priors.json` exists, so
it is skipped on Solar (the code copy excludes the vault). The Fir runs peaked at 57 GB RSS with
12 workers, against the 64G request.

Reference checksums of the Fir runs (2026-12-08, jobs 9345004-9345007), to check a Solar
regeneration (`TABLES_SHA256`, first 16 hex digits; pairs.tsv and withheld.tsv are shared):

| set | measurements | measurements.tsv | pairs.tsv |
|---|---|---|---|
| anchored | 682 | 1169d7a45ff09009 | 950f38e7b172373a |
| unanchored | 682 | 10d8665bb25c45cb | 950f38e7b172373a |
| anchored_labelonly | 680 | a3f0ee1c3e7b69ee | 911a24887d9ba89e |
| unanchored_labelonly | 680 | 5f861b8b604ec47b | 911a24887d9ba89e |

Generation is deterministic for given priors, inputs, seed and `--counts-root` (independent of
the worker count; `test_regeneration_is_reproducible`). h5 datasets are written without
timestamps; `CONTENT_SHA256.tsv` (sha256 of the decoded arrays) and `TABLES_SHA256` check a
regenerated set against the Fir run independent of the h5 / zlib build.

## Version 5: the covariate transforms wired (`priors_covfx_v5.json`)

The per-covariate research (`cruxvault/results/t412_covfx/<name>/REPORT.md`, code in
`tools/t412/covfx/`) validated one transform per covariate against no transform and a random
transform on held-out experiments. Version 5 wires the transforms that passed into
`--biology average`. All new behavior is behind priors keys. Their defaults give the version-4
output bit for bit (`test_v4_priors_output_is_bit_exact`, digests saved before the change).

Wired:
- depth: depth arms thin the deduplicated base units (`depth.thin_after_dedup` = 1). The base is
  deduplicated once and cached, so every depth arm is a nested subset of the base, as in the
  real arms.
- read length: `map.se_beta.<s>`, `map.se_beta_sd.<s>`, `map.pe_beta.<s>`, `map.pe_beta_sd.<s>`
  from `covfx.readlen.to_priors` (crop 36 and crop 50 passed, and beat a depth-matched null).
- MAPQ: the kept fraction per stratum and new MAPQ-0 reads
  `lost(i) = q0_local[s] lam(i) + q0_uniform[s] mean(lam)` (`mapq0_lost`; mean over the valid
  bins of the chromosome; `lam` = the kept rate), drawn as Poisson. Version 4 used
  `lam0 (1 - m)`. `map.mapq_param_set` picks one set of (b, c) for both parts, so the base
  kept fraction and the drawn MAPQ-0 extras agree (foreman ruling 2026-12-10):
  "calibrated" (the value in the file): `map.base_log_cal`, `map.q0_local_cal`,
  `map.q0_uniform_cal`, all from the k-scaled b' = 1 + k (b - 1), c' = k c;
  "least_squares": `map.base_log`, `map.q0_local` (b - 1), `map.q0_uniform` (c).
  All come from `covfx.mapq.to_priors` (the calibrated set: `to_priors` of the k-scaled
  parameters). "" = version 4 (`map.base_log`, `lam0 (1 - m)`). A set needs `--features`.
- deduplication: synthgen's own `_dedup` form with `dedup.positions_per_bin` = 40 (on units) and
  `dedup.pe_position_mult` = 100 (version-4 value), and `dup.<class>.rate` from
  `covfx.dedup.to_priors` (already r = d / (1 - d)). `covfx.dedup.apply` is not used: it
  differs from `_dedup` by 9-25 %.
- library enrichment spread (a measured prior, not a transform): `library.enrich_logsd.<class>`
  = 0.745 for histone classes and 0.157 for accessibility classes (DECISIONS 2026-12-10).
  `enrich_logsd(P, assay)` falls back to `library.enrich_logsd` (0.9).

Not wired:
- lab and platform (labplat): failed (GC-curve gain inside the null); the version-4 nuisance
  draws stay.
- library transform: failed against a fair random arm; only its spread is used (above).
- run type, single-end vs paired-end (runtype se): did not beat the depth-matched null;
  `map.sepe.*` keep their version-4 values.
- run type, extension (runtype ext): its gain was denoising (a wrong-direction blur gained as
  much); `ext.*` and `xcor.*` keep their version-4 values.
- `dup.<class>.signal_exp`: kept at the version-4 calibrated values (foreman decision). The
  dedup chunk fitted its exponents with `apply`'s observed-count weighting, which `_dedup`
  does not use.
- `pipeline_id`, `pipeline_version_id`: label only (no isolating pair; mapq REPORT).

The file is `priors_calibrated_v3_anchored.json` (the version-4 priors) plus the keys listed in
its `_covfx.changed_keys`; every other key keeps its version-4 value
(`test_v5_priors_file_is_v4_plus_covfx_keys`). It was built from the committed
`default_params()` of each module (`to_priors`), plus `depth.thin_after_dedup` = 1, the k-scaled
MAPQ set, P = 40, pe_mult = 100 and the per-class library spread. On Solar, with the fold-free
(xpe) anchor Average and features, so the 15 fold experiments never enter:

    SET=covfx_v5 sbatch tools/t412/synthgen_job.sh                          # version 5
    SET=v3_anchored BIOLOGY=average \
        ANCHOR=$DATA/aux/eic_v1_3_1_c3_xpe_average.h5 \
        FEATURES=$DATA/aux/t412_covstudy_features_xpe.h5 sbatch tools/t412/synthgen_job.sh

`SET=covfx_v5` sets these two files itself; `SET=v3_anchored` has no anchor default.
Bit-exactness: `test_v4_priors_output_is_bit_exact` compares average-mode and planted-mode
digests against the output of the synthgen.py of commit 9092514e. Not checked:
the realism of the version-5 output on real-size data (the realism run does this).

## Version 6: the wave-1 fits wired (`priors_v6.py`)

Every version-6 change sits behind a priors key or a `generate` flag. With the keys absent (or
`""`) and no flag, the output equals version 5 bit for bit (`tests/test_t412_synthgen_v6.py`,
`test_v5_priors_output_is_bit_exact`; version 4: `test_v4_priors_output_is_bit_exact`).

Build the priors file from the fits (each fit module's `to_priors`):

    python tools/t412/priors_v6.py build --base tools/t412/priors_covfx_v5.json \
        --noise tools/t412/fits/noise_params.json --libvar tools/t412/fits/libvar_params.json \
        --nuisance tools/t412/fits/nuisance_bounds.json [--unwire mapq,readlen] --out P.json

The output holds a `_v6` block: the sha256 of every input, the assays filled from a class
entry, the parameters not wired, and the unwired components. `--unwire` takes the component
names `depth`, `dedup`, `mapq`, `readlen`, `enrich` and restores their version-4 keys
(`priors_calibrated_v3_anchored.json`, else the default). `mapq` also restores `map.base_log.*`:
the version-5 file changed it as part of the MAPQ wiring (`_covfx.wired`).

| key / flag | effect | source |
|---|---|---|
| `noise.model` = `"trend"`, `noise.a0.<assay>`, `noise.a1.<assay>`, `noise.zi.<assay>` | `ViewSim` draws the units with one NB size per bin, so the coverage count has dispersion `phi(mu) = a0 + a1 / mu` at its mean `mu`; replaces `nb_size.<assay>`; the platform NB multiplier is not applied | `fits/noise_params.json` (158 replicate pairs, chr1 and chr8; every assay `nb`, so `zi` = 0) |
| `library.var_model` = `"fitted"`, `library.{peak,field}_{logsd,scale_bp}.<assay>` | `_gen_cell_average` multiplies `eta` by `libvar.draw` (peak-height spread and domain field, mean 1) in place of the version-4 jitter; the control's draw multiplies the cell's background | `fits/libvar_params.json` (232 training tracks, chr8; field scale in [1e4, 1e6] bp) |
| `library.var_model` = `"off"`, or `generate --library-var off` | the Average alone: no library field; every other draw equals the `"fitted"` run with the same seed (the field has its own stream `[cell.seed, 13, chrom, track]`) | control arm of generator round 1 |
| `nuisance.<param>.lo/hi` and the SDs `lab.snr_sd`, `lab.gc_lin_sd`, `lab.frag_sd_bp`, `platform.gc_lin_sd` | `view_effects` clips each drawn lab and platform effect to the measured range (`nuisance.bound`); a value the priors fix is not clipped | `fits/nuisance_bounds.json` (3 to 6 groups per parameter, so draws are often clipped) |
| `generate --allocation <json>` | views after view 0 are allocation cells (`gaptable.draw_setup`), with the view depth drawn in the cell's log2 band; an assay without a cell keeps the version-5 rule | `fits/allocation.json` (35 cells, one per assay) |
| `generate --chroms chr21` | only the listed chromosomes are generated | for QC rounds |

Notes.
- The NB size per bin follows the coverage kernel (`ViewSim._kernel_moments`, `_trend_size`).
  A unit adds weight w_j to the coverage of the bin at offset j: 1 per DNase/ATAC cut window
  and per paired-end mate, 1/2 per strand window of a single-end fragment (its read is on one
  strand). With S1 = sum w_j and S2 = sum w_j^2: size = S2 / (S1^2 phi(S1 lam)). For DNase/ATAC
  (all w_j = 1 over 6 bins) this is `noisefit.units_size(lam, 6, a0, a1)`. `units_size` itself
  assumes w_j = 1, which misses the single-end strand split (coverage dispersion 25 % low in
  a test).
- Paired-end ChIP. Real tracks count every tagAlign line, so both mates of a fragment, each
  extended by the fragment length (`tools/onion_data/extended_counts.py`, EXT_RULE); a fragment
  adds 2 to the bins both mates cover. The noise fit used single-end pairs only (every histone
  pair; 8 of 10 control pairs), so phi holds no mate doubling. The generator therefore sets the
  unit size from the single-end moments of the same fragments, and the pileup adds the mate
  doubling once, as real PE tracks have it. Real chr21 check (job 513348, train/val pooled base
  rows, Fano = var / mean at local mean 0.40): control single-end 1.36 (median of 12 tracks),
  control paired-end 3.15 (2 tracks); odd share of nonzero bins 0.62 against 0.50. Version 6
  before this fix subtracted the doubling from the target instead, which left PE fragments with
  no overdispersion at means below about 1.
- The allocation depth is the drawn library depth before deduplication, as for every view;
  the `depth_reads` of a deduplicated base row is lower.
- ATAC-seq has no noise fit and no accessibility_atac noise class; it takes the
  accessibility_dnase class. H3F3A takes its class entry in both fits.
- Not wired: the platform NB-size multiplier (its platform spread, SD 0.075, was not above the
  permutation null, 95th percentile 0.247; `_v6.not_wired`); run type (no transform passed).
- A `--chroms chr21` set is for QC only. It is not a slice of a full set: the Average and the
  library field are normalized over the listed chromosomes, and the random streams differ.

`synthgen_job.sh`: `SET=v6` builds `$OUT/priors_v6.json` (unless `PRIORS` is given) and uses the
fold-free (xpe) Average and features; `UNWIRE`, `LIBVAR`, `ALLOCATION`, `CHROMS` pass through.
