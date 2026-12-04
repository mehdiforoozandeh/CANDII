---
title: Epi4D spec (draft)
kind: spec draft
created: 2026-12-01
status: PI rulings of 2026-12-01, 2026-12-02 and 2026-12-04 are in force; the 2026-12-04 decisions are in DECISIONS.md; build not started (PI)
decisions: "[[DECISIONS]]"
design: "[[DESIGN]]"
background: "[[BACKGROUND]]"
---

# Epi4D spec (draft)

Epi4D is the new extended dataset. The name means 4 dimensions: cell type, assay, genomic position, and measurement. Background and sources are in `BACKGROUND.md` in this folder.

## 1. Unit of data

- One instance is one genome-wide count track for (cell type, assay, measurement).
- A **measurement** is the full covariate vector of the track: experiment-level covariates (lab, platform, run type, read length, depth, antibody, donor) and processing covariates (pipeline, version, dedup, MAPQ filter, counting convention).
- A **view** is one measurement built from one set of reads. One BAM gives many views.

## 2. Inclusion rule (PI, 2026-12-01)

- An experiment enters only if its aligned reads (BAM) are available to us. Processed signal alone (bigwig, p-value) does not qualify.
- A track is worth adding if it helps separate one variation source from another (onion rule, unchanged).
- Public data only. EpiATLAS controlled access stays refused (ruling 5).
- Source order (PI, 2026-12-02): first, take released BAMs (ENCODE, public EpiATLAS). Second, align only the ChIP-Atlas experiments that fill an empty ladder rung, a rare mark, or a measurement stratum. A FASTQ-level run costs a median of 13.4 h per product (`onion data plan.md#raw-read-cost`).
- **This build (PI, 2026-12-04).** Released BAMs only. ENCODE: the released filtered BAM is the base view, on condition that our ENCODE filter reproduces ENCODE's filtered read count exactly on the pilot, per pipeline version. EpiATLAS: the assay's ENCODE filter applied to the public `noseq.bam`; aligner and centre are covariates. ChIP-Atlas: none; its candidates stay in the catalogue for a later FASTQ build. All FASTQ-level work is deferred.
- **Scope (PI, 2026-12-04).** The cell types with 3 or more panel assays (330), with at most 3 measurements per cell type x assay, picked greedily for covariate spread. Size: 330 cell types, 15 assays + control, 5,420 measurements. All near-duplicate cell types stay; similarity groups handle the bias (section 6).

- **Other data types (PI, 2026-12-02).**
  - Bulk RNA-seq enters as a cell-type input only, never as a target. Sources: ENCODE and EpiATLAS. Each RNA library is matched to its biosample at the closest level (same biosample, then same term and donor), and the match level is recorded.
  - CTCF and POLR2A ChIP-seq enter as assays, through chip-seq-pipeline2 like the histone marks. Other TF ChIP-seq is excluded, because most TFs exist in only 2 or 3 cell types.
  - WGBS (DNA methylation) is excluded. It is a per-CpG proportion and would need its own likelihood. Future work.

- **Assay panel (PI, 2026-12-02).** The ideal panel is (1) accessibility, (2) all histone marks, (3) CTCF and POLR2A, (4) ChIP input controls, and (5) bulk RNA-seq as an input. The final panel is decided after an availability survey of non-redundant, usable data across the three sources (`cruxvault/results/t399/AVAILABILITY.md`). Ruling after the survey (PI, 2026-12-02): the histone marks are the 6 core marks (H3K4me1, H3K4me3, H3K27ac, H3K27me3, H3K36me3, H3K9me3) plus the second tier (H3K4me2, H3K9ac, H3K79me2, H2AFZ, H4K20me1). The other marks are excluded, because almost all of their data is ChIP-Atlas reads in 7 to 70 cell types.
- **Controls (PI, 2026-12-02).** The ChIP input control is a full assay, both input and target. CANDI uses it when observed and predicts it when not, so the ChIP p-value conversion always has a control lambda.

## 3. Build in two phases (PI, 2026-12-01)

### Phase 1: acquire BAMs
- Catalogue every candidate experiment per source with its covariates and its BAM location.
- Download or align, and record the source, the file accession, and the md5.

### Phase 2: process each BAM into views
- **Base view.** The ENCODE-DCC pipeline convention for the assay (chip-seq-pipeline2, atac-seq-pipeline, dnase-seq-pipeline v3.0.0), with repository, tag and image digest recorded.
- **Variant views.** Counterfactual arms of the same reads. Each arm changes one covariate that our earlier work found consequential: the CAC testbed (counterfactual testbed for the covariate-aware head), the miniCANDI ablations, and the EIC failure analysis. Candidates: depth thinning, dedup on/off, paired-end to single-end, read-length crop, MAPQ filter, control mixing.
- Views are training augmentations. They teach CANDI the covariate effects. A held-out slice of views is the covariate-correction test set (D7, unchanged).
- View list (PI, 2026-12-04; replaces the arm list of 2026-12-02):
  1. On every measurement: the depth ladder (50%, 25%, 10%), the pseudoreplicate halves, and control mixing (25%, 50%; ChIP only; synthetic, labelled as such).
  2. Read-length crop emulation (36 and 50 bp) on every measurement, and paired-end to single-end emulation on every paired-end measurement. Both are BAM-level emulations of the FASTQ re-runs. Each must pass its emulation gate against the real FASTQ-built EIC rows (83 crop rows, 49 single-end rows in `eic_v1_3`) before it scales. A view that fails is dropped, and its rule is not tuned to pass. Recipes: `DESIGN.md` section 4.
  3. nodedup on every accessibility measurement (dedup is the second-ranked knob for DNase).
  4. nodedup and MAPQ 0 on a stratified 10% sample of the other measurements (about 540).
  - Every view follows an established ENCODE operation where one exists (PI, 2026-12-04).
  - Evidence for the list: the knob ranking `cruxvault/results/t133/ranking.tsv`.

## 4. Data space (PI, 2026-12-01)

- **CANDI's input and output are always in count space.** CANDI never reads or predicts p-value, fold-change, or normalized signal.
- **The counting convention follows ENCODE.** Counts start from the 5' end of each read and are then extended the way the ENCODE signal step does:
  - histone ChIP-seq and control: extend each read 3' by `fraglen`, the cross-correlation estimate (MACS2 `--shift 0 --extsize fraglen`);
  - ATAC-seq: Tn5 shift (+4 / −5), then a 150 bp window centred on the cut (`--shift -75 --extsize 150`);
  - DNase-seq: 5' cut, then a 150 bp window centred on the cut. This matches the MACS2 route that the EIC DNase truth used (ruling 19).
  - Paired-end mates are extended one by one, as the ENCODE pipelines do (BED mode, not BEDPE).
- The bin count is MACS2's `treat_pileup` without `--SPMR`, sampled at the bin-centre base 25 i + 12. It is an integer. The builder is `tools/onion_data/extended_counts.py` and `read_starts.scan` (task t400, PR #75). On 12 EIC tracks it matched MACS2 2.2.9.1 with 0 differing bins.
- **Store the read starts as the primary record.** Strand-specific 5' starts, plus `fraglen` per track, determine every convention above. Extended counts are derived from them. This keeps overlap counts and read-start counts available as ablations.
- Read overlap counts (today's `eic_v1_2` rule) become an ablation arm only.

## 5. Conversion to comparison spaces (PI, 2026-12-01)

- Every comparison with other methods happens in the competitor's own space. CANDI's counts are converted to that space by the ENCODE rule for that space.
- **Signal p-value.** The MACS2 Poisson rule, with the control lambda for ChIP-seq and the local treatment lambda for ATAC-seq and DNase-seq. This is already written (`src/candi/store/pval_from_counts.py`, `tools/onion_eval/signal_from_counts.py`). With extended counts, the old rescaling from overlap counts to pileup units (count × d / (rl + 25)) is no longer needed.
- **Fold change over control.** MACS2 `bdgcmp -m FE` on the same pileup and lambda. To be written.
- **Other spaces.** Set by the competitor survey (section 7).
- From a predicted distribution to one signal value: the expectation of the score under the predicted NB is the headline, and the plug-in of the NB mean is reported beside it (ruling 20, unchanged).

## 6. Split (PI, 2026-12-01)

- **Balanced on 3 of the 4 axes.** Train, validation and test have balanced distributions of cell types, assays and measurements. Position is not split (no chromosome split, D11).
- **Balance every consequential covariate, one by one.** Single-end vs paired-end, read length, depth, dedup, lab, platform and pipeline each get a per-split distribution check. The EIC failed on the single-end vs paired-end imbalance between its training and blind sets.
- **No biosample leakage.** All tracks of one biosample group go to the same split. The group joins replicates of one experiment, biosamples of one ENCODE term, biosamples of one donor, and isogenic replicates. If one replicate is in train, its partner is never in validation or test.
- **AlphaGenome 2.** The test set holds enough tracks outside AlphaGenome 2's training set for a fair comparison (ruling 34b).
- **Similarity groups (PI, 2026-12-04).** Cell types are grouped by the cell and tissue ontologies (CL, Uberon), refined by signal correlation after the canary. A whole group goes to one split. Training samples cell types with weight 1 / (group size).
- **Two test sets (PI, 2026-12-04).** Test A holds out whole similarity groups: zero-shot to unseen cell types, the headline. Test B holds out cell type x assay tracks inside training cell types: EIC-style, the only setting where Avocado-type competitors run. Validation mirrors both (agent).
- **Drawn now (PI, 2026-12-04).** The split is drawn from catalogue metadata before the build, and the test set is frozen. Test tracks are built first. A test measurement that fails its gate is refilled from the same stratum by a logged rule.
- Split fractions and the stratification search are the agent's choice, logged.

## 7. Competitor spaces (survey running 2026-12-01)

Survey of 2026-12-01, read from papers and official repos. Items marked "unverified" need a check against the PDF before we cite them.

| method | input | output space | transform | resolution | scored in |
|---|---|---|---|---|---|
| EIC (challenge and entrants) | MACS2 −log10 p | same | per team (arcsinh, quantile, log1p) | 25 bp mean | raw −log10 p; rescoring on single-end reprocessed, quantile-normalized truth |
| ChromImpute | Roadmap −log10 p | same | none | 25 bp | −log10 p |
| PREDICTD | Roadmap −log10 p | same | arcsinh | 25 bp | arcsinh |
| Avocado | −log10 p | same | arcsinh | 25 bp (+250 bp, 5 kb factors) | arcsinh |
| eDICE | −log10 p | same | arcsinh | 25 bp mean | arcsinh |
| AlphaGenome | DNA only | ATAC/DNase: 5' cut counts from BAM, shifted, total scaled to 100 M; ChIP: ENCODE fold change over control | divide by track mean, soft clip | ATAC/DNase 1 bp and 128 bp; ChIP 128 bp | Poisson + multinomial loss; unverified details |
| Corgi | DNA + expression vector | ENCODE processed bigwig, type not stated | scale, soft clip, mean pool | 64 bp | not read |
| Corgi+ (Corgi's imputation version) | DNA + 2,891-gene expression vector (FiLM) + the target cell's RNA-seq coverage (2 strands, 64 bp) + the per-assay mean training signal + the RNA-seq difference from its mean | same bigwigs as Corgi, then quantile-normalized per assay across samples | scale, soft clip, 64 bp pool, quantile normalization | 64 bp, on 14,395 selected sequences, not genome-wide | Pearson r on log fold change over the per-assay mean baseline (headline), plus raw r and r on the difference from the baseline; 14 held-out samples, 12 assays; Avocado and EpiGePT retrained on the same data |
| Borzoi / Flashzoi | DNA only | processed bigwig, type not stated | scale, soft clip, mean pool | 32 bp | not read |
| Enformer / Basenji2 | DNA only | processed bigwig, type not stated | clip 32, scale 2, mean pool | 128 bp (unverified) | not read |

Facts that bear on the spec:
- The EIC tracks are MACS2 signal p-values. Histone ChIP used chip-seq-pipeline2, with reads extended against the control. DNase and ATAC used the atac-seq-pipeline: 5' starts, a 150 bp window, and a local Poisson background. Filters were MAPQ ≥ 30, `-F 1804`, Picard dedup, at most 50 M reads, and pooled replicates. This is the same convention as section 4.
- The EIC scorer applies no arcsinh. Avocado, PREDICTD and eDICE score on arcsinh. So their MSE values are not comparable with EIC MSE values.
- AlphaGenome needs 2 spaces we do not have yet: 5' cut counts (our read-start store holds them) and fold change over control.
- For Corgi, Borzoi and Enformer, the ENCODE bigwig type was not found. OPEN: verify it from their data scripts before we pick a route. For Corgi and Corgi+, the paper's Supplementary Data 5 lists the ENCODE download links, so the file type can be read from it.
- Corgi+ is our closest competitor: it does cross-cell-type imputation and is conditioned on the cell's RNA-seq. Its loss is Corgi's Poisson-based loss plus an MSE term on the difference from the mean baseline. Weights are public (Zenodo 18630048, per the repo README; the paper cites Zenodo 20686797). Source: Aksu and Vingron, Nat Commun 2026 (PMC13370016), Results "Cross-cell type RNA-to-epigenomic data imputation with Corgi+" and Methods; read through Europe PMC on 2026-12-02.
- A fair Corgi+ comparison needs the target cell's RNA-seq. Bulk RNA-seq is now an Epi4D input (section 2), so a like-for-like comparison is possible. Ruling 36 (no single-cell RNA-seq conditioning) still holds. Corgi+ comparison (PI, 2026-12-02): both rows are reported. CANDI with RNA-seq input is the like-for-like headline; CANDI without RNA-seq is the second row.

Conversion routes from CANDI counts (to build or verify):
1. **−log10 p (EIC, ChromImpute):** the MACS2 rule (section 5). It exists.
2. **arcsinh(−log10 p) (Avocado, PREDICTD, eDICE):** route 1, then arcsinh.
3. **Fold change over control (AlphaGenome ChIP; likely Corgi and Borzoi ChIP):** MACS2 `bdgcmp -m FE` on the same pileup and lambda. To be written.
4. **5' cut counts (AlphaGenome ATAC and DNase):** from read starts; total scaled to 100 M.
5. **Corgi+ space:** the Corgi bigwig-type route, then 64 bp pooling, per-assay quantile normalization against the training samples, and log fold change over the per-assay mean baseline.
6. **Resolution:** pool our 25 bp output to 32, 64 or 128 bp. 25 does not divide 32, 64 or 128, so pooling needs a base-pair-weighted rule. Implementation detail, agent's call.

**Defensibility gate (agent proposal).** Each route is applied to the observed counts of real tracks. The result must match the file that ENCODE released for that track (the p-value or fold-change bigwig, averaged to the same bins). We report the agreement. A route that fails the gate is not used for a comparison. This is the evidence that the conversion is accurate and not tuned in CANDI's favor.

## 8. EIC data must be rebuilt (PI, 2026-12-01)

- `eic_v1_2` uses read overlap counts with no extension (`tools/t112/records.py` COUNT_RULE). This does not follow the ENCODE convention.
- The EIC tracks will be recounted under section 4, as a new store version. Every EIC accession is kept the same.
- Preferred source: the existing tagAligns (exact). Fallback: the read-start store (approximate, because starts are kept only per 25 bp bin).
- Rerun scope (PI, 2026-12-02): retrain the settled miniCANDI recipe on the extended counts, with read overlap as one ablation arm. Rerun other ablations only if the recipe's scores move beyond the noise floor.

## 9. Compute and storage estimate (2026-12-02; superseded for the build by PLAN.md)

Measured on 2026-12-02, unless marked as an assumption. The pilot (2026-12-02 to 12-04) replaced the compute assumptions below; the current budget is in `PLAN.md`.

- **Input.** ENCODE releases 15,328 unfiltered BAMs for the panel assays on GRCh38, totalling 70.4 TB (median 2.8 GB). The filtered BAMs (46.5 TB) are not needed, because every ENCODE filter can be applied to the unfiltered BAM. EpiATLAS adds about 4,750 non-ENCODE BAMs, of unknown size. Source: ENCODE search API, file_size field.
- **Output.** The EIC store holds 3,400 views in 363 GB on Nibi, i.e. about 107 MB per view with its pseudoreplicate halves. Assumption: about 13,000 experiments × 7 views gives about 9.7 TB.
- **Solar.** The lab node `cs-venus-03` has 48 CPU threads, 256 GB of RAM and 6.5 TB free on `/localscratch`, and it was idle when checked. `/project` has 11 TB free (90% full). An ENCODE BAM downloaded at 58 MB/s in one stream. ENA FTP was slow (0.26 MB/s).
- **Download time.** 70.4 TB at 58 MB/s is 14 days in one stream. Parallel streams were not measured.
- **Compute time.** Assumption: one pass per BAM builds all views, at about 2 job-hours per experiment, with 2 threads per job. On the lab node alone that is 13,000 × 2 / 24 ≈ 1,080 h ≈ 45 days. The 290 cell types with 5 or more assays are a fraction of this, and their count is not computed yet.
- **Transfer to Nibi or Fir.** Solar is not a Globus collection. The options are Globus Connect Personal installed in user space on Solar, or `rsync` over an SSH master opened with one Duo push. Assumption: 9.7 TB at 50–100 MB/s takes 1.2–2.3 days.
- **Landing space.** Nibi `/project` is full (4,534 of 4,657 GiB). Nibi `/scratch` holds 4.4 TB, with a soft quota of 20 TB (PI). Fir `/scratch` has 19 TiB and purges after 60 days.
- **Fair share.** The Nibi CPU fair share was 0.11 on 2026-12-02.
