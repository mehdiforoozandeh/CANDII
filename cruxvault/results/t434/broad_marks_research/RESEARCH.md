# Broad and repressive histone marks: why miniCANDI is weak there, and what to try next

Literature and web research, 2026-12-17. No experiment was run for this report. Every number has a source in section 6. Section 5 lists every point that I could not verify.

Terms used throughout:

- A broad mark is a histone mark whose enrichment covers domains of 10 kb to megabases at low fold enrichment (H3K9me3, H3K27me3, H3K36me3, H4K20me1, H3K79me2, and partly H3K4me1).
- A sharp mark is a histone mark with narrow, high peaks (H3K4me3, H3K27ac, H3K9ac).
- The cross-cell-type reference is the signal of the same assay at the same genomic position in other cell types of the training set, as an average or as a similarity-weighted combination.
- The top-1% error is the squared error in the 1% of bins that the model ranks highest.

## 1. Half-page answer

The difficulty is general. Every method family that reports results per mark is weaker on broad and repressive marks: imputation methods (ChromImpute, Ocelot), sequence-to-function models (Basenji), and hybrid models (dHICA, dHIT). The Basenji authors wrote that broad marks "remain challenging" and that H3K9me3 and H3K27me3 had low replicate consistency. Ocelot, the winning entry of the ENCODE Imputation Challenge (EIC), reported Pearson 0.807 on H3K4me3 and only "relatively low" correlations on H3K27me3, H3K4me1 and H3K9me3. This is the same list as the weak marks of miniCANDI.

Three causes have good evidence, and they point to different actions.

First, a missing input. ChromImpute measured that H3K36me3, H3K27me3 and H3K9me3 recover only 20 to 39% of full performance from the other marks of the same sample, against 92 to 100% for the H3K4 methylation and acetylation marks. For broad marks, the same mark in other samples is the most important feature. miniCANDI sees one cell type plus DNA in a 19.2 kb window, so it has no direct view of the cross-cell-type reference. Avocado stores it in per-position latent factors, Ocelot predicts the difference from it, and 8 of 23 EIC entries took it as an input. The observed gain from blending with a nearest-cell-type ridge regression is the expected symptom.

Second, a low noise ceiling at 25 bp. Broad marks have low fold enrichment, so the per-bin count is a few reads and the -log10 p-value target is dominated by sampling noise. The EIC paper reported a Spearman correlation as low as 0.037 between two processings of the same repressive-mark experiment, against up to 0.938 for H3K4me3 and DNase-seq. Part of the gap cannot be closed by any model at 25 bp.

Third, scale. Broad domains are longer than the 19.2 kb window, and the loss and the output are defined per 25 bp bin only. Domain callers work at 200 bp windows and merge over gaps. Sequence-to-function models gained from longer receptive fields on all data types.

The top-1% error is plausibly a joint product of the second cause and the count-to-p-value step. The Poisson p-value is convex in the count: at an expected background of 2 reads, 4 reads give 0.85 and 8 reads give 2.96. A small count overestimate in a bin with low background becomes a large signal error. The literature does not settle this point. A rendering experiment will settle it at low cost.

Recommended order: (1) measure the replicate noise ceiling per mark and score at pooled resolutions, to know the headroom; (2) put the cross-cell-type reference inside the model; (3) add a coarse-scale loss; (4) test the p-value rendering; (5) add large-window inputs of the same cell. A pretrained sequence encoder is the weakest lead: it breaks the EIC-only data rule, and sequence models are weakest on exactly these marks.

## 2. Is it a general difficulty?

Yes. Table 1 gives every per-mark statement that I could open in a primary source. Most papers put per-mark values in figures or supplements only. Those cells are marked "figure only".

**Table 1. Per-mark performance across methods.**

| Method (type) | Sharp active marks | Broad and repressive marks | Where in the source |
|---|---|---|---|
| ChromImpute (imputation, regression trees) | Genome-wide correlation 0.68 on average over all marks; per-mark bars figure only | Per-mark bars figure only. With same-sample features only, H3K36me3, H3K27me3 and H3K9me3 reach 20-39% of full performance; H3K4me1/2/3 reach 92-93%; acetylation marks 97-100% | Ernst and Kellis 2015, Fig. 2c, Fig. 6a and text |
| PREDICTD (tensor factorization) | H3K4me3: best genome-wide correlation 0.9391 | H3K36me3: genome-wide correlation as low as 0.0790 in one tissue | Durham et al. 2018, Results text |
| Avocado (deep tensor factorization) | Not reported per mark in the text | Not reported per mark in the text (Additional file 3) | Schreiber et al. 2020 |
| Ocelot (EIC winner; gradient-boosted trees plus a CNN) | H3K4me3 Pearson 0.807 (Avocado 0.660) | H3K27ac and H3K36me3 "around 0.5"; H3K27me3, H3K4me1, H3K9me3 "relatively low", no numbers | Li and Guan 2022, Results text citing Supplementary Fig. 1 |
| EIC, 23 entries | All entries had higher squared error on H3K4me3 than on H3K9me3, by about four orders of magnitude, because of dynamic range | Spearman between two processings of the same experiment: as low as 0.037 for repressive marks, up to 0.938 for H3K4me3 and DNase-seq, mean 0.453 over 48 tracks | Schreiber et al. 2023, Fig. 1C-D, Additional file 1 Fig. S6, Discussion |
| Basenji (sequence only, 131 kb input) | "Explained the most variance in DNase-seq and ChIP-seq for active regulatory regions" | Lower accuracy for H3K79me2 and H3K9me3; H3K9me3 and H3K27me3 had low replicate consistency | Kelley et al. 2018, Fig. 2B, 2D |
| Enformer, Borzoi, AlphaGenome (sequence only) | Histone ChIP-seq reported as one pooled group | No per-mark values in the main text | See section 5 |
| dHICA (sequence plus accessibility) | Peak auPRC in K562: H3K4me3 0.919, H3K27ac 0.718 | H3K27me3 0.575 with ATAC-seq and 0.360 with DNase-seq; H3K9me3 "performed poorly", no number | Wen et al. 2024, Table 1 |
| dHIT (nascent transcription to histone marks) | Active marks: Pearson 0.38-0.84, median 0.73 | H3K27me3 median 0.31, and 0.06 in mouse embryonic stem cells; H3K9me3 poor | Wang et al. 2022, Fig. 1e, Fig. 2a, Extended Data Fig. 2M |
| Histone marks to expression (reverse direction) | H3K4me3, H3K27ac, H3K9ac best (r above 0.73) | H3K9me3, H3K27me3, H3K36me3 weakest; H3K9me3 has the lowest correlation with every other mark | Murphy et al. 2025, Fig. 1A, Fig. 2A |

Two readings follow. First, the weak marks of miniCANDI are the weak marks of the field, including H3K4me1. Second, squared error on the p-value scale hides the problem, because broad marks have a small dynamic range. The EIC paper warned against comparing squared error across assays for this reason.

New relative to the literature wiki in this repository: the wiki holds the EIC four-orders-of-magnitude statement, the 0.037 Spearman value, the depth requirements of broad marks, and the mappability notes. The wiki does not hold the ChromImpute same-sample result (20-39%), the Ocelot per-mark statement and its difference-from-average design, the Basenji statement on replicate consistency, the dHICA, dHIT and peak-caller numbers, or the link from accessibility to replication timing and nuclear compartments.

## 3. Why are these marks hard?

### (a) Data quality and the replicate ceiling. Evidence: strong.

- Basenji: H3K9me3 and H3K27me3 "had low replicate consistency", and the authors expected better data to improve the modeling of repressive chromatin (Kelley et al. 2018, Fig. 2D, Supplemental Figs. S2-S3).
- A peak-caller comparison on 12 histone marks placed H3K9me3, H3K36me3 and H3K4me1 in the group with the lowest correlation between callers. H3K9me3 had low replicate consistency and lost most peaks when noise was added. The authors suspected that the depth was below saturation (Jeon et al. 2020, Figs. 2B, 3A, 5).
- ENCODE asks for 45 million usable fragments per replicate for broad marks, against 20 million for narrow marks (ENCODE histone standards; I read this through a search summary only, see section 5). Jung et al. 2014, already in the wiki, found no depth saturation for H3K27me3 and H3K9me3.
- The EIC value of 0.037 (Table 1) shows that a change in the duplicate-removal rule alone can almost erase the rank order of a repressive-mark track at 25 bp. A track that is this sensitive to processing has little reproducible signal at 25 bp.
- The current recipe of this project fits a shrinkage factor of 0.31 for repressive marks, against 0.70 to 0.73 for sharp marks and accessibility (`cruxvault/results/t434/recipe/RECIPE.md`). This means that about two thirds of the deviation of the model from the mean is not supported by the truth for repressive marks. It agrees with a low ceiling, but it does not separate model error from target noise.

### (b) Signal conversion. Evidence: suggestive.

- With a control, MACS2 takes the background rate from the control: the maximum of the genome-wide rate and the control rate in 1 kb and 10 kb windows (MACS documentation, `callpeak`). The treatment does not enter the background. Thus the statement "the local background flattens broad domains" holds only when no control is given. EIC tracks have a control.
- The stronger effect is low fold enrichment. The -log10 p-value is roughly linear in depth at a fixed fold enrichment (wiki page on processing knobs, from Koh et al. 2017). Broad marks at a fold enrichment of 1.5 to 3 yield values near 1, in the range of sampling noise.
- Domain callers show the right scale. MACS2 `--broad` links nearby enriched regions over a gap of 4 times the fragment or read length. SICER and its fast version epic2 use 200 bp windows and merge windows across gaps (commonly 600 bp). The enrichment unit for these marks is 0.2 to several kb, not 25 bp.
- The control matters more for broad marks, because the control sets the background at each locus and the enrichment is small. The current recipe mixes a predicted control with a class-average control. An error in that control moves a broad-mark p-value more than a sharp-mark p-value.

### (c) Biology. Evidence: strong for scale, suggestive for the specific covariates.

- Scale. Basenji: broad domains "depend more on distant sequence signals" and on spreading mechanisms that are not understood (Kelley et al. 2018). H3K36me3 follows transcribed gene bodies; the median human gene is about 25 kb (Murphy et al. 2025). Large organized domains of H3K9me3 and H3K27me3 reach megabases.
- Coupling to nuclear compartments and replication timing. Hi-C subcompartments differ in histone marks, replication timing and lamina association. One inactive subcompartment tracks H3K27me3. H3K9me3 with H3K36me3 marks the zinc-finger gene clusters, mostly on chromosome 19 (Rao et al. 2014, read through search summaries, see section 5).
- These large-scale states are predictable from accessibility alone. A model built on DNase-seq sites predicted replication timing with r = 0.87 (Gindin et al. 2014). Long-range correlations of DNase-seq or methylation arrays reconstruct the active and inactive compartments (Fortin and Hansen 2015). This matters for section 4: a megabase-scale summary of the accessibility that miniCANDI already has is a legal proxy for compartment and replication timing.
- Cell-type specificity. Roadmap found that quiescent, active-promoter and transcribed states are the most constant across 127 epigenomes. Enhancer states are the most variable, then bivalent promoters, then the Polycomb-repressed and heterochromatin states (Kundaje et al. 2015, Fig. 5a). Thus H3K36me3 is mostly shared, and H3K27me3 and H3K9me3 domains do vary between cell types. The EIC result and the blend result of this project show that the part reproducible at 25 bp is mostly the shared part. I found no source that gives the shared fraction of H3K9me3 or H3K27me3 signal as one number.

### (d) Mappability. Evidence: suggestive.

ENCODE treats H3K9me3 as an exception to its depth rule, because the mark is enriched in repeats and many reads do not map uniquely (ENCODE histone standards, through a search summary). Standard pipelines drop reads that map to several places. Mappability depends on read length and is computable from the reference (Karimzadeh et al. 2018, in the wiki). I found no study that measures how much H3K9me3 imputation error comes from mappability.

### (e) Loss and metric. Evidence: strong for the metric, suggestive for the loss.

- The EIC paper states that squared error on the p-value scale follows dynamic range, and that the average of the training cell types wins on several measures and loses when bins are ranked by the imputed signal (Schreiber et al. 2023, Fig. 3C-D, 3I-J). The top-1% error rewards a smooth, conservative prediction where the target is noisy.
- Top entrants transformed the target (arcsinh, log, quantile normalization). Ocelot reported that removing quantile normalization hurt most measures.
- Borzoi separates total coverage (Poisson term) from the shape along the sequence (multinomial term, weighted 5 times more), on targets compressed by a 3/4 power (Linder et al. 2025). AlphaGenome found histone ChIP-seq accuracy "relatively insensitive" to output resolution and predicts it at 128 bp (Avsec et al. 2026, Fig. 7a). A 25 bp target is finer than these marks need.

## 4. Ranked leads

The EIC-only rule here means: no outside experiments; annotation, sequence-derived tracks, augmentation and synthetic data are allowed.

**Lead 1. Measure the headroom first: replicate ceiling and pooled-resolution scores.**
- Change: no model change. (i) For each validation experiment of a broad mark, score one replicate against the other, or one half of the reads against the other half, with the board measures. (ii) Score the current predictions after pooling both prediction and truth to 200 bp, 1 kb and 5 kb.
- Why: causes (a) and (e) predict that the 25 bp ceiling is low and that the model is much better at 1 to 5 kb. If the model is at the ceiling at 25 bp, only target-side work (leads 3 and 4) can help.
- EIC-only rule: respected.
- Evidence: strong (Basenji, EIC Fig. S6, Jeon et al.).
- Cheapest test: the two scoring passes on the three pilot chromosomes. Cost: CPU hours.

**Lead 2. Put the cross-cell-type reference inside the model.**
- Change: give the model, for each output assay, the leave-one-out reference of the same assay from the training cell types, both as an input channel and as an offset on the log mean. Then go one step further than a plain average: weight the training cell types by similarity to the target cell type, as ChromImpute and the ridge regression do. Supply it at 25 bp and at 1 kb and 5 kb pooled scales.
- Why: ChromImpute showed that broad marks cannot be imputed from other marks of the same sample (20-39%) and need the same mark in other samples. Avocado, Ocelot and 8 of 23 EIC entries use this signal. The blend result of this project improves as the regression share rises. A model that sees the reference can learn where to trust it and where the target cell type differs.
- EIC-only rule: respected. The reference must exclude validation and blind cell types and must be leave-one-out in training.
- Evidence: strong.
- State in this repository: `src/candi/reference.py` implements a leave-one-out log-mean offset. The generated architecture page shows the offset is applied "only when a reference track is supplied", and an open task says the option is refused on the corpus-store path. I did not check whether any scored model trained with it.
- Cheapest test: no retraining. Refit the blend weight per mark class with the existing sweep outputs. If the best model share for broad marks is near zero, the model adds nothing there beyond the reference, and the in-model version is the next step on pilot chromosomes.

**Lead 3. Add a coarse-scale term to the loss, and consider a coarse output for broad marks.**
- Change: add the count likelihood on bins pooled to 200 bp, 1 kb and 5 kb, next to the 25 bp term. A further option is the Borzoi decomposition: one term for the total count of the window and one for its shape.
- Why: at 25 bp the broad-mark likelihood is dominated by sampling noise, so the gradient carries little domain information. Pooled counts have a higher signal-to-noise ratio. Domain callers and AlphaGenome work at 128 bp or coarser for these marks.
- EIC-only rule: respected.
- Evidence: suggestive. No source shows a per-mark gain from this loss on broad marks.
- Cheapest test: fine-tune the current checkpoint on pilot chromosomes with the added pooled term, for broad marks only. Compare the board measures and the pooled-resolution scores of lead 1.

**Lead 4. Test the count-to-p-value rendering for low-enrichment marks.**
- Change: render the signal in three ways from the same predicted distribution: (i) the p-value of the predicted mean (current); (ii) the expected p-value under the predicted Negative Binomial; (iii) the p-value of the predicted median. Also render with the background computed as MACS2 does (maximum of genome-wide, 1 kb and 10 kb control rates) from a smoothed control.
- Why: the p-value is convex in the count, so a small count excess over a low background becomes a large value (background 2: 4 reads give 0.85, 6 give 1.78, 8 give 2.96; my arithmetic). The predicted distribution is right-skewed, so mean, median and expectation differ most in the top bins. Theory does not fix the sign of the effect on the top-1% error. This rendering uses only the output of the model, so it is not a calibration on scored experiments.
- EIC-only rule: respected.
- Evidence: speculative. I found no source on this point for imputation.
- Cheapest test: re-render existing predictions on pilot chromosomes. Cost: CPU hours.

**Lead 5. Large-window inputs from the same cell type, and a longer context.**
- Change: add channels that summarize the available assays of the same cell at 5 kb and 100 kb over about 1 Mb around the window. A direct alternative is a longer window at a coarser token size.
- Why: domains exceed the 19.2 kb window. Megabase-scale accessibility predicts replication timing (r = 0.87) and compartments, which organize H3K9me3 and H3K27me3. Basenji gained on all data types from a longer receptive field. H3K36me3 gained most from a 40 kb window in Murphy et al.
- Caveat: the ChromImpute result (20-39%) limits how much same-cell information can give for these marks. This lead ranks below lead 2 for that reason.
- EIC-only rule: respected.
- Evidence: suggestive.
- Cheapest test: a regression probe without retraining. Add the pooled same-cell channels to the existing cross-cell ridge regression and read the error change on broad marks on one pilot chromosome.

**Lead 6. Static tracks from sequence and annotation.**
- Change: per-read-length mappability, GC and CpG density, repeat classes (LINE, LTR, satellite, zinc-finger clusters), gene bodies with strand, distance to the nearest transcription start site.
- Why: mappability sets where H3K9me3 reads can land. Gene bodies set where H3K36me3, H3K79me2 and H4K20me1 can be. CpG islands mark Polycomb targets.
- Caveat: the cross-cell-type reference and the control track already carry most of this position-specific information. The marginal gain after lead 2 may be small.
- EIC-only rule: respected for sequence-derived tracks. Gene and repeat annotation is not an experiment of the challenge, but it was built from outside data. The PI should confirm that annotation is allowed.
- Evidence: suggestive for mappability, speculative for the rest.
- Cheapest test: the same regression probe as lead 5, with these tracks as covariates on the residual after the reference.

**Lead 7. Per-mark-class loss weights or heads.**
- Change: raise the loss weight of broad marks, or give broad marks a separate decoder head at a coarse scale.
- Why: sharp marks with large counts can dominate a summed count likelihood. Ocelot dropped its neural network for H3K4me1 because the network did poorly on that one mark, which shows that one architecture does not fit all marks.
- EIC-only rule: respected.
- Evidence: speculative.
- Cheapest test: read the per-assay share of the training loss from an existing run before any training.

**Lead 8. A pretrained sequence encoder (Borzoi, Flashzoi, AlphaGenome). Not recommended now.**
- Why it is weak: sequence models are weakest on these marks (Basenji; dHICA). Ocelot found that DNA features gave under 3% of the feature contribution. One opposite note: dHICA found that sequence contributes more than accessibility for repressive marks.
- EIC-only rule: broken. These encoders were trained on ENCODE experiments outside the challenge data, and probably on the same cell types as the validation and blind sets.
- Evidence that it helps broad marks: none found.

**Not usable under the rule:** Hi-C, Repli-seq, DNA methylation, lamin maps and RNA-seq from outside the challenge. RNA-seq would be the most direct signal for H3K36me3. The count matrix of this project excludes RNA-seq (`DATA.md`).

## 5. What I could not verify

1. Per-mark accuracy of Enformer, Borzoi and AlphaGenome. The main texts report histone ChIP-seq as one group. The per-mark values are in figures and supplements that I could not open. The claim "these three models are weaker on broad marks" rests on Basenji and dHICA only.
2. Per-mark accuracy of eDICE (the page did not load), of Avocado (Additional file 3), and the per-mark bars of ChromImpute Fig. 2c.
3. The ENCODE histone standards page returned HTTP 403. The 45 million and 20 million fragment values and the H3K9me3 exception come from a search summary of that page.
4. Whether a longer context helps histone marks in particular. Enformer and AlphaGenome report context ablations pooled over assays or on expression. The Basenji statement covers "all data types" with no per-mark numbers.
5. The fraction of H3K9me3 or H3K27me3 signal that is shared across cell types. I found no single number.
6. The Rao et al. 2014 subcompartment facts and the SICER default window and gap (200 bp, 600 bp) come from search summaries and from memory. I did not open the papers. The lamina-associated-domain literature was not opened.
7. Any direct study of signal p-value against fold-enrichment tracks as an imputation target for broad marks. I found none. AlphaGenome uses fold change over control (from the wiki), which is a design choice and not a comparison.
8. The author lists of Murphy et al. 2025 and Jeon et al. 2020 are from memory. The DOIs or PubMed Central identifiers in section 6 are verified.
9. The top-1% error as an artifact of the p-value conversion (question 5) has no literature answer. The arithmetic in lead 4 is mine.
10. Whether any scored miniCANDI model used the reference offset. I read the module and the architecture page only.

## 6. References

- Avsec et al. 2021. Effective gene expression prediction from sequence by integrating long-range interactions (Enformer). Nature Methods 18:1196. PMC8490152.
- Avsec et al. 2026. Advancing regulatory variant effect prediction with AlphaGenome. Nature. doi:10.1038/s41586-025-10014-0. PMC12851941.
- Durham, Libbrecht, Howbert, Bilmes, Noble 2018. PREDICTD. Nature Communications 9:1402. doi:10.1038/s41467-018-03635-9. PMC5895786.
- ENCODE Project. Histone ChIP-seq data standards and processing pipeline. https://www.encodeproject.org/chip-seq/histone/ (not opened, HTTP 403).
- Ernst and Kellis 2015. Large-scale imputation of epigenomic datasets (ChromImpute). Nature Biotechnology 33:364. PMC4512306.
- Fortin and Hansen 2015. Reconstructing A/B compartments as revealed by Hi-C using long-range correlations in epigenetic data. Genome Biology 16:180. PMC4574526.
- Gindin, Valenzuela, Aladjem, Meltzer, Bilke 2014. A chromatin structure-based model accurately predicts DNA replication timing in human cells. Molecular Systems Biology; arXiv:1403.2574 (abstract read through a search summary).
- Hawkins-Hooker et al. 2023. Getting personal with epigenetics (eDICE). Nature Communications. doi:10.1038/s41467-023-40211-2 (not opened).
- Jeon et al. 2020. Comparative analysis of commonly used peak calling programs for ChIP-Seq analysis. Genomics and Informatics. PMC7808876.
- Karimzadeh, Ernst, Kundaje, Hoffman 2018. Umap and Bismap: quantifying genome and methylome mappability. Nucleic Acids Research (from the wiki).
- Kelley et al. 2018. Sequential regulatory activity prediction across chromosomes with convolutional neural networks (Basenji). Genome Research 28:739. PMC5932613.
- Koh, Pierson, Kundaje 2017. Denoising genome-wide histone ChIP-seq with convolutional neural networks (Coda). Bioinformatics (from the wiki).
- Kundaje et al. 2015. Integrative analysis of 111 reference human epigenomes. Nature 518:317. PMC4530010.
- Li and Guan 2022. Asymmetric predictive relationships across histone modifications (Ocelot). Nature Machine Intelligence. doi:10.1038/s42256-022-00455-x. PMC9075108.
- Linder, Srivastava, Yuan, Agarwal, Kelley 2025. Predicting RNA-seq coverage from DNA sequence as a unifying model of gene regulation (Borzoi). Nature Genetics. PMC11985352.
- MACS3 documentation, `callpeak`. https://macs3-project.github.io/MACS/docs/callpeak.html
- Murphy et al. 2025. Predicting gene expression from histone marks using chromatin deep learning models depends on histone mark function, regulatory distance and cellular states. Nucleic Acids Research 53(4):gkae1212.
- Rao et al. 2014. A 3D map of the human genome at kilobase resolution. Cell 159:1665 (not opened).
- Schreiber, Durham, Bilmes, Noble 2020. Avocado. Genome Biology 21:81. doi:10.1186/s13059-020-01977-6. PMC7104480.
- Schreiber et al. 2023. The ENCODE Imputation Challenge. Genome Biology 24:79. doi:10.1186/s13059-023-02915-y. PMC10111747.
- Wang et al. 2022. Prediction of histone post-translational modification patterns based on nascent transcription data (dHIT). Nature Genetics. PMC9444190.
- Wen et al. 2024. dHICA: a deep transformer-based model enables accurate histone imputation from chromatin accessibility. Briefings in Bioinformatics. PMC11421843.
- Gao et al. 2024. EpiGePT. Genome Biology. PMC11657395 (aggregate numbers only: mean Pearson 0.510 against 0.440 for Enformer on 78 tracks; no per-mark values).
