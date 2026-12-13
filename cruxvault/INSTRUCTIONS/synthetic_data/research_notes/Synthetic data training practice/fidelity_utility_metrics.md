# Synthetic data fidelity, diversity and utility metrics, and condition-aware fidelity checks

Scope: metrics and protocols (2017-2026, emphasis 2022-2026) to evaluate synthetic data, with attention to conditional generators. Use case: synthetic 25 bp negative-binomial count tracks, generated from a per-assay average plus simulated covariates (depth, read length, SE/PE, dedup, MAPQ, lab, platform). Current QC compares per-assay summary statistics (KS of CPM CDFs, autocorrelation, top-1% share, GC and mappability slopes, synthetic-vs-real Pearson) with the real-vs-real 10-90 percentile range. A legitimate covariate change (for example, low depth) moves the CDF and fails the check.

Research date: 2026-12-10. 19 tool calls. Search snippets and abstracts were the main evidence; I did not read most full texts.

## Fidelity metrics: marginal tests, MMD, precision/recall, density/coverage, alpha-precision, feature-space distances

### Takeaway
The field moved from single-number distances (FID) to separate fidelity and diversity axes (precision/recall, then density/coverage, then alpha-precision/beta-recall/authenticity), and from Fréchet distance to MMD on better feature extractors. All of these metrics compare two unconditional distributions and depend strongly on the feature space; none of them is condition-aware by default.

### Cited Findings
- Improved precision and recall (Kynkäänniemi et al., NeurIPS 2019) builds non-parametric manifolds of real and generated samples from k-th-nearest-neighbor hyperspheres. Precision is the fraction of generated samples inside the real manifold; recall is the fraction of real samples inside the generated manifold. The authors recommend k = 3. The motivation is that FID merges quality and coverage into one number. — [arXiv 1904.06991](https://arxiv.org/abs/1904.06991v3); [NeurIPS PDF](https://proceedings.neurips.cc/paper_files/paper/2019/file/0234c510bc6d908b28c70ff313743079-Paper.pdf)
- Density and coverage (Naeem et al., ICML 2020) replace precision and recall. The authors show that precision/recall fail to detect a match between two identical distributions, are not robust to outliers, and use arbitrary hyperparameters. Density and coverage give "more interpretable and reliable signals". Code: the `prdc` package. — [PMLR v119](https://proceedings.mlr.press/v119/naeem20a.html); [arXiv 2002.09797](https://arxiv.org/abs/2002.09797v1); [code](https://www.github.com/clovaai/generative-evaluation-prdc)
- Alpha-precision, beta-recall and authenticity (Alaa et al., ICML 2022) form a three-axis, domain-agnostic, sample-level metric. Alpha-precision is the fraction of synthetic samples that fall in the most typical alpha-fraction of the real distribution. Beta-recall is the fraction of real samples covered by the most typical beta-fraction of synthetic samples. Ordinary precision and recall are the case alpha = beta = 1. Authenticity uses a hypothesis test for data copying. Because the metrics are per sample, they can audit and filter a synthetic set. — [PMLR v162](https://proceedings.mlr.press/v162/alaa22a.html); [arXiv 2102.08921](https://arxiv.org/abs/2102.08921)
- Stein et al. (NeurIPS 2023) compared 17 metrics (fidelity, diversity, rarity, memorization) across 9 encoders against human realism judgments. Metric rankings disagreed with humans for diffusion models; one cause was over-reliance on Inception-V3. DINOv2-ViT-L/14 features gave a richer evaluation. No tested metric separated memorization from underfitting or mode shrinkage. Code: `layer6ai-labs/dgm-eval`. — [arXiv 2306.04675](https://arxiv.org/abs/2306.04675v2); [NeurIPS 2023](https://proceedings.neurips.cc/paper_files/paper/2023/file/0bc795afae289ed465a65a3b4b1f4eb7-Paper-Conference.pdf)
- CMMD (Jayasumana et al., CVPR 2024) replaces FID with MMD under a Gaussian RBF kernel on CLIP embeddings. MMD with a characteristic kernel makes no normality assumption, whereas the Fréchet distance assumes multivariate Gaussian features. The MMD estimator is unbiased and works at smaller sample sizes. FID disagreed with human raters and failed to rise monotonically with distortion; CMMD rose monotonically. — [arXiv 2401.09603](https://arxiv.org/html/2401.09603v2); [CVPR 2024](https://openaccess.thecvf.com/content/CVPR2024/papers/Jayasumana_Rethinking_FID_Towards_a_Better_Evaluation_Metric_for_Image_Generation_CVPR_2024_paper.pdf)
- Feature Likelihood Divergence (Jiralerspong et al., NeurIPS 2023; formerly Feature Likelihood Score) fits a mixture of isotropic Gaussians around generated samples in feature space and scores the likelihood of a held-out test set. It gives one score covering fidelity, diversity and novelty (memorization). The authors note that FID is insensitive to overfitting. — [arXiv 2302.04440](https://arxiv.org/html/2302.04440v4); [code](https://github.com/marcojira/fld)
- Synthcity (Qian, Davis, van der Schaar, NeurIPS 2023 Datasets and Benchmarks) bundles fidelity metrics (Jensen-Shannon distance, Wasserstein distance, KS test, PRDC, alpha-precision), utility metrics (linear model, MLP, XGBoost performance) and privacy metrics (correct attribution probability, k-anonymity, DOMIAS, identifiability). It covers tabular and time-series data. — [NeurIPS 2023](https://papers.nips.cc/paper_files/paper/2023/hash/09723c9f291f6056fd1885081859c186-Abstract-Datasets_and_Benchmarks.html); [supplement](https://papers.neurips.cc/paper_files/paper/2023/file/09723c9f291f6056fd1885081859c186-Supplemental-Datasets_and_Benchmarks.pdf)
- Achterberg et al., "Metrics That Matter" (ACM Computing Surveys, 2025), organize evaluation into fidelity, utility and privacy. They report that metric choice is often made without reflection or motivation. — survey as summarized in search results; [engrXiv preprint](https://engrxiv.org/preprint/download/6576/12256/10577)
- A 2024 systematic review of medical generative synthetic data groups evaluation into utility, fidelity, diversity, qualitative assessment, clinical validation and privacy. It notes that the fidelity metrics in use were designed for other data types. — [arXiv 2407.00116](https://arxiv.org/pdf/2407.00116)
- Domain analogues of FID exist for DNA sequences: Fréchet Biological Distance on Nucleotide Transformer v2 or classifier embeddings, and S-FID on Sei embeddings. Enformer is used to score predicted activity of generated sequences, not as the FID encoder. — [arXiv 2604.20488](https://arxiv.org/pdf/2604.20488); [arXiv 2402.06079](https://arxiv.org/pdf/2402.06079); [arXiv 2603.10885](https://arxiv.org/pdf/2603.10885)
- In genomics count simulation, SimBench (Cao, Yang, Yang, Nat. Commun. 2021) benchmarked 12 scRNA-seq simulators on 35 datasets. It fits each simulator on one split and compares output with a held-out real split, with a KDE-based two-sample statistic over 13 data properties (univariate and multivariate). — [Nat. Commun. 2021](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC8617278/); [code](https://github.com/SydneyBioX/SimBench)

### Inferences
- For 1D count tracks, the current per-statistic approach (KS, autocorrelation, top-1% share, slopes) is already a "data-properties" protocol in the SimBench style. It is defensible. Its weakness is the reference set, not the statistics.
- Marginal KS on CPM is very sensitive to depth, because CPM of low-depth counts is coarse and zero-inflated. Wasserstein-1 or energy distance on a variance-stabilized scale (for example, log1p or arcsinh of CPM) would degrade more gracefully. Any of these still moves with depth by design.
- Precision/recall-type metrics need a feature space with meaningful nearest neighbors. For tracks, candidates are windows of binned signal (for example, 10-100 kb windows) after variance stabilization, or embeddings from a pretrained track model (the CANDI encoder itself is one option). A pretrained encoder reused for both generation and evaluation would be circular; Stein et al. show that encoder choice drives conclusions.

### Gaps
- I found no published metric suite for bulk ChIP-seq/ATAC/DNase synthetic tracks. Search found only single-cell count and read simulators (scReadSim, simATAC, simPIC). — [scReadSim](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC10657386/)
- I did not fetch the SDMetrics or TSGM documentation; their metric lists are not covered here.

## Classifier two-sample tests and discriminator-based checks, per stratum

### Takeaway
A classifier two-sample test (C2ST) trains a classifier to separate real from synthetic samples and tests whether held-out accuracy exceeds chance. It is the most general fidelity check and stratifies naturally: train it within a covariate stratum, or give it the covariate as an input.

### Cited Findings
- Lopez-Paz and Oquab (ICLR 2017) define the C2ST. Under H0 (P = Q), the held-out accuracy is an average of independent Bernoulli trials, so its null distribution is Binomial. They propose C2ST to evaluate generators with intractable likelihoods, such as GANs. — [arXiv 1610.06545](https://arxiv.org/pdf/1610.06545)
- TimeGAN's "discriminative score" is a C2ST variant: |accuracy - 0.5| of a post-hoc 2-layer GRU classifier on held-out data; 0 is best. — [TimeGAN NeurIPS 2019](https://papers.nips.cc/paper/8789-time-series-generative-adversarial-networks.pdf?ref=mlq.ai); [Diffusion-TS reuse](https://arxiv.org/pdf/2403.01742)
- Discriminative and predictive scores depend on classifier architecture, training iterations and scaling, so cross-paper numbers are comparable only under the original code settings. — search summary of [TimeGAN reuse literature](https://arxiv.org/pdf/2310.02619)
- Synthcity includes detection-based metrics among its fidelity metrics. — [arXiv 2404.15821 comparison](https://arxiv.org/html/2404.15821v1)

### Inferences
- A per-stratum C2ST answers "given covariate c, can a classifier tell synthetic from real?". Use windows of signal as samples. Train it only on real and synthetic tracks that share the stratum (for example, same assay and depth bin), so the depth signal cannot be the discriminating feature.
- A covariate-conditioned C2ST is the continuous version. Input is (window, c); the label is real/synthetic. If the generator reproduces p(x|c), the classifier cannot beat chance even with c available. If the classifier learns from c alone, the real and synthetic covariate distributions differ; match them first, or reweight.
- The classifier's feature importances tell where the synthetic data fails (for example, peak shapes, background autocorrelation). This is a diagnostic as well as a test.
- Real-vs-real C2ST between two real experiments of the same stratum gives the noise floor. This parallels the existing real-vs-real percentile band.

### Gaps
- I found no published protocol that runs C2ST per covariate stratum for conditional generators of genomic tracks.

## Condition-aware evaluation of conditional generators

### Takeaway
The field treats conditional evaluation as a comparison of p(x|c) between real and generated data, not of p(x). Three method families exist: (1) joint-space metrics over (x, c) (Fréchet Joint Distance, conditional FID); (2) conditional kernel discrepancies and conditional two-sample tests (conditional MMD, expected conditional MMD); (3) stratified or matched-reference evaluation. For the use case, the fix is a covariate-matched reference: compare synthetic data at covariate c with real data at the same c, not with the pooled real distribution.

### Cited Findings
- DeVries et al. (2019), "On the Evaluation of Conditional GANs", propose the Fréchet Joint Distance, i.e. the Fréchet distance over joint image-condition embeddings. It captures fidelity, diversity and conditional consistency at once. — [arXiv 1907.08175](https://arxiv.org/pdf/1907.08175.pdf)
- Benny et al. (IJCV 2021) argue that unconditional metrics (IS, FID) applied to conditional generation ignore whether outputs satisfy the condition. They propose conditional variants (including a class-conditional FID). — [IJCV 2021](https://link.springer.com/10.1007/s11263-020-01424-w); [arXiv 2004.12361](https://arxiv.org/pdf/2004.12361)
- Soloveitchik et al. (arXiv 2103.11521) define a conditional Wasserstein distance and a closed-form Conditional FID (CFID) under Gaussian assumptions. CFID detects outputs that look realistic but do not relate to their inputs. — [arXiv 2103.11521](https://arxiv.org/abs/2103.11521v2)
- Yan, Li and Zhang (arXiv 2210.08149) define conditional generalized energy distance and conditional MMD for two-sample conditional testing, with conditional U-statistic estimators. They also give local testing, i.e. locating where in covariate space two conditionals differ. — [arXiv 2210.08149](https://web3.arxiv.org/pdf/2210.08149)
- Expected Conditional MMD (ECMMD, arXiv 2407.16550, 2024) tests whether P(X|Z) equals Q(X|Z) with a nearest-neighbor estimator. It reduces to the ordinary two-sample problem when Z is constant. Its stated applications are calibration, regression curves and simulation-based inference. — [arXiv 2407.16550](https://arxiv.org/pdf/2407.16550)
- Massiani et al. (arXiv 2506.03898, 2025) build conditional two-sample tests from confidence bounds of kernel ridge regression and conditional mean embeddings, with finite-sample guarantees and non-i.i.d. data. They name the case "output distributions vary with operational parameters" as a motivation. — [arXiv 2506.03898](https://arxiv.org/abs/2506.03898v1)
- Moskvichev, Chau and Sejdinovic (arXiv 2605.02260, May 2026, revised Oct 2026) unify conditional MMD variants (CMMD0 on conditional mean operators, CMMD1 on conditional mean embeddings, CMMD2 on joint mean embeddings) and give a doubly robust estimator. This preprint name collides with Jayasumana's CMMD (CLIP-MMD). — [arXiv 2605.02260](https://arxiv.org/abs/2605.02260)
- Meehan et al. (AISTATS 2020) split the instance space into cells, run their test per cell and combine results, because model behavior differs by region. This is a stratified evaluation design. — [arXiv 2004.05675](https://arxiv.org/abs/2004.05675v1)
- Esteban et al. (2017) evaluated a recurrent conditional GAN (RCGAN) with TSTR on the conditional label, and later work used RCGAN-style class-conditioned TSTR/TRTS. A 2022 paper used conditional generation specifically to extrapolate to underrepresented populations. — [arXiv 1706.02633](https://arxiv.org/pdf/1706.02633); [arXiv 2201.08186](https://arxiv.org/pdf/2201.08186)

### Inferences (proposed protocol for the use case; these are my designs, not published protocols)
- **Matched reference.** Score each synthetic track against real tracks with the same assay and a nearby covariate vector (depth bin, SE/PE, read length). The real-vs-real band is then computed within the same stratum. A low-depth synthetic track is compared with low-depth real tracks, so a legitimate CDF shift no longer fails.
- **Thinned real reference.** Counts allow an exact real reference at any lower depth: binomial thinning of a deep real track (each read kept with probability p) gives a real track at depth p x D. This creates matched real references for depths with few real experiments. It does not create references for lab, platform or MAPQ effects, which thinning does not simulate.
- **Covariate-residualized metrics.** Across real experiments, regress each QC statistic (KS to the assay average, autocorrelation at lag k, top-1% share, GC slope) on the covariates. A synthetic track passes if its statistic lies inside the real prediction interval at its own covariates. This is the continuous version of stratification and needs no bins. It is equivalent to a local conditional test in the style of Yan et al.
- **Effect reproduction (contrast check).** Test that the condition's effect is reproduced, not only the conditional distribution. Example: the slope of a statistic (such as top-1% share or zero fraction) against log depth, fitted on synthetic tracks, should match the slope fitted on real tracks, within a bootstrap interval. A counterfactual version: hold the seed fixed, vary one covariate, and compare the change with a matched real pair (for example, two replicates of one biosample at different depths, or a deep track and its thinned copy).
- **Conditional kernel test.** If a single test statistic is wanted, ECMMD or conditional MMD with c = covariate vector applies directly. They need enough real experiments across covariate space; with few real experiments per assay, stratified or residualized checks are more practical.
- **Coverage of covariate space.** Report which covariate regions have a real reference at all. Synthetic tracks generated outside the support of real covariates have no fidelity check; mark them as extrapolation.

### Gaps
- I did not find a calibration protocol written for conditional generators of count data. ECMMD names calibration as an application, but I did not read how.
- I did not verify the exact estimators or null distributions of the conditional kernel tests; the search returned abstracts only.

## Utility: TSTR, TRTS, train-on-real-plus-synthetic

### Takeaway
Utility is the downstream task performance of models trained with synthetic data. TSTR (train on synthetic, test on real) is the standard; TRTS (train on real, test on synthetic) checks whether synthetic data lies in the real data's learned support. Augmentation studies compare real-only training with real-plus-synthetic training, evaluated on held-out real data.

### Cited Findings
- Esteban, Hyland and Rätsch (2017) introduced TSTR and TRTS for medical time series from RCGANs. Synthetic data supported supervised training "with only minor degradation" on real test data. — [arXiv 1706.02633](https://arxiv.org/pdf/1706.02633); [later attribution of TSTR to Esteban](https://arxiv.org/pdf/2111.08386)
- Conditional time-series GAN work reports TSTR and TRTS against a TRTR (train real, test real) baseline. — [arXiv 2006.16477](https://arxiv.org/pdf/2006.16477)
- TimeGAN's "predictive score" is TSTR with a post-hoc RNN one-step-ahead forecaster, reported as MAE. — [TimeGAN](https://papers.nips.cc/paper/8789-time-series-generative-adversarial-networks.pdf?ref=mlq.ai)
- Synthcity reports utility as downstream performance of linear, MLP and XGBoost models. — [Synthcity supplement](https://papers.neurips.cc/paper_files/paper/2023/file/09723c9f291f6056fd1885081859c186-Supplemental-Datasets_and_Benchmarks.pdf)
- Alaa et al. report that filtering synthetic samples with low authenticity or low alpha-precision improved predictive performance of models trained on the filtered set (ADS-GAN experiment; this result came via a third-party summary). — [alphaXiv overview](https://alphaxiv.org/overview/2102.08921v2)

### Inferences
- For CANDI, the utility evaluation is the real one: train on real, real plus synthetic, and synthetic only, then score on held-out real experiments with the existing imputation and denoising metrics. Report against TRTR with the noise floor. Fidelity checks are a gate before this test, not a substitute.
- A per-sample fidelity score (alpha-precision or per-stratum C2ST probability) allows a filtering ablation: does removing the least faithful synthetic tracks improve utility?

### Gaps
- I did not find a standard reporting template for augmentation studies (ratio of synthetic to real, scaling curves). This is likely covered by other researchers on this topic.

## Diversity, mode coverage and memorization

### Takeaway
Diversity is measured by recall-type metrics (recall, coverage, beta-recall). Memorization is measured by distance-to-training tests (Meehan et al.'s three-sample test, authenticity, FLD novelty). Stein et al. found that no current metric reliably detects memorization.

### Cited Findings
- Meehan et al. (AISTATS 2020) test whether generated samples sit closer to the training set than a held-out test set does, per region (cell) of the space. — [arXiv 2004.05675](https://arxiv.org/abs/2004.05675v1)
- Bhattacharjee, Dasgupta and Chaudhuri (2023) show that the Meehan test guarantees detection only of global copying and can miss local copying; they propose a point-wise alternative. — [arXiv 2302.13181](https://arxiv.org/pdf/2302.13181)
- Alaa et al.'s authenticity is a per-sample hypothesis test for copying. — [PMLR v162](https://proceedings.mlr.press/v162/alaa22a.html)
- Stein et al. found that no tested metric separated memorization from underfitting or mode shrinkage. — [arXiv 2306.04675](https://arxiv.org/abs/2306.04675v2)
- DNA generative work checks memorization with BLAT matches against training sequences and checks motif usage with a Jensen-Shannon distance. — [arXiv 2603.10885](https://arxiv.org/pdf/2603.10885)

### Inferences
- In the use case, the per-assay average is built from real tracks, so every synthetic track shares structure with its source by design. The relevant memorization question is whether a synthetic track is closer to one specific real training experiment than real held-out experiments are to the training set. Meehan's three-sample test, with tracks or windows as samples, answers this directly.
- Diversity across synthetic tracks of one assay is bounded by the average signal: all synthetic tracks share one mean, so between-track variation comes only from the covariate model and the NB noise. A real-vs-real comparison of between-experiment variance (for example, at peaks) against synthetic-vs-synthetic variance will expose this. Beta-recall or coverage on windowed signals measures the same deficit.

### Gaps
- I found no memorization metric validated on count tracks.

## Time-series and signal-track specific fidelity metrics

### Takeaway
Time-series generative work uses three standard metrics: TimeGAN's discriminative score (C2ST), predictive score (TSTR forecasting), and visualization (t-SNE/PCA overlays). Autocorrelation and spectral comparisons appear as supplementary checks. Nothing specific to genomic signal tracks was found.

### Cited Findings
- TimeGAN (Yoon, Jarrett, van der Schaar, NeurIPS 2019) ships `discriminative_metrics.py`, `predictive_metrics.py` and `visualization_metrics.py`; later papers (Diffusion-TS 2024, KoVAE 2023, TimeVAE 2021) reuse these on Sines, Stocks, Energy and MuJoCo. — [TimeGAN](https://papers.nips.cc/paper/8789-time-series-generative-adversarial-networks.pdf?ref=mlq.ai); [Diffusion-TS](https://arxiv.org/pdf/2403.01742); [KoVAE](https://arxiv.org/pdf/2310.02619); [TimeVAE](https://arxiv.org/pdf/2111.08095)
- A 2025 Schrödinger-bridge time-series paper presents a "comprehensive evaluation" of time-series generators beyond the TimeGAN scores. — [arXiv 2503.02943](https://arxiv.org/pdf/2503.02943)

### Inferences
- Autocorrelation at several lags and the power spectrum are the natural shape statistics for 25 bp tracks; both depend on depth through shot noise. On a variance-stabilized scale, or after subtracting the expected Poisson/NB noise contribution, they become less depth-dependent. Comparing them within depth strata is simpler.
- Peak-level statistics (peak count, width and height distributions from a standard peak caller, FRiP) are domain-standard and depth-dependent in known ways. They would make good condition-aware checks with the matched reference.

### Gaps
- I did not read the Diffusion-TS or Schrödinger-bridge evaluation sections in full, so newer time-series metrics (for example, context-FID or correlational scores) are not documented here.
- I did not fetch TSGM documentation.
