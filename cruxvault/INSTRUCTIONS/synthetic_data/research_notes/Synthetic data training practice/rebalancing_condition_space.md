# Synthetic data to rebalance sparse conditions and cover a covariate space

Scope: methods and evidence for using synthetic samples to fill gaps in a training distribution (class or condition imbalance, rare covariate combinations, train/test covariate shift, coverage of a combinatorial grid), with sizing rules. Use case: CANDI synthetic tracks, i.e. per-assay average signal plus simulated covariate effects (depth, read length, SE/PE, dedup, MAPQ, lab, platform), with no cell-type-specific signal.

Method note: 17 tool calls. Several primary sources returned only the arXiv abstract. Claims that come from an abstract are marked "(abstract)". Numbers come only from pages that were read.

## Q1. Oversampling and generative rebalancing: when does it help, when does it hurt?

### Takeaway
Rebalancing helps weak learners and small data, and it often does nothing for strong learners. No single oversampler wins across benchmarks. Simple random oversampling or SMOTE is often as good as a GAN or diffusion oversampler, so a generative rebalancer must beat a simple baseline on the target data before adoption.

### Cited Findings
- A 2026 benchmark of more than 40 imbalanced-learning methods on 57 tabular datasets found that "no single method consistently dominates across all settings"; the authors recommend regime-aware method selection (abstract). — [Tabular Imbalanced Learning: Survey, Benchmark, Practical Guide (arXiv 2605.14915)](https://arxiv.org/abs/2605.14915)
- Elor and Averbuch-Elor (2022) found that balancing "does not improve prediction performance for the strong" state-of-the-art classifiers, and helps weak learners; metric choice, classifier consistency and hyperparameter selection change the result (abstract). — [To SMOTE, or not to SMOTE? (arXiv 2201.08528)](https://arxiv.org/abs/2201.08528)
- A conditional WGAN oversampler beat four SMOTE variants on 5 of 7 datasets and tied on a sixth, but random oversampling was the best benchmark method overall; the generative methods needed different under/oversampling ratios to win. — [Conditional WGAN oversampling of tabular data](https://www.researchgate.net/publication/343825961_Conditional_Wasserstein_GAN-based_Oversampling_of_Tabular_Data_for_Imbalanced_Learning)
- A survey of GANs for tabular imbalance reported cases where SMOTE matched or beat GAN oversampling, and cases where GAN-based classifiers were no better than SMOTE/ADASYN. — [Journal of Big Data survey (2022)](https://journalofbigdata.springeropen.com/articles/10.1186/s40537-022-00648-6)
- Diffusion oversamplers cost much more compute than classical oversamplers because of iterative denoising. — [Data Balancing Strategies survey (arXiv 2505.13518)](https://arxiv.org/pdf/2505.13518)
- Idrissi et al. (2022) found that simple subsampling or reweighting reached state-of-the-art worst-group accuracy, with no extra hyperparameters; group labels mattered most for model selection, less for training. — [Simple data balancing achieves competitive worst-group accuracy (CLeaR 2022)](https://proceedings.mlr.press/v177/idrissi22a.html)
- Fill-Up fills long-tailed classes with Stable Diffusion images (per-class Textual Inversion) and trains in two stages with Balanced Softmax; it reached state of the art on long-tailed benchmarks, mostly on few-shot classes. The per-class fill target was not in the pages read. — [Fill-Up (arXiv 2306.07200)](https://arxiv.org/pdf/2306.07200); [project page](https://joonghyuk.com/Fill-Up)
- A related long-tail method filled each ImageNet-LT class to 1,280 images and used 50% real / 50% synthetic per minibatch. — [Augmented Conditioning Is Enough (arXiv 2502.04475)](https://arxiv.org/pdf/2502.04475)

### Inferences
- CANDI is a high-capacity deep model, i.e. a "strong learner". The evidence predicts that plain count rebalancing of real conditions gives little gain. Gains, if any, must come from new information (unseen covariate settings), not from balance alone.
- A cheap baseline exists for CANDI: oversample or upweight the real tracks that match the test covariates (100 bp PE, the blind-test lab). The synthetic set must beat this baseline at equal compute.
- "Fill to the size of the largest class" and "50:50 real:synthetic per batch" are the common default rules in the image literature. Neither rule has a strong evidence base for regression on counts.

### Gaps
- I did not read the results tables of arXiv 2605.14915, so its per-regime recommendations and SMOTE-vs-TabDDPM numbers are missing.
- I found no benchmark of generative rebalancing for count-valued regression or genomic tracks.

## Q2. Covariate/domain shift: importance weighting vs targeted synthetic augmentation; counterfactual augmentation

### Takeaway
Importance weighting loses its effect in over-parameterized deep nets trained to convergence. Targeted synthetic data, generated uniformly over the nuisance attribute and conditioned on it, closed fairness and OOD gaps in medical imaging. Generic or untargeted synthetic data helped little or hurt. Counterfactual augmentation helps when the edited factor is the true nuisance factor, and can make spurious correlations worse when the edits are narrow.

### Cited Findings
- Byrd and Lipton (ICML 2019): importance weighting changes a deep net early in training, but after the net separates the training data the effect fades; for weight ratios from 256:1 to 1:256 the weighted model became indistinguishable from the unweighted one. L2 regularization and batch norm partly restore the effect; dropout does not. — [What is the Effect of Importance Weighting in Deep Learning?](https://proceedings.mlr.press/v97/byrd19a.html)
- Ktena et al. (Nature Medicine 2024) trained a diffusion model conditioned on the label, or on the label plus an attribute (hospital ID, sex), and added synthetic images for underrepresented groups. — [Generative models improve fairness of medical classifiers under distribution shifts](https://pmc.ncbi.nlm.nih.gov/articles/PMC11031395/)
  - Allocation: synthetic samples were drawn uniformly over attribute values, with the original label distribution kept ("fair" sampling). The synthetic:real ratio was a hyperparameter tuned on validation data: 50:50 (histopathology), 100:0 (chest X-ray), 75:25 (dermatology).
  - Results: histopathology +48.5% relative top-1 accuracy; chest X-ray +5.2% mean OOD AUC and a 44.6% smaller OOD sex fairness gap; dermatology high-risk sensitivity +27.3% in-distribution and +63.5% OOD, and a 7.5x smaller OOD fairness gap.
  - Conditioning: in the more skewed dermatology setting, label+attribute conditioning was best.
  - Failures: heuristic augmentation (RandAugment) raised accuracy but hurt fairness, mostly OOD. Synthetic-only training did not work for dermatology. In the less skewed dermatology setting, synthetic data gave a small decline.
- SAGE fine-tunes a conditional diffusion model on cluster-derived sub-labels and generates samples for underrepresented regions; worst-group accuracy was 89.5% (Waterbirds), 85.7% (CelebA), 79.1% (MetaShift), up to 7.7 points over group-label-free baselines (abstract). — [SAGE (arXiv 2609.01051)](https://arxiv.org/abs/2609.01051)
- ConfiG steers a diffusion model toward samples where teacher and student disagree under covariate shift; the authors report that more synthetic images can reduce worst-group accuracy, i.e. quality and targeting matter more than volume (search snippet). — [ConfiG (arXiv 2506.02294)](https://arxiv.org/html/2506.02294)
- COIND trains conditional diffusion to respect spurious-attribute labels and reports state-of-the-art worst-group accuracy on a compositional-shift CelebA task (search snippet). — [Compositional World Knowledge (arXiv 2503.04687)](https://arxiv.org/pdf/2503.04687)
- Theory for full-balance augmentation (equalize every group x label cell): it strictly improves Equal Opportunity under stated conditions, and converges to an oracle balanced classifier as generator error vanishes; exact balance "need not provide the best fairness-accuracy trade-off", which motivates an adaptive allocator (ACASA) that picks where and how much to augment under an accuracy constraint (abstract). — [Synthetic Data Augmentation for Fairness under Data Imbalance (arXiv 2611.14870)](https://arxiv.org/abs/2611.14870)
- ALIA edits training images with a diffusion model along domain descriptions and filters edits that are minimal or corrupt class information; a later correction in the repository says traditional augmentation now beats ALIA on CUB. — [ALIA (arXiv 2305.16289)](https://arxiv.org/abs/2305.16289); [ALIA repository](https://github.com/lisadunlap/ALIA)
- LISA (selective mixup across groups/domains) reduces worst-group error under subpopulation shift without a generator. — [Yao et al., ICML 2022](https://proceedings.mlr.press/v162/yao22b/yao22b.pdf)
- Kaushik et al. (2020) introduced counterfactually augmented data, i.e. minimal edits that flip the label while nuisance text stays fixed. — [Learning the Difference that Makes a Difference](https://www.alphaxiv.org/abs/1909.12434)
- A 2022 ACL study found that counterfactually augmented data can make existing spurious correlations worse. — [An Investigation of the (In)effectiveness of CAD (ACL 2022)](https://aclanthology.org/2022.acl-long.256.pdf)
- Automatically generated counterfactuals made sentiment models less sensitive to spurious patterns and improved out-of-domain generalization. — [Exploring the Efficacy of Automatically Generated Counterfactuals (ACL 2021)](https://aclanthology.org/2021.acl-long.26.pdf); [Robustness via automatically generated counterfactuals (AAAI 2021)](https://arxiv.org/html/2012.10040)
- Perturbations restricted to a narrow structural space can hurt generalization to other transformation types (Joshi and He 2021, as cited). — [Retrieval-guided Counterfactual Generation for QA](https://arxiv.org/pdf/2110.07596)

### Inferences
- CANDI synthetic tracks are a counterfactual design: same per-assay average, many covariate settings. This is the Kaushik pattern turned around. The covariates vary while the "content" stays fixed. That design teaches the covariate head how covariates move the counts. It teaches nothing about cell-type biology.
- The Ktena rule transfers directly: (1) sample synthetic tracks uniformly over the covariate values that the test set uses, (2) keep the real assay distribution, (3) tune the synthetic:real ratio on a validation split that matches the test covariates. Their best ratios ranged from 50:50 to 100:0 across three tasks, so the ratio must be tuned, not fixed.
- The ACL 2022 result warns that a narrow covariate grid can strengthen the shortcut it targets. If every synthetic track is 100 bp PE and every real track is 36 bp SE, the model can learn "100 bp PE implies average-like signal".
- Importance weighting of real tracks will likely do little for CANDI after long training, unless weight decay is strong (Byrd and Lipton). Resampling is the safer form of a real-data baseline.

### Gaps
- I found no paper that targets synthetic generation at a fixed, known test covariate distribution in genomics.
- I did not read SAGE, ConfiG or COIND past the abstract or snippet, so their sizing ablations are unknown.

## Q3. Coverage-driven generation: factorial grids, domain randomization, per-cell quotas

### Takeaway
Domain randomization (vary nuisance factors widely and at random in synthetic data) transfers to an unseen real domain when the real domain lies inside the randomized range. The common quota rules are (1) uniform over nuisance values with the label distribution kept, (2) fill every cell to a common count, and (3) tune the overall synthetic fraction on held-out data. Exact full balance is not always optimal.

### Cited Findings
- Tobin et al. (2017) trained a detector on simulated images with randomized rendering only, and transferred it to real robot control with no real pre-training. — [Domain Randomization (arXiv 1703.06907)](https://arxiv.org/abs/1703.06907)
- Theory (Chen et al.) models domain randomization as a set of MDPs with tunable parameters; it gives sharp sim-to-real gap bounds and says transfer can succeed "under mild conditions without any real-world training samples"; history-dependent policies matter (abstract). — [Understanding Domain Randomization for Sim-to-real Transfer (arXiv 2110.03239)](https://arxiv.org/abs/2110.03239)
- Ktena et al. sampled synthetic data uniformly across attribute values while keeping the label marginal. — [Nature Medicine 2024](https://pmc.ncbi.nlm.nih.gov/articles/PMC11031395/)
- Full-balance augmentation equalizes every group x label cell; an adaptive allocator beat exact balance on the fairness-accuracy trade-off (abstract). — [arXiv 2611.14870](https://arxiv.org/abs/2611.14870)
- A long-tail recipe filled each class to 1,280 images with a 50:50 real/synthetic minibatch mix. — [arXiv 2502.04475](https://arxiv.org/pdf/2502.04475)

### Inferences
- A practical quota rule for CANDI (my proposal, from the sources above): First, list the covariate cells (assay x read length x SE/PE x depth band x lab) that the blind test uses. Second, give each test-relevant cell a fixed quota of synthetic tracks, the same for every cell, so that no cell is absent from training. Third, keep the real per-assay proportions in the synthetic set. Fourth, randomize the covariates that are not in the test design over their real range (domain randomization), so that the model does not tie any one setting to synthetic tracks. Fifth, sweep the overall synthetic fraction (for example 0, 10, 25, 50%) and pick it on a validation set that matches the blind-test covariates.
- Domain randomization requires that the test covariate values lie inside the randomized range. For CANDI this means synthetic depth and read length ranges must bracket the blind-test values.
- A synthetic track built from a per-assay average has no cell-type signal. So the quota per cell type is not meaningful as a coverage axis. The cell-type axis can be covered only by the real data or by cell-type-aware synthesis.

### Gaps
- I found no study of per-cell quotas for a factorial grid with more than about 3 factors, and no scaling law for quota size per cell.
- I did not verify Tremblay et al. (2018, structured domain randomization) beyond a slide reference.

## Q4. Risks: spurious signal, synthetic-only shortcuts, detection

### Takeaway
The main risk is a domain shortcut. When a covariate value appears only (or mostly) in synthetic data, the model can learn "this covariate implies synthetic-like output". Standard checks are (1) a domain classifier on data or features, (2) a small real fraction, or a real-data fine-tune stage after synthetic pre-training, and (3) evaluation on real data that is decorrelated from the synthetic-only settings.

### Cited Findings
- Mixing generated old-class data with real new-class data created a "domain shortcut": real old-class samples were misclassified as new because domain features dominated semantic features (preprint). — [Breaking the Synthetic-Real Domain Shortcut (arXiv 2607.22994)](https://arxiv.org/pdf/2607.22994)
- In object detection, adding a small amount of real data to a synthetic set gave substantial gains; the authors propose that real data corrects shortcut learning on synthetic artifacts. The real/synthetic difference sat mainly in later, high-level layers. — [Domain generalization and synthetic data in object detection (arXiv 2610.00030)](https://arxiv.org/pdf/2610.00030)
- Fine-tuning on real data after synthetic training beat simultaneous mixing in 69 of 89 configurations (78%), most clearly when synthetic data was a large share. — [Hybrid training on real and synthetic data (arXiv 2506.24093)](https://arxiv.org/pdf/2506.24093)
- SYNAuG trains on synthetic data for balance, then fine-tunes on a few real samples, and states that a real-synthetic domain gap exists; a domain classifier was reported at 74.16% accuracy, where 50% means no gap (search snippet). — [SYNAuG (arXiv 2308.00994)](https://arxiv.org/abs/2308.00994)
- Ktena et al. listed risks: a biased generator can miss label/attribute combinations or make classifiers confidently wrong; their shortcut checks were indirect (18.6% lower MMD, i.e. maximum mean discrepancy, a kernel distance between distributions, than heuristic augmentation; fewer principal components needed for 90% feature variance), and they state that shortcut reduction was inferred, not tested. — [Nature Medicine 2024](https://pmc.ncbi.nlm.nih.gov/articles/PMC11031395/)
- ConfiG reported that more synthetic images can lower worst-group accuracy (snippet). — [arXiv 2506.02294](https://arxiv.org/html/2506.02294)

### Inferences
- CANDI-specific shortcut tests (proposed): (1) train a small classifier to tell real from synthetic tracks from covariates alone; if it is near 100%, the covariate settings are confounded with "synthetic". (2) Train a classifier on CANDI latents to tell real from synthetic; high accuracy shows the model carries a synthetic flag. (3) Score held-out real tracks whose covariates match the synthetic-heavy cells, and check that predictions do not collapse toward the per-assay average (the synthetic "content").
- Mitigation by design: put each synthetic covariate setting also on some real tracks where possible, randomize synthetic covariates across the full real range, and consider synthetic pre-training followed by a real-only fine-tune.
- An explicit "is synthetic" input flag lets the model separate the two sources. It also lets the model learn the shortcut on purpose, and at test time the flag is always "real". I found no source that tests this choice.

### Gaps
- I found no published mixing-ratio curve that isolates shortcut behavior. The ablation must be run locally.
- I found no source that compares an explicit domain flag against adversarial domain removal for synthetic-vs-real data.

## Q5. Batch effects and covariate handling in genomics ML

### Takeaway
Genomics ML mostly handles batch and platform by conditioning on batch covariates (scVI) or by adversarial domain adaptation and noise injection. I found no mature literature on synthetic batch-effect augmentation for imputation. Simulated batch effects differ from real ones, so a simulated covariate model needs validation against real cross-batch pairs.

### Cited Findings
- scVI is a deep generative model that conditions on batch to model and remove batch effects; BERMUDA aligns similar clusters across batches with an autoencoder. — [overview in BERMAD (PMC10942801)](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC10942801/); [scVI, Lopez et al., Nature Methods 2018](https://www.nature.com/articles/s41592-018-0229-2)
- scRDAN adds a robustness module that injects noise from several views in both domains, and reports gains on simulated, cross-platform and cross-species data. — [scRDAN (PMC12266959)](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC12266959/)
- scAdapt uses virtual adversarial domain adaptation for classification across platforms and species. — [scAdapt (bioRxiv)](https://www.biorxiv.org/content/10.1101/2021.01.18.427083.full.pdf)
- scCobra's authors state that simulated batch-affected data differ from real data, which can make benchmarks of batch correction inaccurate. — [scCobra (PMC11825689)](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC11825689/)
- A late-2025 preprint argues that batch effects remain a basic barrier to universal embeddings in single-cell foundation models. — [bioRxiv 2025.12.19.695371](https://www.biorxiv.org/content/10.64898/2025.12.19.695371.full.pdf)

### Inferences
- CANDI already conditions on covariates on both input and output sides, which is the scVI pattern. Synthetic tracks then serve to cover covariate values that the real data lacks. The scCobra caveat applies: the simulated covariate effects (for example, the read-length or PE effect on counts) need checks against real pairs of tracks that differ only in that covariate (for example, reprocessed SE vs PE versions of one experiment).
- Because the synthetic signal is a per-assay average, the synthetic set can teach covariate-to-count mapping only. It cannot reduce cell-type sparsity. Synthetic quota per cell type therefore should be set by covariate coverage needs, not by cell-type balance.

### Gaps
- I found no paper on synthetic augmentation of epigenomic tracks (ChIP-seq, DNase) for imputation under covariate shift.
- I found no genomics study that sizes a synthetic set against a fixed, imbalanced train/test covariate split.

## Practical sizing rules drawn from the evidence (summary for the report writer)
- Start from a cheap real-data baseline: resample real tracks toward test covariates (Idrissi 2022; Byrd and Lipton 2019 for why weighting alone fades). — sources above.
- Generate uniformly over the test-relevant covariate values, keep the real assay marginal (Ktena 2024).
- Give every test-relevant covariate cell a nonzero, equal quota; treat exact balance as a start point, not an optimum (arXiv 2611.14870).
- Tune the synthetic fraction on a test-matched validation set; reported optima ranged from 50% to 100% synthetic across three medical tasks (Ktena 2024), and more synthetic data can hurt (ConfiG).
- Prefer synthetic pre-training then real fine-tune when synthetic share is large (78% win rate, arXiv 2506.24093).
- Run a real-vs-synthetic domain classifier on covariates and on latents before and after training (SYNAuG; arXiv 2607.22994).
