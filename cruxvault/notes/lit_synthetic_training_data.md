# Literature lead: synthetic training data (industry recommenders, sim-to-real, ChIP-seq simulators)

Status: a literature digest gathered from web pages on 2026-12-08, for the synthetic-data question
(q103). These sources are not yet in `raw/`, so they are not wiki pages yet. Ingest the PDFs into
`raw/` and compile with the crux-wiki skill to promote them. Each source was read on the URL given,
unless marked "unverified".

## The PI's lead: Meta and synthetic data

No primary source was found that says Meta replaced real user data with synthetic data for ads or
recommendations. The closest verified sources follow.

1. Wu et al. (Meta, Purdue), "Let Training Guide Selection: Online Synthetic Data Filtering via
   Real-Anchored Utility", arXiv:2609.29988, 2026. https://arxiv.org/abs/2609.29988
   Synthetic examples in ads re-ranking pair unattributed conversions with sampled impressions
   (pool about 1/3 of the real set). The full synthetic pool made normalized entropy worse by
   0.211% against real only. A real-anchored utility filter (FROST) dropped 36% of the synthetic
   examples and gave -0.096% (better). Random drops of 30% and 70% stayed worse than real only.
2. Bhale et al. (Meta), "Improving Ads Ranking Models with Auxiliary Supervision", arXiv:2611.01280,
   ICDM WAIP 2026. https://arxiv.org/abs/2611.01280
   Synthetic labels from other-domain engagement serve as weak auxiliary targets, never as the main
   labels. The paper gives no separate number for them.
3. Alshahwan et al. (Meta), "Enhancing Testing at Meta with Rich-State Simulated Populations",
   ICSE 2024, arXiv:2403.15374. Simulated users for software testing, not for model training
   (code coverage +38%, faults found +115%). This is a likely origin of the "Meta uses synthetic
   users" memory.
4. Ahlgren et al. (Facebook), "WES: Agent-based User Interaction Simulation on Real
   Infrastructure", arXiv:2004.05363, 2020. Bot users for testing; no training claim.
5. Liu et al., "Privacy-Preserving Synthetic Data Generation for Recommendation Systems", SIGIR 2022,
   arXiv:2209.13133. Replaces low-value items in user histories with generated items, under a
   privacy-utility trade-off.
6. Lesnikowski et al. (NVIDIA Merlin team, per the workshop; affiliation unverified on the page),
   "Synthetic Data and Simulators for Recommendation Systems", RecSys SimuRec 2021,
   arXiv:2112.11022. Synthetic data mostly predicts the ranking of methods on real data; mixing
   real and synthetic data is listed as future work.

## Transferable lessons: synthetic data for robustness to a covariate shift

7. Tobin et al., "Domain Randomization for Transferring Deep Neural Networks from Simulation to the
   Real World", IROS 2017, arXiv:1703.06907. A detector trained only on renders with randomized
   nuisance factors transferred to real images (1.5 cm localization error).
8. Billot et al., "SynthSeg", Medical Image Analysis 83:102789, 2023, arXiv:2107.09559. Training
   scans are synthesized from label maps with contrast and resolution randomized; the model never
   sees a real scan and works on unseen modalities and resolutions. Dice numbers unverified here.
   This is the closest analogue to our plan (acquisition covariates randomized in a generator).
9. Hoffmann, "Domain-randomized deep learning for neuroimage analysis", IEEE Signal Processing
   Magazine 42(4), 2025, arXiv:2507.13458. A tutorial on choosing randomization ranges.
10. Datta et al., "ChIPulate", PLOS Computational Biology 15(3):e1006921, 2019. A ChIP-seq simulator
    with extraction and PCR efficiency (details from abstract-level text only: unverified).
11. Subkhankulova et al., "isChIP", Briefings in Bioinformatics 22(4):bbaa352, 2021. A simulator with
    single- and paired-end modes, platform read lengths, log-normal fragment sizes and amplification.
    Its knobs are the nearest match to our covariates.
12. ChIPsim (Bioconductor; single-end only per isChIP's comparison; no peer-reviewed paper found).

## Gaps

- No paper was found that trains an epigenome imputer or denoiser on simulated tracks and tests it
  on real data. No paper was found that applies domain randomization to a sequencing-protocol
  shift in genomics.

## What these sources suggest for our plan (intent, not a source claim)

1. Randomize the sequencing covariates widely, with values at and beyond the blind setup
   (sources 7 and 8).
2. Mix synthetic rows with real rows and gate the synthetic share against real validation data;
   unfiltered synthetic data hurt in source 1.
3. Treat a synthetic-only result as a test of method ranking, not as a replacement for real data
   (source 6).
