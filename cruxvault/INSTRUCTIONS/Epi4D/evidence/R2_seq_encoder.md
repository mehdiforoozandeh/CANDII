# R2: sequence-encoder leakage for the Epi4D time split (2026-12-16)

## 1. Encoder in the CANDII repo
- Flashzoi (replicate 0) is an ablation arm only. tools/minicandi/dna_embed.py lines 93-96: repo johahi/flashzoi-replicate-0, revision 72040fb5..., sha256 d0f17287...; loaded with borzoi_pytorch `Borzoi.from_pretrained(...).eval()` (line 171); embeddings are precomputed, so frozen. requirements-dnaemb.txt pins borzoi-pytorch 0.5.1.
- Settled miniCANDI design (origin/main, cruxvault/INSTRUCTIONS/peeling_the_onion/closeout/settled miniCANDI design.md line 60): the DNA source is frozen Nucleotide Transformer v2 500M multi-species (trained on genomes, no tracks; dna_embed.py line 98-101 trained_on_encode_tracks=False). Flashzoi "did not run (ruling 26 made it an ablation arm only)".
- PI ruling 26: Flashzoi enters the final model only with zero track and locus overlap with the EIC blind set (q28).
- Spec wants a test set outside AlphaGenome 2 training (BigDataSet-Dec01/SPEC.md line 81, ruling 34b).

## 2. Training targets (I fetched and computed; scripts' data in scratchpad/r2dl)
- Borzoi: calico/borzoi examples/targets_human.txt (7611 rows). Sources by path: ENCODE ChIP 3727, ENCODE DNase 674, ENCODE RNA 1454, FANTOM5 CAGE 1276, CATlas ATAC 222, GEO ATAC 10, GEO ChIP 159, recount3 RNA 89.
- Enformer/Basenji2: calico/basenji manuscripts/cross2020/targets_human.txt (5313 rows): ENCODE ChIP 3832, DNase 674, CAGE 638, GEO ChIP 159, GEO ATAC 10. No ENCODE ATAC.
- Flashzoi: human head copied from Borzoi (HF johahi/flashzoi-replicate-0; Hingerl 2025, Bioinformatics 41(9) btaf467: data from storage.googleapis.com/borzoi-paper/data/, only new transformer blocks and mouse head trained). Prior repo result: borzoi-pytorch precomputed/targets.txt (7611 rows) is identical to calico's (cruxvault results/flashzoi_overlap/FLASHZOI_OVERLAP.md, in .claude/worktrees/onion and branch admin/t370-closeout). I did not re-check that file.
- Identity: Borzoi ENCODE ChIP+DNase = 4401 experiments (ENCSR), all 4401 are inside Enformer's 4506. Enformer has 105 extra. So Borzoi ChIP/DNase is a strict subset of Enformer's; Flashzoi = Borzoi.
- Histone marks in Borzoi ENCODE ChIP (descriptions): H3K4me3 336, H3K36me3 269, H3K27me3 260, H3K4me1 259, H3K9me3 252, H3K27ac 228, H3K9ac 96, H2AFZ 45, H3K4me2 41, H4K20me1 36, H3K79me2 36; CTCF 206; POLR2A 85.

## 2b. Cutoff check (two methods)
- Method 1: ENCODE REST API (anonymous, date_released) for all 5372 ENCSR in either list (5371 resolved; ENCSR432SZT redirects, not found).
  - Enformer: newest experiment release = 2018-07-12 (ENCSR768VNZ, TF ChIP-seq). 0 of 4505 after it. The PI's date is exactly right for Enformer.
  - Borzoi: ENCODE ChIP+DNase max = 2018-07-12 as well (subset). The only experiments after 2018-07-12 are 280 RNA-seq (226 total RNA, 54 polyA+), up to 2022-03-28. The date therefore holds for ChIP/DNase, and is false for RNA-seq.
- Method 2: prior repo check (FLASHZOI_OVERLAP.md): ENCODE experiments released 2010 to 2022-03-28 (consistent, RNA-driven).
- Origin of the date: it is the release date of the newest experiment in the Basenji2/Enformer target list, i.e. a data freeze. I found no document stating it; inferred from the data. Unverified: the authors' stated freeze rule.
- Per-year counts of Borzoi experiments: 2017 571, 2018 167, none in 2019-2020, 211 in 2021 (RNA), 69 in 2022 (RNA).

## 3. Exact overlap list
- Yes. Both target files carry the ENCODE experiment accession in the `file` path (.../encode/ENCSR.../summary/coverage.w5) and the ENCFF file accession in `identifier` (Borzoi: 4401/4401 ChIP+DNase rows start with ENCFF). Join our catalogue on ENCSR (extend with supersedes/superseded_by; one ENCSR moved: ENCSR432SZT -> ENCSR785BDQ). Level 2: same biosample term + assay + target, other experiment. Repo precedent: results/flashzoi_overlap (0 of 51 EIC blind tracks; 252/267 train).
- GEO ChIP (159), GEO ATAC (10), CATlas ATAC (222), FANTOM CAGE rows have no ENCSR: match by description/GSM. Unverified overlap with ChIP-Atlas (GSM-keyed): not computed.

## 4. AlphaGenome
- AG1 (Nature 649:1206, 2026): 5,930 human tracks; sources ENCODE, GTEx, 4D Nucleome, FANTOM5 (HF card google/alphagenome-all-folds; avsec-2026-alphagenome.xml in cruxvault/raw). No cutoff date stated in the text. Exact list is Supplementary Table 2 (ENCODE accessions); not in our raw files, unverified whether downloadable. The SDK metadata has name, strand, ontology_curie, biosample_name, data_source (docs: exploring_model_metadata); no accession column found.
- AG2 (Gayoso 2026): same bulk corpus as AG1 ("corpus matches AG1", pdf lines ~1475-1500); ChIP = ENCODE fold-change over control; accessibility = ATAC and DNase (ENCODE ATAC IS present, unlike Borzoi). Temporal split only for single-cell (CELLxGENE after 2025-10-01); none for bulk. Track lists: Supp Tables 2 and 4 (not in our PDF). Imputation model withheld 184 test + 26 validation tracks, but the released/API models are all-folds and saw other assays of those cells.
- Time rule: no ENCODE date cutoff is documented. A safe date is unverified; the portal-version date is in Supp Table 2. Practical rule: exact accession overlap, not a date. Since AG1 submitted May 2025 (accepted Dec 2025) a post-2025 release rule would be clean but kills the dataset (ENCODE data ends 2022 per prior note).

## 5. What is clean
- Clean from Borzoi/Flashzoi/Enformer: (a) ChIP/DNase experiments released after 2018-07-12 (no later ENCODE ChIP/DNase is in any list); (b) any ENCODE ATAC-seq (none in targets; but 10 GEO bone-marrow ATAC and 222 CATlas snATAC are in Borzoi, check cell types); (c) cell types absent from the lists. Same cell type with other assays is still seen (level c: 51/51 EIC blind tracks).
- Not clean: any experiment <= 2018-07-12 that is in the lists (252/267 EIC training tracks). Time-split tracks from before 2018-07 are leaked only when the experiment is in the list; check by ENCSR, since ENCODE did not include every pre-2018 experiment.
- Position protection: Borzoi/Flashzoi test fold3 (11.40% of chr1-22,X, 345,485,634 bp) and validation fold4 (11.40%) are held out; training target windows cover 68.95% (FLASHZOI_OVERLAP.md, table in section 3). All 4 replicates share the split (README, train.sh). Position safety exists only if we score on fold3 (cuts test to ~11%) and use replicate 0 (note: validation fold 4 was used for selection). Enformer used its own folds (not checked). AG: 8-fold 1-Mb split like Borzoi, fold-1 held out for fold models, but the all-folds models and API saw the whole genome.
- Note the encoder is frozen NT v2 in the settled design, which saw no tracks: no leakage rule needed there.

## Not verified
- Borzoi data-bucket table (requester-pays) vs repo table; Borzoi Nature Genetics text; AG Supp Tables 2/4; AG ENCODE freeze date; the Basenji2/Enformer fold definition.
