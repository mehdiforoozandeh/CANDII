# EIC completeness census and gap manifest (2026-12-20)

This folder lists what our EIC dataset still lacks, and where a released ENCODE alignment can fill each gap.
It was built read-only. No job was submitted, and nothing on a cluster was changed.
`SUBSTITUTIONS.tsv` belongs to another agent; this census does not edit it.

## Files

| file | rows | what |
|---|---|---|
| `CENSUS.tsv` | 363 | One row per challenge track: portal status, donor, replicates, table presence, views present, gap classes. |
| `MANIFEST_GAPS.tsv` | 169 | One row per gap, per source experiment, per biological replicate: candidate filtered and unfiltered alignments with accession, status, analysis, size, md5, read length, run type and mapped counts; ChIP control availability; `fill_route`. |
| `DEFECTIVE_CANDIDATES.tsv` | 174 | For the 7 defective challenge rows: every candidate source experiment, per replicate, with donor, biosample, library and alignments. It does not rank the candidates; the verification step decides which one is right. |
| `scripts/` | | The scripts that made the three tables (`build.py`, `defective.py`, `ana.py`) and the on-disk check (`statcheck.sh`). |

## Ground truth read

1. The challenge track list: `tests/fixtures/eic_published_accessions.tsv` (363 rows: 267 training, 45 validation, 51 blind).
2. The rebuilt training and validation tables: `fir:/scratch/mforooz/t434_rebuild/tables/eic_v1_4/` (2,780 rows; `measurements.tsv` sha256 `194cb8b5…5a49`; `missing.tsv` sha256 `dfe6cdf5…205d`). Its build list and ledger: `fir:/scratch/mforooz/t434_rebuild/eic/` (`build_list.tsv` sha256 `33c077f4…0b83`; `accession_ledger.tsv` sha256 `0a8fdb12…4507`).
3. The blind table: `nibi:/scratch/mforooz/t399/blind/tables/eic_v1_3_blind_t399/measurements.tsv` (sha256 `4eebdfdd…a532`). The rebuilt table holds only the 7 blind testbed experiments, so the blind census reads this table.
4. The old corpus store manifest: `fir:/project/def-maxwl/mforooz/CANDI_STORE/eic/manifest.json`.
5. The ENCODE portal, `/experiments/<acc>/?frame=embedded`, fetched 2026-12-20 for 555 experiments (the 363 named experiments, the 73 control tracks of the ledger, every `possible_controls` entry, every successor, and every same-assay same-tissue experiment of the 7 defective rows). The portal JSON is not committed (198 MB).

## Definitions

- **Pooled view present**: a `pooled.<layer>.base` row (layer not `testbed`) whose `counts_path` exists on disk. Checked on Fir for all 2,780 rows of the rebuilt table (2,780 of 2,780 exist) and on Nibi for the blind table.
- **Replicate views needed**: one `br<k>.*.base` row for each biological replicate that has released reads on the portal, when there are two or more such replicates. For an archived experiment, any replicate with reads counts. For a published-BAM ("native") build, every portal replicate counts.
- **Derived views**: the `depth0.50`, `depth0.25`, `depth0.125`, `nodedup` and `mapq0` arms that the build list expects. The `nodedup` and `mapq0` arms need the unfiltered alignment, so the derived-view rows list the unfiltered file.
- **fill_route = named**: the named experiment carries a released ENCODE4 GRCh38 alignment for every replicate that the gap needs (filtered alignment; unfiltered alignment for derived views). **successor_only**: only the successor carries one.
- **Mapped counts** come from the alignment's own portal quality metric (samtools stats for DNase-seq; the ChIP or ATAC alignment metric otherwise). `mapped_pairs` is paired mapped reads / 2. `mapped_unpaired_reads` is mapped reads minus paired mapped reads, so a replicate that mixes paired and single-end runs shows both.

## Result

| split | tracks | pooled view present | tracks with a gap | gap fillable from the named experiment's released ENCODE4 alignment | successor only |
|---|---|---|---|---|---|
| training | 267 | 263 | 19 | 12 (11 DNase-seq, 1 H3K4me3) | 7 (all DNase-seq) |
| validation | 45 | 44 | 1 | 1 (DNase-seq) | 0 |
| blind | 51 | 51 | 51 | 51 | 0 |
| all | 363 | 358 | 71 | 64 | 7 |

Arithmetic: 263 + 44 + 51 = 358 pooled views present; 363 - 358 = 5 absent. 19 + 1 + 51 = 71 tracks with a gap; 12 + 1 + 51 = 64 fill from the named experiment; 71 - 64 = 7 fill only from a successor. All 363 named experiments are in the old corpus store manifest. All 363 are on the portal: 356 released and 7 archived.

Second checks. The 5 absent pooled views agree with the `pooled.*.base` rows of the rebuilt table's `missing.tsv`: ENCSR191FOV, ENCSR269SIA, ENCSR275ICP, ENCSR921NMD, ENCSR437AYW. The 9 DNase-seq experiments with absent replicate views agree with its `br*.base` rows. The one gap that `missing.tsv` does not list is ENCSR539TKY, because its build list never planned replicate 2.

### Gaps by class

1. **Pooled view absent (5 tracks).** C15M02 (ENCSR269SIA), C18M02 (ENCSR275ICP) and C50M02 (ENCSR437AYW, validation) each have released ENCODE4 v3.0.0-alpha.2 GRCh38 filtered alignments for every replicate. For example, ENCSR437AYW has ENCFF552WGU: 8,395,170,387 bytes, md5 `62413cf49917cd5377aec847b4146aed`, 36 bp paired-end, 240,136,398 mapped reads = 120,068,199 pairs. C02M02 (ENCSR191FOV) and C24M02 (ENCSR921NMD) are defective rows (see below).
2. **Replicate views absent, training and validation (10 tracks).** These are 9 two-replicate DNase-seq experiments, plus C25M22. Every one except the two defective rows (C24M02, C47M02) has released ENCODE4 alignments per replicate.
3. **Pooled view omits a replicate (1 track): C25M22, ENCSR539TKY, H3K4me3.** The build used only replicate 1 (ENCFF290BQP, ENCFF848HSK). Replicate 2 has two released single-end 36 bp read files (ENCFF295XWS, ENCFF756KJS) that the build list never used. ENCODE4 v1.6.1 has a filtered alignment for replicate 2: ENCFF790PIQ, 18,110,245 mapped reads. The ledger's own `file_accession` for this track is ENCFF790PIQ.
4. **Derived views absent (12 DNase-seq training tracks).** These pooled views came from an earlier on-disk recovery and carry no arms: C08, C19, C20, C27, C33, C35, C40, C41, C44, C45, C47, C49 (M02). Nine fill from the named experiment's unfiltered ENCODE4 alignment. Three (C35M02, C47M02, C49M02) are defective rows.
5. **Blind replicate views absent (51 tracks).** The blind table lists `br<k>` rows for all 51 blind tracks (105 rows), but each `counts_path` points into a `NOT_BUILT/` folder. All 51 pooled blind views exist on Nibi, and scoring uses those. All 105 replicates have a released ENCODE4 filtered alignment from the named experiment (88 v1.5.1, 3 v1.8.0, 6 v1.9.1, 2 v1.6.1, 6 v3.0.0-alpha.2).
6. **Named experiment archived (7 tracks).** C02M02, C17M02, C24M02, C35M02, C39M02, C47M02, C49M02. These are the 7 defective rows. C17M02 and C39M02 are otherwise complete in the table; they were built from the archived experiments' own reads.

### ChIP-seq controls

46 ChIP-seq tracks carry a gap (45 blind, plus C25M22). For each one, ENCODE lists exactly one control experiment, and every one of those controls has a released ENCODE4 GRCh38 filtered alignment (column `control_experiments`). Our table already holds each control's pooled view (column `our_control_measurement`).

### The 7 defective rows: no successor is the same library

For all 7 rows, the successor experiment shares no library accession with the named experiment. In 6 of 7 it also shares no biosample. The exception is C02M02: ENCSR277KRY uses the same biosample ENCBS371OZD, but it is a different library (ENCLB202KDD against ENCLB513BBP + ENCLB707WVL), sequenced at 76 bp against 36 bp. So a successor alignment is a different measurement of the same donor, never the challenge's own reads. `DEFECTIVE_CANDIDATES.tsv` also lists the other experiments of the same assay and tissue from (a) the named donor and (b) the donor of the cell's other EIC tracks:

- C02M02 (adrenal gland): the named donor is ENCDO845WKR. The other C02 tracks are from ENCDO451RUA (5 of 7 tracks), and that donor gives ENCSR458AOS (released) and ENCSR848XIY (archived, superseded by ENCSR458AOS).
- C47M02 (upper lobe of left lung): the named donor is ENCDO271OUW. The other C47 tracks are from ENCDO793LXB (3 of 4), and that donor gives ENCSR702DPD (released) and ENCSR820WNB (archived, superseded by ENCSR702DPD).
- C17M02 (H1), C24M02 (K562) and C39M02 (SJCRH30) are cell lines with one donor. These rows list every unperturbed DNase-seq experiment of that donor: 2, 60 and 1 other experiments.
- C35M02 and C49M02: the portal holds no other experiment of that tissue from the same donor.

### Replicates the portal has but no one processed (not gaps)

Five ChIP-seq experiments have a replicate whose reads are all archived: ENCSR248KRU (C23M10, rep 3), ENCSR850QKN (C34M21, rep 3), ENCSR814XPE (C17M22, reps 3 and 4), ENCSR972SMV (C18M29, rep 2), and ENCSR883AQJ (C17M29, reps 2 and 4). ENCODE4 processing also left these replicates out. Our build matches the released set, so the census does not count them as gaps.

## Where I looked, and limits

- The "store" in this census means the measurement directories behind the tables (`/scratch/mforooz/onion/measurements` on Fir; `/scratch/mforooz/t399/blind/store` on Nibi), plus the old corpus store manifest. I did not open any `counts.h5`. The on-disk check tests file existence only.
- The blind pooled views were built by the EIC reprocessing recipe. Their replicate composition cannot be traced from the table, so `reps_in_pooled_reads` for blind rows repeats the portal's released replicates.
- In `MANIFEST_GAPS.tsv`, a successor row for a replicate gap lists every successor replicate, because no successor replicate shares a library with the named one.
- C47M02's named experiment (ENCSR490JVQ) has no GRCh38 alignment of any kind for replicate 2.

## Rerun

Run in a work folder that holds `t/` (the rebuilt tables), `bl/m_uncapped.tsv` (the blind table), `eic/` (build list and ledger), `store_exps.txt` (the experiment accessions in the corpus store manifest), `portal/<acc>.json` (embedded experiment JSON) and `defective_search.json` (the portal search for same-assay same-tissue experiments). Then run `python build.py; python defective.py` with the candii environment.
