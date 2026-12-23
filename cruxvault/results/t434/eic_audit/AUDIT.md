# EIC processing audit: did each experiment's own metadata drive its processing?

Date: 2026-12-20. Branch `exp/t434-final-recipe`. Scope: the current tables `eic_v1_3_2` (Fir
`/project/def-maxwl/mforooz/ONION/tables/eic_v1_3_2`, 2,683 rows, 374 experiments) and its
`ext.tsv`. The ENCODE reference values come from the portal REST API, fetched on 2026-12-20.
The experiments that are filled from published alignments are not in `eic_v1_3_2` yet; they
have their own section at the end.

## Verdict on fragment extension

The rule is correct where we ran the ENCODE pipeline from FASTQ. We used the
fragment length of each replicate's own cross-correlation run. On the uniform layer this value
equals ENCODE4's published `estimated_fragment_len` exactly in 594 of 605 rows, and is within 5 bp
in 601 of 605 rows.

The rule is wrong in two places:

1. **Native layer (37 histone experiments: 31 training tracks, 6 validation tracks).** We did not
   use a published value. The 31 training tracks took the assay median, and the 6 validation
   tracks took our own signal-step value. ENCODE publishes a value for every one of these
   replicates. The assay median is off by a median of 28 bp and at most 60 bp (pooled rows, against
   ENCODE4). The extension length sets the count per read (extsize / 25 bin centres), so the total
   count of these tracks is off by a factor of 0.75 to 1.43. For example, ENCSR702RZM is
   170 / 228 = 0.75, and ENCSR849NQE is 200 / 140 = 1.43.
2. **A replicate-numbering bug (2 rows).** For an experiment whose biological replicates are not
   numbered 1..n, the view `br<b>` read the pipeline file `rep<b>`. The run numbers its
   replicates by rank (`fastq_uniform.unit_reps`), so `br3` of replicates {1, 3} is `rep2`.
   ENCSR442DGE.br3 used 115 bp where ENCODE publishes 220 bp, and ENCSR883AQJ.br3 used 240 bp where
   ENCODE publishes 205 bp. The pooled rows were correct. The same bug also gave wrong quality
   covariates (see check 3.8). It is **fixed in code** on this branch, with tests.

## 1. The rule as the code implements it

| item | rule | where |
|---|---|---|
| ChIP histone fragment length | the replicate's own `rep<k>.xcor.qc`, column 3, first value (phantompeakqualtools, as chip-seq-pipeline2 v2.2.2 runs it). Pooled = rounded mean of the replicate values (chip.wdl). Derived views (depth, mapq0, nodedup) keep the base value; crop36, crop50 and se use their own run. Fallbacks in order: the table's `frag_len` (testbed), the side table, the assay median. | `extended_counts.py::fraglen_rows`, `xcor_reps`, `chip_mean` |
| ChIP control | shift 0, extsize = rounded mean of the pooled fragment lengths of the treatments that cite it; with no citing treatment, the median over all ChIP experiments. ENCODE publishes no control fragment length (0 of 55 controls carry one), because MACS2 extends a control by its treatment's value. | `fraglen_rows` (`control_mean`, `assay_median`) |
| DNase-seq | shift −75, extsize 150, centred on the 5' end. | `ACCESS_SHIFT`, `ACCESS_EXTSIZE` |
| ATAC-seq | shift −75, extsize 150 on the tagAlign, which already carries the Tn5 shift (+4 / −5); no second shift. Same as the ATAC pipeline's MACS2 call. | `align_views.TN5_AWK`, `EXT_RULE` |
| paired-end | Each tagAlign line is one read; both mates are extended by the fragment length, one by one (BED mode). The observed insert is not used. This is how chip-seq-pipeline2 calls MACS2. | `EXT_RULE`, `read_starts.scan` |
| read end | MACS2 position: `start` on `+`, `end` on `−`. Fragment `[pos+shift, pos+shift+extsize)` on `+`, `[pos−shift−extsize, pos−shift)` on `−`, start clipped at 0. | `read_starts.scan(ext=...)` |
| bin assignment | the value of bin i = the number of fragments that cover base 25 i + 12 (the bin centre), i.e. the MACS2 treat_pileup without `--SPMR`, sampled at the centre. I checked the index arithmetic: `ceil((a−12)/25) ≤ i < ceil((b−12)/25)`. A real MACS2 run matched on every bin of 14 tracks (t400 gate). | `read_starts.scan`, `extended_counts.macs2gate` |
| units | integer fragment coverage at the bin centre, uint32, one dataset per chromosome, grid `floor(len/25)`; `counts = pr1 + pr2`. | `extended_counts.run`, `verify` |

## 2. Fragment length: ours against ENCODE's, every ChIP histone row

Table: `fraglen_vs_encode.tsv` (659 base rows: the pooled and replicate units). Difference = ours −
published. Rows that differ by more than 5 bp from ENCODE4:

| layer, source | rows | exact | within 5 bp | over 5 bp | median abs | max abs |
|---|---|---|---|---|---|---|
| uniform, own xcor, pooled | 232 | 226 | 230 | 2 | 0 | 25 |
| uniform, own xcor, replicate | 373 | 368 | 371 | 2 | 0 | 25 |
| uniform, side table, replicate (the bug) | 2 | 0 | 0 | 2 | 70 | 105 |
| native, assay median, pooled | 31 | 0 | 2 | 29 | 28 | 60 |
| native, assay median, replicate | 6 | 0 | 0 | 6 | 50.5 | 60 |
| native, side table (signal step) | 8 | 3 | 4 | 4 | | 20 |
| testbed (blind, t112 values) | 6 | 2 | 4 | 2 | | 20 |

The four uniform rows over 5 bp come from read-set differences, not from the rule:
- ENCSR499RMZ.br1 (185 against 210): we aligned this replicate paired-end, and ENCODE4 aligned it single-end. Its pooled row is 202 against 215.
- ENCSR437ORF.br1 (135 against 125): ENCODE4 cropped its 72 bp runs to 36 bp.
- ENCSR539TKY.pooled (260 against 235): we pool replicate 2 only (t403), so the value is replicate 2's 260. ENCODE pools 210 and 260.

The near-total exact agreement shows that our uniform reads are ENCODE4's reads (section 3.2).

**ENCODE4 against ENCODE3.** On 225 pooled uniform rows, ENCODE4 and ENCODE3 publish values that
differ by more than 5 bp in 92 rows. The 5th–95th percentile of (ENCODE4 − ENCODE3) is −13 to
+109 bp. Our values follow ENCODE4, because our reads are ENCODE4's. The published challenge
tracks likely came from ENCODE3 processing, because the challenge predates most ENCODE4
analyses. If so, a reproduction of a published fold-change track must use the ENCODE3 value. This
is not an error in our counts. It is a fact the reproduction work needs, and both values are
in the table.

**Recommendation for the native layer.** Use the ENCODE3 GRCh38 value. Our native reads are
ENCODE3's unfiltered redacted alignment, re-filtered with our filter (MAPQ 30, Picard dedup). So
the ENCODE3 estimate describes these reads, and it is likely also the value behind the challenge's
tracks. `native_published_fraglen.tsv` holds both values for all 45 native histone base rows,
in the side-table schema that `extended_counts.py fraglen --side-table` already reads. I checked
this offline: with it, all 230 native histone rows take the published value (source
`side_table`). The 48 native control rows follow, because their extsize is the mean of their
treatments. This is a recount of 278 rows on the cluster. I did not run it.

## 3. The other metadata

### 3.1 Run type
- ChIP: 474 of 484 uniform replicate rows match ENCODE4's `mapped_run_type`. 8 differ. These are paired-end replicates in experiments whose other replicates are single-end: ENCSR327OGS, ENCSR474VGQ, ENCSR499RMZ, ENCSR521AIV (validation), ENCSR536SZD, ENCSR790QWJ, ENCSR835YBD and ENCSR847UJW. 2 more (ENCSR539TKY, ENCSR972SMV) are pooled-only rows with no single ENCODE4 replicate to compare. ENCODE4 aligned every replicate of those experiments single-end from mate 1. We aligned each replicate as its own run type. In the paired-end replicates, both mates are extended, so the count per fragment is 2 against ENCODE4's 1. The usable fragments differ by −8% to +5%.
- **Bug: pooled `depth_fragments` of these mixed experiments.** The builder divided the pooled lines by the *first* replicate's lines per fragment (`align_views.build`, `lpu=cfg["_src_lpu"][units[0]]`). For example, ENCSR499RMZ (paired-end replicate first) has 80,673,800 lines / 2 = 40,336,900, against a true 30,767,581 + 19,138,638 = 49,906,219 fragments. ENCSR536SZD (single-end replicate first) stores 87,023,026 against a true 35,871,436 + 25,575,795 = 61,447,231. Over the 7 training experiments, the stored value is 0.63× to 1.42× the true value. The counts and `depth_reads` are correct; only the `depth_fragments` covariate is wrong. It is **fixed in code**: the pooled value is now the sum of each replicate's own fragments. The 63 pooled rows (base plus derived arms) need a table rebuild, not a recount. ENCSR000FJH (DNase, mixed) is correct, because DNase counts 1 line per read.
- DNase and ATAC: run types match ENCODE4 on every row that has an ENCODE4 analysis.

### 3.2 Read set (read length, trimming, MAPQ, duplicates, genome), measured by usable fragments
This is the strongest check, because a difference in any filter setting changes the count.
- ChIP uniform: 403 of 484 replicate rows equal ENCODE4's `usable_fragments` exactly (`chip_readset_vs_encode.tsv`). Of the 81 that differ:
  - 64 are replicates where ENCODE4 cropped some or all reads below their FASTQ length. 56 rows are cropped wholly (for example 36 bp to 28 bp, 76 bp to 36 bp), and 8 rows had their longer runs cropped. We align full-length reads (the WDL default; `fastq_uniform.py`, no `crop_length`).
  - 8 are the run-type cases above, and 2 are the pooled-only rows.
  - 2 are experiments where we include one released FASTQ that ENCODE4's analysis did not use (ENCSR955IXZ.br1 ENCFF551ZSP, ENCSR976JHS.br1 ENCFF212RJL).
  - 5 differ by at most 0.37% with the same FASTQs and no crop (ENCSR000EWK, ENCSR394DWD ×2, ENCSR987PNT ×2).
  - The median absolute difference over the 69 same-FASTQ rows is 4.1%, and the maximum is 14.8%.
- **Read length (covariate).** `read_length` is the run's shortest FASTQ length (`fastq_uniform.py:374`), and we do not crop. So for a replicate with longer reads, the covariate understates the aligned length. This has no effect on the counts.
- **MAPQ.** ChIP and ATAC use 30, the chip.wdl and atac.wdl default. DNase uses 10. I confirmed from the source that the DNase pipeline's `filter_reads.py` (stampipes tag `bwa_2.6.0-rc-2`) defaults `--min_mapq` to 10, and that the WDL passes no value. The exact usable-fragment matches confirm both thresholds. ATAC runs with `multimapping 4`, so its filter ignores the MAPQ threshold, but the table still records `mapq_threshold = 30` for ATAC (a minor labelling inaccuracy).
- **Duplicates.** ChIP and ATAC: Picard, removed, the pipeline default; confirmed by the exact matches. DNase: the pipeline only flags duplicates, and our base drops the flagged reads (`-F 1024`, `align_views._named_split(drop_dups=dnase)`). This matches ENCODE4's filtered total minus its duplicates exactly. For example, ENCSR000EMD.br2 is 51,381,048 − 14,404,734 = 36,976,314. ENCODE4's own DNase density step (hotspot2 `cutcounts.bash`) reads the nuclear BAM with no duplicate filter of its own. So our DNase base differs from ENCODE4's density input by the duplicate fraction (28% on that replicate). The `nodedup` arm holds the duplicate-inclusive version. This is a design choice, not a bug. The reproduction work needs it.
- **Accessibility read sets** (`accessibility_readset_vs_encode.tsv`): 24 of 30 rows match ENCODE4 exactly (all 4 ATAC rows and 20 DNase rows). ENCSR179CDH, ENCSR278FVO and ENCSR477RTP differ by 40, 117 and 16 reads, i.e. under 0.0002%. ENCSR700ILE and ENCSR794OFW have no ENCODE4 analysis. ENCSR903SKE is a blind testbed track, built by the ATAC pipeline as single-end with a 50 M cap, while ENCODE4's analysis is paired-end. I did not touch it, because it is blind.
- **Genome build.** GRCh38 no-alt analysis set with EBV, and ENCODE's own BWA index ENCFF643CGH (`fastq_uniform.GENOME_FILES`). The exact matches confirm it.

### 3.3 Control pairing
All 270 pooled histone rows that cite a control cite one of the experiment's ENCODE
`possible_controls`. 6 rows cite no control. 89 experiments list 2 or 3 possible controls, and
our row cites the first (`align_views.py:1592`). I did not check which control ENCODE4's signal
used for those 89.

### 3.4 Blacklist
The counts carry no blacklist, and neither do ENCODE's signal tracks. The blacklist enters only
through the store mask (`genome/mask.h5`, ENCODE hg38 v2, 636 intervals, `STORE.md`) at training
and evaluation. The pipeline's own blacklist input is ENCFF356LFX, used only for peaks. This check
passes.

### 3.5 Quality covariates of replicate views (the same numbering bug)
`build_tables._qc_rep` read `rep<b>` for `br<b>`. ENCSR131IUA (replicates 2 and 3) shows it:
`br2` holds NRF 0.968444 and PBC2 35.319552, which are replicate 3's values (ENCODE file
ENCFF668JFF), while its depth 22,860,278 is replicate 2's. `br3` is empty. ENCSR442DGE.br3 and
ENCSR883AQJ.br3 have empty nsc, rsc, frag_len, nrf, pbc1 and pbc2. The covariate fill does not
touch these columns, so the wrong values stand in `eic_v1_3_2`. The fix reads `k` from the view's
own source file (`readset.source.path`, `.../rep<k>.filtered.bam`).

## 4. Verdicts

| check | verdict | effect |
|---|---|---|
| fragment length, uniform layer | correct (594 / 605 exact against ENCODE4; the 4 rows over 5 bp come from the read set) | none |
| fragment length, native layer | **wrong**: no published value used | 31 training and 6 validation tracks, extsize off by up to 60 bp, total count 0.75–1.43× |
| fragment length, replicate numbering | **bug, fixed** | 2 replicate rows (one training, one validation), 105 and 35 bp |
| control extension | correct by design (ENCODE publishes none) | native controls inherit the native error |
| DNase / ATAC extension | correct (matches the ENCODE ATAC MACS2 call; DNase per PI ruling 19) | none |
| run type | correct per replicate. Deviation: ENCODE4 aligned 8 mixed-experiment replicates single-end | count per fragment 2 against 1 in those replicates |
| pooled depth_fragments, mixed run type | **bug, fixed** | 7 training experiments, 63 rows, covariate 0.63–1.42× |
| read length and trimming | deliberate deviation: ENCODE4 cropped 64 replicate rows; we keep full length | usable reads −15% to +14% |
| MAPQ | correct (30 ChIP/ATAC, 10 DNase); ATAC's recorded 30 is moot | none |
| duplicates | correct for ChIP/ATAC. DNase base drops flagged duplicates; ENCODE4's density keeps them | DNase base depth lower by the duplicate fraction |
| control pairing | correct (all in `possible_controls`); first-of-several choice not checked | unknown for 89 experiments |
| genome build | correct | none |
| blacklist | correct (not in the counts; the mask applies it) | none |
| quality covariates of replicate views | **bug, fixed** | 4 rows |

## 5. Stored measurements this invalidates (`affected_measurements.tsv`, 347 rows)

- **Recount (extended counts wrong):** 2 replicate rows (the numbering bug); 230 native histone rows (192 training, 38 validation); 48 native control rows that derive from them.
- **Table rebuild only (counts correct):** 63 pooled rows of the 7 mixed-run-type experiments (`depth_fragments`), and 4 replicate rows (quality covariates).
- The read-start store (`read_starts.py`) and the overlap counts `eic_v1_2` do not depend on the fragment length, and are unaffected.

To regenerate the extension table with both fixes: `extended_counts.py fraglen --tables <tables>
--xcor-root <work root> --side-table <merge of eic_v1_fraglen.tsv and native_published_fraglen.tsv>`,
then `run` on the listed rows. The native rows must take the published table ahead of the old side
table on a key collision. That is the only merge rule.

## 6. Experiments filled from ENCODE's published alignments

These are ENCSR275ICP, ENCSR269SIA, ENCSR277KRY (the substitute for ENCSR191FOV, row 280), and the
candidates ENCSR437AYW and ENCSR000EOT. None is in `eic_v1_3_2`, so sections 2–5 do not cover
them. On this route, five of six measurements come from ENCODE's filtered BAM, made by DNase
pipeline v3.0.0-alpha.2. Only `mapq0` re-runs our v3.0.0 filter
(`stage_published_bams.py` docstring, `align_views.py:741-743, 814-820`).

**What differs between v3.0.0-alpha.2 and v3.0.0, from the pipeline source**
(`gh api repos/ENCODE-DCC/dnase-seq-pipeline/compare/v3.0.0-alpha.2...v3.0.0`, 7 commits):
- **No file on the alignment or filtering path changed.** The `Dockerfile` is byte-identical between the tags. It pins BWA 0.7.12, samtools 1.10, bedops v2.4.35, hotspot2, and stampipes at tag `bwa_2.6.0-rc-2`, which holds `filter_reads.py`. The task file `wdl/tasks/stampipes.wdl` has the same git blob (0d900c79) in both tags. No filter or merge subworkflow appears in the diff.
- The changes are:
  - version strings (`dnase.wdl`, `references.wdl`);
  - integer instead of string inputs in the templates;
  - optional gzipped reference inputs (`nuclear_chroms_gz`, `bias_model_gz`, a new `make_txt_from_txt_gz` unpack step);
  - extra runtime sizes (`runtimes.json`);
  - one new peak output (`tenth_of_one_percent_peaks_starch`);
  - tests.
- So by source, our filter and ENCODE's are the same program with the same defaults (`--min_mapq 10`, `--max_mismatches 2`, `--max_insert_size 750`).

There are two limits to that claim:
1. The two images were built at different times. The tool versions are pinned, but the base OS packages are not, so the claim covers the source and not the bytes.
2. A moved git tag on stampipes would escape it.

The measured agreement covers both limits. On the 23 DNase rows with an ENCODE4 analysis (section 3.2), our v3.0.0 runs gave the same filtered read counts as ENCODE's v3.0.0-alpha.2 files: exactly on 20, and within 117 reads on the other 3. `stage_published_bams.py --check-refilter` repeats that test per fetched replicate, and should be run on each. For fetched rows, the duplicate rule (3.2) and MAPQ 10 apply unchanged, because base drops flagged duplicates from ENCODE's filtered BAM as it does from ours.

## Code changes (this branch)

- `tools/onion_data/extended_counts.py`: `pipeline_rep` maps `br<b>` to `rep<k>`. It uses the run's `arm.json` if present. Otherwise it uses the rank among the table's replicates when the table lists as many as the run has. Otherwise it keeps the old identity rule. Unchanged rows keep their old values, because k = b whenever the replicates are 1..n.
- `tools/onion_data/build_tables.py::_qc_rep`: k from the view's `readset.source.path`.
- `tools/onion_data/align_views.py`: the pooled `depth_fragments` (meta and h5 attrs) is the sum of the replicates' own fragments.
- Tests: `test_fraglen_of_a_replicate_follows_its_pipeline_replicate`, `test_qc_of_a_replicate_view_reads_its_own_pipeline_replicate`, `test_pooled_depth_fragments_sum_each_replicates_own_lines_per_fragment`. The 31 test files of `onion_data`, t392 and t400 pass (428 tests).

## Where I looked, and what I did not check

- ENCODE: `/search/` for File (alignments, unfiltered, redacted, FASTQ) and Experiment, for all 374 experiments; embedded quality metrics for the 22 accessibility experiments. The scripts are in `scripts/` (set `AUDIT_WORK` to a folder with `t/` = a copy of the tables and `enc/` = the portal cache; the cache is not committed).
- Not checked:
  - which control ENCODE4 used when it lists several;
  - whether bedops `bam2bed` drops duplicate-flagged reads by default (I read only `cutcounts.bash`, which applies no flag filter of its own);
  - the new builds outside `eic_v1_3_2`.
