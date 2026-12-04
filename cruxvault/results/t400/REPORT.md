# t400: the EIC counts under the ENCODE counting convention

Date: 2026-12-02. Branch `implementation/t400-encode-counts` (PR 75). Code: `tools/onion_data/extended_counts.py`, with the scan in `tools/onion_data/read_starts.py::scan(..., ext=(shift, extsize))`. The folder rebuilds with `bash runall.sh`.

## Result

- A new store version holds all 2,740 `eic_v1_2` rows, with the same accessions, pseudoreplicate halves and grid. Store: Fir `/scratch/mforooz/onion/measurements_ext` (174 GB, `counts.h5`, `pr1.h5` and `pr2.h5` per row). Tables: Fir `/project/def-maxwl/mforooz/ONION/tables/eic_v1_3`. Columns 1–39 of `measurements.tsv` are byte-identical to `eic_v1_2`. Only `counts_path` and `sha256` changed. `ext.tsv` beside the tables gives each row's shift, extsize and fraglen source.
- The MACS2 gate passed on every assay class. A real `macs2 callpeak -f BED --nomodel --shift S --extsize D --keep-dup all -B` (no `--SPMR`) was run on 14 tracks, and its treat_pileup was sampled at every bin centre. On every track, **0 of the bins differed** from the stored counts. The tracks were 12 on Fir and 2 on Nibi:
  - Fir, MACS2 2.2.9.1: 2 tracks per class, plus a crop view and a depth view. Each track had 123,530,780 bins.
  - Nibi, MACS2 2.2.4 from the chip-seq-pipeline2 v2.2.2 image: 1 H3K27ac and 1 DNase-seq testbed track. Each track had 121,241,684 bins (the testbed grid has no chrY).
- The read set is the one behind `eic_v1_2`. In the same scan, the builder rebuilt the overlap counts and compared them with the stored `eic_v1_2` files on every bin. All 2,740 rows × 3 files matched: 0 differing bins (`out/store_summary.tsv`, `gate_passed` = 1 on every row).
- Store integrity: `extended_counts.py verify` passed on 2,740 of 2,740 rows. It checks the sha256 against the provenance, `counts = pr1 + pr2` on every chromosome, and the recorded gate (`out/verify_tail.txt`).

### Gate per track (`out/gate*/*.gate.json`)

| track | class | MACS2 | differing bins | nMSE of the bin mean vs the stored value |
|---|---|---|---|---|
| ENCSR000DQV.pooled.uniform.base | narrow histone, SE | 2.2.9.1 | 0 | 0.00027 |
| ENCSR806XIU.br1.uniform.base | narrow histone, PE | 2.2.9.1 | 0 | 0.00113 |
| ENCSR000AKX.pooled.uniform.base | broad histone, SE | 2.2.9.1 | 0 | 0.00710 |
| ENCSR474VGQ.br1.uniform.base | broad histone, PE | 2.2.9.1 | 0 | 0.00423 |
| ENCSR000DTG.pooled.uniform.base | control, SE | 2.2.9.1 | 0 | 0.02589 |
| ENCSR394DWD.br1.uniform.base | control, PE | 2.2.9.1 | 0 | 0.00251 |
| ENCSR000EOA.br1.uniform.base | DNase-seq | 2.2.9.1 | 0 | 0.00121 |
| ENCSR000FJH.pooled.uniform.se | DNase-seq, SE view | 2.2.9.1 | 0 | 0.00083 |
| ENCSR851EBF.pooled.uniform.base | ATAC-seq, PE | 2.2.9.1 | 0 | 0.00118 |
| ENCSR210NKB.pooled.uniform.se | ATAC-seq, SE view | 2.2.9.1 | 0 | 0.01290 |
| ENCSR738SXD.pooled.uniform.crop36 | narrow histone, crop view | 2.2.9.1 | 0 | 0.00138 |
| ENCSR850QKN.pooled.uniform.depth0.50 | narrow histone, depth view | 2.2.9.1 | 0 | 0.00090 |
| ENCSR131DVD.pooled.testbed.base | narrow histone (testbed) | 2.2.4 (pipeline image) | 0 | 0.01139 |
| ENCSR903SKE.pooled.testbed.base | DNase-seq (testbed) | 2.2.4 (pipeline image) | 0 | 0.00162 |

The last column is informative only. It measures how far a bin-mean rule would be from the chosen bin-centre rule, as nMSE = sum (stored − bin mean)² / sum (bin mean − its mean)².

### Store by class (`out/summary_by_class.tsv`)

| class | rows | extsize median (min–max), bp | extended counts per read, median | overlap counts per read, median |
|---|---|---|---|---|
| ATAC-seq | 30 | 150 (150–150) | 5.99 | 4.10 |
| DNase-seq | 147 | 150 (150–150) | 6.00 | 2.44 |
| broad histone | 901 | 179 (105–300) | 7.15 | 2.44 |
| control | 408 | 160 (119–402) | 6.39 | 2.43 |
| narrow histone | 1254 | 150 (105–755) | 5.98 | 2.44 |

Each read covers extsize / 25 bin centres on average, and the medians agree with that. DNase-seq, for example, gives 150 / 25 = 6.00.

## The count rule

The rule follows SPEC.md sections 4 and 8. Each tagAlign line is one read (BED mode), so paired-end mates are extended one by one. MACS2 places a read at `start` on `+` and at `end` on `−`. Its fragment is `[pos + shift, pos + shift + extsize)` on `+` and `[pos − shift − extsize, pos − shift)` on `−`, and the start is clipped at 0.
- ChIP-seq histone and control: shift 0, extsize = fraglen.
- ATAC-seq: shift −75, extsize 150. The onion ATAC tagAligns already carry the pipeline's Tn5 shift (`align_views.TN5_AWK`), so no second shift is applied.
- DNase-seq: shift −75, extsize 150, on the 5' end (PI ruling 19).

**Bin rule (agent decision, reversible; for the spec's Decisions list).** The value of 25 bp bin i is MACS2's treat_pileup without `--SPMR` at the bin-centre base 25 i + 12. I chose it over the mean over the bin for 3 reasons. First, the value is an integer, so the NB/Poisson likelihoods stay on integer counts. Second, the uint32 layout of `eic_v1_2` is kept. Third, the gate is exact equality. The bin mean is within an nMSE of 0.0003–0.026 of it (table above).

**fraglen** (`ext.tsv`, column `source`):

| source | rows | rule |
|---|---|---|
| xcor | 1,851 | the measurement's own chip-seq-pipeline2 cross-correlation estimate, `rep<i>.xcor.qc` of its pipeline run. Pooled rows use the rounded replicate mean (chip.wdl); replicate rows use replicate i. Pipeline-run arms (`crop36`, `crop50`, `se`) use their own run. Derived views (depth, MAPQ, dedup, antibody proxy) keep their library's base-run value. |
| table | 72 | the testbed rows' `frag_len` column (from t112) |
| side_table | 40 | `eic_v1_fraglen.tsv` (the replicate-mean estimate) |
| control_mean | 342 | controls: the rounded mean fraglen of the ChIP-seq experiments that name the control |
| assay_median | 258 | 192 native-layer histone rows (32 experiments with no uniform pipeline run, so no xcor), and 66 controls that no treatment names (median of 246 ChIP-seq experiments, 158 bp) |
| access_fixed | 177 | ATAC-seq and DNase-seq: 150 bp |

## Where code still assumes overlap counts

The extended counts are already the MACS2 pileup. Each item below must change before a converter reads `eic_v1_3`. The fixes belong to the converter task (t402). Nothing was changed here.

1. `tools/onion_eval/signal_from_counts.py`.
   - `pileup_from_counts` (count × d / (rl + 25)) is applied to the treatment for the ATAC/DNase lambda (line 527) and to the control (line 541).
   - `_score_pileup` scales by d / (rl + 25) (lines 529, 545).
   - With extended counts, the scale must be 1.
   - The default `pileup = "box_d"` spreads the counts over a box of d a second time. Extended counts need `inbin`, or a new form with no spread and no rescale.
   - `hotspot2_normalized_density` converts counts to cuts with 25 / (rl + 25) (line 328). An extended DNase-seq count is already the cut sum over a 150 bp window, which is hotspot2's density up to its 20 bp step. So the density is count × 1e6 / depth, with no box.
2. `src/candi/store/pval_from_counts.py` already assumes a fragment pileup. Its docstring says the control counts "ARE a fragment-extended pileup already", which was wrong for `eic_v1_2` and is right for `eic_v1_3`. Also, `genome_lambda_bg` = sum(counts) × 25 / gsize equals d × N / gsize for extended counts. One residual remains. MACS2 builds the control's d-window lambda from a symmetric ±d/2 extension around the 5' end (`directional=False`), but `eic_v1_3` controls are 3'-extended. The 1 kb and 10 kb windows are insensitive to that shift; the d term is not. The strand-specific read-start store can rebuild the symmetric form exactly.
3. These callers pass `eic_v1_2`-style counts through the routes above: `tools/onion_eval/score.py`, `tools/eic_entry/score_entry.py`, `tools/onion_eval/ag2_baselines.py`, `tools/onion_eval/control_eval.py`, `tools/onion_eval/nb_signal_checks.py`, `tools/minicandi/predict.py` and `tools/eic_entry/ladder_probe.py`. These modules also use the read-length counting rule κ = (rl + 25) / 25 or `SPAN_EXTRA`: `tools/onion_eval/ag2_space.py`, `tools/t125/hmap/{formula,caller}.py`, `tools/eic_entry/{diag_scale,collect_postpile,collect_spanfix}.py`. A switch on the counts file's `counting_rule` attribute would let one code path serve both versions.
4. Training (t401) needs an average-signal input built from `eic_v1_3` (the `eic_v1_average.h5` analogue). It does not exist yet.

## Limits

- The 192 native-layer histone rows use an assay-median fraglen (155–200 bp). ENCODE's own xcor for those experiments was not fetched.
- At the very end of a chromosome, MACS2 clips a fragment at its own chromosome length estimate, and this builder does not. No gated bin differed, so the effect did not show on 14 genome-wide tracks.
- Reproduction site: Fir. The tagAligns behind `eic_v1_2` are on Fir disk (`/scratch/mforooz/rs392/tars`, extracted to `/scratch/mforooz/t400/work`). On Nibi they exist only on nearline. The store is not on Nibi yet.

## Jobs (Fir unless stated)

- untar 7815505–7815510
- probe recount 7817269
- gates 7818466–7818477; the earlier 7817270–7817281 failed (the MACS2 2.2.8 wheel does not import)
- full recount arrays 7819492–7819498 (232 tasks)
- verify and summary 7841605
- Nibi: probe recount 29283433, gates 29283434 and 29283435
- tests 7841587; the first run, 7818904, hit its time limit
