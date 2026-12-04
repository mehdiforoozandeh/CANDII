# Epi4D gates (t405, chunk C11)

This file fixes the gate rules of the Epi4D build and plans the runs. No gate has run in t405 yet.
Code: `tools/epi4d/gates.py` and `tools/epi4d/compare_bw.py`. Tests: `tests/test_epi4d_gates.py`.
Sources: `cruxvault/results/t399/PILOT.md` section 0 (rules fixed on 2026-12-02 before any result),
`cruxvault/INSTRUCTIONS/BigDataSet-Dec01/DESIGN.md` section 4, decision rows 6, 10, A8, A20, A21.

## 1. Reproduction gates

The rules are the pilot's, unchanged.

- Gate (a): our MACS2 signal p-value track and fold-change track (chip-seq-pipeline2 v2.2.2 task
  scripts in the image) are compared with the released bigwigs. Both are 25 bp bin means on chr1-22,
  chrX, chrY; an uncovered base is 0 (`compare_bw.compare`). Pass: Pearson r >= 0.99 on both tracks.
  DNase-seq has no released MACS2 track, so gate (a) does not apply; the Spearman correlation of our
  p-value track with the read-depth normalized signal is a diagnostic. A control has no released
  track, so only gate (b) applies.
- Gate (b): the base view's extended count equals MACS2 2.2.4 `treat_pileup` (no `--SPMR`, no
  control, the same `--shift` and `--extsize`, read from the base h5 attrs) at base 25 i + 12 of every
  bin. Pass: 0 differing bins.
- Second method for gate (a): `python -m epi4d.compare_bw --second-method <ours> <theirs>` recomputes
  r from per-base values (the pilot's `verify_gate.py`).
- Sample (decision row 10): at least 2 measurements per assay x source x pipeline version, about 110
  in all. Chunk C13 picks them in `canary.tsv`. A failure blocks only its stratum. EpiATLAS is its
  own source, so an EpiATLAS miss fails only the EpiATLAS stratum of that assay.
- Run: `epi4d build <id> --gates` calls `gates.reproduction` after the count stage and writes
  `<work>/<id>/gates.json`; the gate steps go to `<store>/<id>/steps_gates.tsv` (stage `gates`), so
  the cost collection can split gate job-h from production job-h.
- Released tracks: `m["comparison"]` (from `epi4d gate reproduction --comparisons <tsv>`), else an
  ENCODE REST lookup at run time (`gates.released_tracks`: the newest ENCODE4 analysis with the
  widest replicate set, as the pilot's `resolve_picks.py`). Compute nodes reach the ENCODE portal on
  both clusters (Nibi probe job 29469156, `setup/download_rate_nibi.tsv`; Solar in the pilot). An
  EpiATLAS measurement must carry its IHEC p-value and fold-change bigwig URLs in the comparisons
  TSV, or its gate (a) is not run.

## 2. Filtered-count gate (decision A8)

- Rule: our filtered read count (the `total` line of the `samstats.qc` that `encode_task_filter.py`
  writes) equals the flagstat total of the released filtered BAM, per replicate. A pipeline version
  passes when every replicate checked is exact (`gates.filtered_count`, `gates.version_verdicts`).
- Versions in the pilot: 50 of 50 ChIP-seq and ATAC-seq replicates exact over 7 versions (v1.4.0 to
  v1.9.1); DNase-seq v3.0.0-alpha.2 0 of 2 exact (`PILOT.md` section 3). Those 7 versions use the
  released filtered BAM as the base.
- Versions absent from the pilot use our filter on the unfiltered BAM until a canary replicate of
  the version matches. The check then needs both BAMs of each replicate in `<dl>`.
- Inputs: our count from `meta["filter_qc"][<unfiltered file name>]` (a samstats.qc path) when the
  prep stage ran our filter; otherwise the gate runs the filter itself. The released count from
  `meta["released_flagstat"][<filtered file name>]`; otherwise the gate runs `samtools flagstat` in
  the image. These 2 meta keys are new; the reads stage (C8) may fill them.
- Cost per replicate when the gate runs the filter: 0.653 job-h (the pilot's base filter pass,
  `PILOT.md` section 4), plus a few minutes for flagstat.

## 3. Emulation gates (decision row 6, DESIGN.md section 4)

Status of every emulated view (crop36, crop50, pe2se): **pending Fir or restore**. The emulation
gates do not block the base views or the canary build (foreman ruling 8, decision A20).

### Rule, fixed before any result

`emulation_pass` is true when `1 - r_emulated <= 1 - r_halves` and
`abs(lfc_emulated) <= abs(lfc_halves)` (`gates.emulation_pass`, `gates.emulation_gate`).

- r: genome-wide Pearson r of the 25 bp extended counts (`extended/<chrom>`, or the top-level
  datasets of a t400 `counts.h5`), on the main chromosomes both files share.
- lfc: the t133 peak-height log2 ratio, log2(mean a / mean b) over the base view's top 1% bins
  (raw counts, no blacklist, ties broken by position; `tools/t118/knob_effects.py` used chr19 and
  chr21 with a blacklist, and this gate uses the whole genome as `DESIGN.md` section 4 states).
- `r_emulated`, `lfc_emulated`: the emulated view against the real FASTQ-built view.
  `r_halves`, `lfc_halves`: the 2 pseudoreplicate halves of the reference's base reads
  (`encode_task_spr.py`, seed `ids.seed(view_id)`).
- A view that fails is dropped from the build and reported. Its rule is not tuned until it passes.

### Strata

| stratum | emulation input | references |
|---|---|---|
| `crop36` | the reference's base reads, filtered by the Umap k36 track | 37 uniform + 6 testbed rows |
| `crop50` | the same, Umap k50 | 34 uniform + 6 testbed rows |
| `pe2se_unfiltered` | the unfiltered paired-end BAM, both mates as single-end reads, single-end filter | 42 uniform `se` rows (ENCODE released unfiltered BAM, by download); 2 pilot realignments (unfiltered BAM on Solar) |
| `pe2se_filtered` | a filtered paired-end BAM, both mates as single-end reads (the EpiATLAS method of C8) | 42 uniform `se` rows (ENCODE released filtered BAM, by download); 7 testbed `se` rows (testbed paired-end nodup tagAlign, on Nibi) |

The `pe2se_filtered` stratum is the gate of the 521 EpiATLAS paired-end measurements (decision A21),
because their `noseq.bam` is already filtered. If C8 has no filtered method, or the stratum fails,
the 521 EpiATLAS `pe2se` views are set aside with this reason, as a PI checkpoint item.

### Reference table: `emulation_refs.tsv`

134 rows: the 83 crop rows (43 crop36, 40 crop50) and the 49 single-end rows (arm `se`) of
`eic_v1_3`, and the 2 pilot realignments. Columns:

- `row`: the `eic_v1_3` measurement id, or `pilot.<experiment>.pe2se`.
- `kind`: `crop36`, `crop50`, `se` (uniform layer: the row is the real single-end view, its parent
  the paired-end base), `se_testbed` (the row is the paired-end testbed run; the real single-end
  view is its parent `testbed.base`), `pe2se_pilot`.
- `real_view_fir`: the `eic_v1_3` `counts.h5` of the real view on Fir (from `counts_path`).
- `real_view_nibi`: where the real view's reads are on Nibi: `<tar>:<member pattern>` in the
  nearline archive, or a path on `/project`.
- `base_reads_nibi`: the reference's base reads (the emulation input of crop and the testbed
  `se` rows; the halves of every row), in the same form. Pilot rows give a `solar:` path.
- `base_reads_state`: `present` (on disk now), `nearline` (in a nearline tar), `missing`,
  `fir_unreachable` (only on Fir, not verified because Fir refuses sessions).
- `path`: the tar files to restore, or the directory that holds the files.

Counts: crop rows 71 `nearline` (uniform), 12 `present` (testbed); `se` rows 31 `nearline`,
11 `fir_unreachable`; `se_testbed` 7 `present`; pilot 2 `present` (on Solar). The 11
`fir_unreachable` rows are DNase-seq experiments whose archived folders hold no base tagAlign
(their real `se` tagAligns are archived).

Built with `python -m epi4d gate refs` from 5 metadata files read on 2026-12-04:
`/project/def-maxwl/mforooz/ONION/tables/eic_v1_3/measurements.tsv` (Nibi);
`grep -H "" index/*.txt` in `/project/def-maxwl/mforooz/ONION/nearline_archive_2026-11-17/` (Nibi);
`ls -l /nearline/def-maxwl/mforooz/scratch_archive_2026-11-17/` (Nibi); a listing
(`<dir> <bytes> <name>`) of `/project/def-maxwl/mforooz/t112_cf/tagaligns/{ta,fastqarms/harvest/*__pe__pe,fastqarms/harvest/*__crop__*}`
(Nibi); and a `find -printf "%s %p"` of the pilot `work/` and `out/` folders of ENCSR011CSR and
ENCSR975GZA (Solar job 497283 on cs-venus-03).

### Path A: Fir reconnects

The gate jobs run on Fir. The real views are the `real_view_fir` files of the t400 store
(`/scratch/mforooz/onion/measurements_ext`). The base reads behind `eic_v1_2` are on Fir disk
(`/scratch/mforooz/rs392/tars`, extracted to `/scratch/mforooz/t400/work`, per
`cruxvault/results/t400/REPORT.md`). Nothing is restored. Not verified: Fir refused sessions on
2026-12-04.

### Path B: restore on Nibi

The foreman restores the gate reads from Nibi `/nearline` on a login node with `tar -x` only
(`/nearline` is not mounted on compute nodes; this is the one allowed login-node data step, and it
is logged). The gate jobs then run on Nibi. Example for one tar:

```
tar -xf /nearline/def-maxwl/mforooz/scratch_archive_2026-11-17/onion-work__000.tar \
  -C /scratch/mforooz/epi4d/gate_restore --wildcards \
  'onion/work/ENCSR000ENI/base/rep*.tagAlign.gz' 'onion/work/ENCSR000ENI/se/rep*.tagAlign.gz' ...
```

The member patterns are the `real_view_nibi` and `base_reads_nibi` values of the `nearline` rows.
The plan expected the EIC_REPRO BAMs here; the reference reads are in the `onion-work` tars
instead, and no EIC_REPRO tar is needed.

| tar | tar bytes | member bytes to extract |
|---|---|---|
| onion-work__000.tar | 220,679,424,000 | 12,693,323,683 |
| onion-work__001.tar | 235,251,210,240 | 17,671,880,538 |
| onion-work__002.tar | 229,141,647,360 | 22,072,878,364 |
| onion-work__003.tar | 217,577,431,040 | 32,262,069,897 |
| onion-work__004.tar | 222,370,478,080 | 27,729,969,952 |
| onion-work__005.tar | 60,807,915,520 | 7,629,784,356 |
| total | 1,185,828,106,240 | 120,059,906,790 |

A tape recall reads each whole tar (1.19 TB), and `/scratch` receives 120.06 GB. The testbed rows
(19) need no restore: their reads are on Nibi `/project`. The pilot rows (2) run on Solar now.
The `pe2se` inputs (ENCODE released unfiltered and filtered BAMs) are downloaded by the gate job,
as in production. For the 11 `fir_unreachable` DNase-seq rows, path B rebuilds the base from our
filter on the ENCODE unfiltered BAM (the DNase-seq base under decision A8). This assumes the uniform
build used the same input (its archived `base/input.json` and `base/rep1.unfiltered.bam` of
ENCSR269SIA suggest so); this is not verified.

### Known caveats, measured by the gate and not corrected

- Testbed `se` rows: the single-end base and the paired-end run are separate 30 M-read subsamples
  (DNase-seq: 50 M), so the emulated and the real view hold different reads at equal depth.
- Pilot rows: the real realignment covers replicate 1 only (`pe2se.tagAlign.gz`), while the pilot
  halves (`out/<experiment>/views/pr1.h5`, `pr2.h5`) split the pooled base. The emulation must use
  replicate 1; the halves of replicate 1 must be made from its own base.
- The 7 testbed experiments failed a testbed check in the EIC entry run (decision D19 of
  `t390_eic_entry`). Their rows are kept as references.

## 4. Cost (separate lines, cluster job-h; 1 job-h = 1 wall hour of a 4-CPU job)

- Reproduction gates: 110 measurements x 3.89 job-h (pilot gate cost per unit) = 427.9 job-h.
  The deep gate MACS2 calls need 64 GB (pilot build jobs at 16 GB ran out of memory).
- Filtered-count gate: 0.653 job-h per replicate checked, for each pipeline version absent from
  the pilot (2 replicates per version: 1.31 job-h per version).
- Emulation gates: 134 rows. Pilot `pe2se` filter pass: 0.84 job-h per replicate (`PILOT.md`
  section 4); a crop filter is a stream over the base tagAlign; the scans cost about 0.014 job-h per
  half. Upper bound at 1 job-h per row: 134 job-h, gate only. Production cost of these gates: 0.
- Path B restore: login-node `tar -x`, 1.19 TB read from tape, no job-h.

## 5. Open state

| item | state |
|---|---|
| reproduction gates (a), (b) | code ready; run with the canary (`build --gates`) |
| filtered-count gate | code ready; runs for each version absent from the pilot |
| emulation gates, all strata | pending Fir or restore; testbed (19 rows) and pilot (2 rows) can run now |
| EpiATLAS `pe2se` (521 views) | waits on the `pe2se_filtered` stratum and the C8 method |
