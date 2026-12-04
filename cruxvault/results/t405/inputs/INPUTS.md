# Epi4D input files, base source, views and download bytes (t405, chunk C6)

Date: 2026-12-04. Code: `tools/epi4d/inputs.py`. Tests: `tests/test_epi4d_inputs.py`.

## Command

```bash
PYTHONPATH=tools python -m epi4d inputs --catalogue configs/epi4d_v1 \
    --cache <scratchpad>/epi4d_api_cache --units <SURVEY>/work/units.tsv
```

`--units` is the survey unit table (sha256 `baad81ab...c8e245`, `configs/epi4d_v1/inputs_pin.tsv`). It maps a
control experiment to the component of an in-scope control. A rerun with `--offline` reads only the cache
and wrote the same tables.

Outputs:

| file | sha256 |
|---|---|
| `configs/epi4d_v1/inputs.tsv` (8,990 rows) | `6262063020eff5b3c2f1900eb8383f4d86a67d3b7aedafd90f9fe0c1df9fe83f` |
| `configs/epi4d_v1/build_spec.tsv` (5,392 rows) | `d97aacc792f73674ffdf94147e0787d4b8215bb262b803e3b13d3ea6733e1d4a` |
| `bytes_summary.tsv`, `unresolved.tsv` | this folder |

## Totals against the stop rule

| source | role | in_scope | files | TB (1e12 bytes) |
|---|---|---|---|---|
| ENCODE | filtered | 1 | 4,132 | 10.467 |
| ENCODE | unfiltered | 1 | 2,827 | 17.156 |
| ENCODE | filtered (controls outside the scope) | 0 | 398 | 1.350 |
| EpiATLAS | noseq | 1 | 1,526 | 1.071 |
| EpiATLAS | noseq (controls outside the scope) | 0 | 107 | 0.087 |
| total | | | 8,990 | 30.131 |

Total download: 30,130,867,705,044 bytes = 30.13 TB. The stop rule is 60 TB (1.5 x 40 TB). The total is below
the stop rule. It is also inside the 30 to 40 TB bound of `PLAN.md` section 1.

The planner's 44.09 TB for ENCODE alone summed every GRCh38 BAM of each experiment over all analyses
(ENCODE3 and ENCODE4 copies). This step takes one analysis per experiment. A spot check agreed where
an experiment has one analysis: ENCSR141UTI filtered 8,350,373,655 bytes (5,015,835,632 + 3,334,538,023) in
both counts.

## Measurements

- 5,421 measurements: 5,392 in `build_spec.tsv`, 29 excluded (`unresolved.tsv`, `in_build_spec` 0).
- Base source: ENCODE `released_filtered` 2,790; ENCODE `our_filter` 1,076; EpiATLAS `noseq_filter` 1,526.
- ENCODE `our_filter` by analysis: ENCODE3 GRCh38 539; DNase-seq v3.0.0-alpha.2 283 and v3.0.0 116;
  ChIP-seq or ATAC-seq versions outside decision A8: v1.10.0 50, v1.5.0 46, "ENCODE4 GRCh38" (no version)
  17, v1.9.0 9, v1.7.1 6, v1.7.0 5, v1.9.2 4, v2.2.0 1.
- 10% sample: 542 drawn over the 5,421; 539 are in `build_spec.tsv` (3 sampled measurements are excluded).
- Views (measurement count): base, depth50, depth25, depth10, crop36, crop50 5,392 each; ctlmix25 and
  ctlmix50 4,097; nodedup 1,041; mapq0 539; pe2se 1,787 (ENCODE 1,265 with `pe2se_source` unfiltered,
  EpiATLAS 522 with `pe2se_source` filtered).
- Run type resolved from the files: of 526 ENCODE `unknown`, 16 resolved to PE and the rest to SE; of 139
  ENCODE `mixed`, 25 resolved to PE.
- Controls: 4,125 ChIP-seq measurements; 4,097 have a `control_unit`, 28 have none. The 1,043 control units
  are 618 in-scope measurements and 425 units outside the scope (318 ENCODE units with 398 filtered BAMs,
  and 107 EpiATLAS units with one `ctl_noseq.bam` each). ENCODE controls came from the sources of the analysis's signal p-value bigwig
  (2,785), else from `possible_controls` (27). 97 ChIP-seq measurements had 2 or more control experiments;
  the code took the in-scope one first, then the one with the most source BAMs. 208 controls were mapped to
  an in-scope control of the same read-set component.
- `depth_reads` is `unknown` for 539 ENCODE measurements (mostly ENCODE3 redacted BAMs with no metric) and
  22 EpiATLAS measurements. `platform` is `unknown` for all EpiATLAS measurements; the IHEC tables have no
  instrument column.
- Aligner: bwa 5,234, bowtie2 158 (ATAC-seq). The value is the pipeline's documented aligner.

## Unresolved and partial measurements

`unresolved.tsv` has 594 rows.

- Excluded (29): 25 have only an ENCODE4 v1.7.0 analysis with redacted filtered BAMs and no unfiltered BAM,
  so `our_filter` has no input; 4 have no ENCODE GRCh38 analysis with a filtered BAM. By assay: H3K27ac 12,
  H3K4me3 5, control 5, CTCF 2, H3K27me3 2, H3K4me1 1, H3K36me3 1, H3K9me3 1.
- Analysis fallback (537, kept): the newest analysis (ENCODE4 v1.7.0 534, v1.7.1 3) is outside decision A8
  and released no unfiltered BAM. The code used the next ENCODE analysis, ENCODE3 GRCh38, with
  `our_filter` on its redacted unfiltered BAM. 561 measurements use redacted BAMs (605 files).
- Control missing (28, kept without ctlmix views): 16 have no control experiment that resolves, and 12 name
  an in-scope control that is itself excluded.

## ENCODE filtered read count for our_filter replicates (decision A38)

`inputs.tsv` has one column beyond the pinned set: `encode_filtered_reads`. It is filled on each unfiltered
row of an ENCODE `our_filter` measurement with ENCODE's filtered read count of the same replicate's released
filtered BAM: the filtered-stage ChIP or ATAC alignment metric `total_reads`, else the samtools flagstat
`total` (the metric types that `results/t399/pilot/encode_filtered_counts.py` reads). It is empty elsewhere.
The gate compares our filtered count with it, with no download of the filtered BAM.

Of 1,326 such rows, 709 have the count. The other 617 are the ENCODE3 GRCh38 fallback replicates; their
redacted filtered BAMs have no flagstat metric in the API answers, so the gate has no ENCODE count for them.

## API cache

Metadata only: ENCODE REST bulk searches (one per assay and object type), the 3 IHEC readme tables,
1,622 EpiATLAS md5 listings and 1,633 HTTP HEAD sizes. 1,648 files, 87 MB.

- Laptop: `<scratchpad>/epi4d_api_cache/`.
- Nibi: `/project/def-maxwl/mforooz/epi4d/survey_inputs/api_cache/`, 1,648 files (copied with
  `rsync -a --no-g --no-p -e 'ssh -o BatchMode=yes'`; `find -type f | wc -l` gave 1648).
- `cache_sha256.tsv` in the cache lists path, bytes and sha256 of every file. Its own sha256 is
  `3804f7bee0451a5ec2aea6a4968b3eb59d2137509520668fa275814ba0a640aa`.

sha256 of the bulk answers:

| path | sha256 |
|---|---|
| encode/bam_atacseq.json | 15e1ae2bb9ba371ac4af707ae564f123a46d47b2fc2fcd1d93ce57ac7a76dbc8 |
| encode/bam_chipseq.json | 56c804e9a3525a67286910db6f57a90f9c59fb12534ce192d6f9ede633708f33 |
| encode/bam_dnaseseq.json | fb73fe4bf2af673aa3df98f0af82dbaa88acb58ffd9e65bfaac7783a00f6d089 |
| encode/bam_mintchipseq.json | 91b11fcc10c7b83d4a2862c163ce95f76a1ac84c9c23c4bd89234ac132d1a55a |
| encode/bigwig_pval_chipseq.json | d98c3773985a7e1a878310b838bf636969d8b7d1b7d18515d3a4766a683df301 |
| encode/bigwig_pval_mintchipseq.json | 025a041749c4da9ce27fb461253ddcc0a02204e0c4becf32d545a48adae1fa74 |
| encode/experiments_atacseq.json | 8a44e0ae32a95dbb17d4886a54355698b96b96c35ac7f46c8abcc6481356fc69 |
| encode/experiments_chipseq.json | fbddb6adc77d158d3c9a4dc35b3e9577f9889382329c66b15bb90d1acf287090 |
| encode/experiments_dnaseseq.json | c44118489893933ea4ff5f92590929b4e6b2e0acfd727cdeabf4e5e0dc1bdddf |
| encode/experiments_mintchipseq.json | 37de50750bf79c0a2d675ad2d3578f685f5cbc6013fab7495c7a918409ca805b |
| encode/fastq_atacseq.json | b407d5aac85ace090b3b94d43c1fbfaeb40fdcdd69f264e7ee0dab68f22b7a4b |
| encode/fastq_chipseq.json | 17504de11fa31c8f36d0c46e7a364e6a87aaa917da649d518956a022d83d2b62 |
| encode/fastq_dnaseseq.json | 7d840c705aeb3f4a91e14ad8c778b02b2586617ad648f68b361b0bb673cf5230 |
| encode/fastq_mintchipseq.json | f51d70789696242cc361934b1613a9c2427558edbb6ab9d50202c9f7bc65efc7 |
| encode/qc_atac_filtered.json | e1fbf7c09fd29e722507d2628f7a0a2b943fbd7f229297e5eba97ef9d3d1d555 |
| encode/qc_chip_filtered.json | b52482f31d8d6c523183bd362217df50330870be378682f8a2dff39c77601be2 |
| encode/qc_flagstat_chipseq.json | 63be27e3f7699021d465b380683eea3759578aa652877a40c8d7ff8507aa89e9 |
| encode/qc_flagstat_dnaseseq.json | b2878a0801bfd77038676592bce7858482e12052649258b2b9d2c4f137d13a9f |
| ihec/heads.tsv | 8b6272e2a041b27db463c147ebaf40064e592a9fd0365eaf4ddafc07488fdb79 |
| ihec/readme/EpiATLAS_chipseq_data_control_matching.tsv | 2a1a911b8167bed905bd47642e67c1e251aa35b4f185b22a987ca50c1ee9ad3d |
| ihec/readme/EpiATLAS_chipseq_qc_summary.csv | 62b5d6b9d999d08525357b12d3fefde0bc1bbef1973708294430611cf125c9bb |
| ihec/readme/EpiATLAS_experiment_metadata.csv | b702452832c5c0ceb116238178f2edb21a9781300a3ab506bd25842dfa685695 |

The ATAC-seq and Mint-ChIP-seq flagstat searches returned HTTP 404 (no hits); the cache records them as
`.404` files.

## Choices made in this step (for the decisions log)

1. Analysis fallback: when the newest analysis needs `our_filter` but released no unfiltered BAM, use the
   next-ranked ENCODE analysis that has one. Options: fallback; exclude the 562 measurements; take the
   v1.7.0 released filtered BAM before a canary replicate verifies v1.7.0. Reason: rule 1 stays exact and
   the measurements stay in. 537 measurements depend on it.
2. `Lab custom` analyses are not used; only analyses titled ENCODE (uniform pipeline).
3. `redacted alignments` and `redacted unfiltered alignments` count as filtered and unfiltered BAMs when no
   plain one exists in the analysis.
4. Rounding in the 10% sample is half up (`int(0.1 n + 0.5)`). The top-up adds the smallest seeds; a
   trim would remove the largest seeds. Here the 71 strata gave 542 directly, so neither ran.
5. One `control_unit` per ChIP-seq measurement: an in-scope control first, then the control with the
   most source BAMs, then the accession.
6. EpiATLAS control file: the `ctl_noseq.bam` in the Input directory of the EpiRR named by
   `EpiATLAS_chipseq_data_control_matching.tsv` (else the measurement's own EpiRR), matched by the uuid of
   a ChIP-seq experiment that names the control.
7. `depth_reads`: ENCODE, the sum over replicates of the filtered-stage ChIP or ATAC alignment metric
   `total_reads`, else samtools flagstat `total`; EpiATLAS, `nodup_flagstat_qc:total` (controls:
   `ctl_nodup_flagstat_qc:total`).
8. A measurement with a missing unfiltered BAM that is not `our_filter` keeps its other views and loses
   pe2se, nodedup and mapq0 (0 cases in this run).
