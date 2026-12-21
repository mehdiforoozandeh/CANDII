# Blind tables against the complete dataset: what a final model would read at blind inference

Written 2026-12-21 by the scoring-chain agent. Read-only check. Nothing was rebuilt and no blind
table, blind evaluation set or freeze file was touched. Compared: the metadata files of the blind
tables (Nibi `/scratch/mforooz/t399/blind/tables/eic_v1_3_blind_t399_cap50M`: `measurements.tsv`,
`covariates.json`, `ext.tsv`) against those of the training tables of the final models (Fir
`/scratch/mforooz/t434_rebuild_v2/tables/eic_v1_7_acc34of34`). Only metadata was copied; no
counts file was read.

## 1. Covariate vocabulary: DIFFERENT, and it changes what the model reads

`tools/minicandi/covariates.py` encodes a categorical covariate as 1 + its index in the
vocabulary of the `covariates.json` **of the tables being read** (`tools/minicandi/dataset.py`
line 495). The blind tables' `covariates.json` is byte-for-byte the `eic_v1_3` file. The new
tables add one value at the front of two vocabularies:

| column | blind tables (`eic_v1_3`) | `eic_v1_7_acc34of34` |
|---|---|---|
| `pipeline` | atac-seq-pipeline, chip-seq-pipeline2, dnase-seq-pipeline, native-redacted-bam | **DNase-seq pipeline**, atac-seq-pipeline, chip-seq-pipeline2, dnase-seq-pipeline, native-redacted-bam |
| `pipeline_version` | bwa-alignment-step-v-1-1, v2.2.2, v2.2.3, v3.0.0 | **3.0.0-alpha.2**, bwa-alignment-step-v-1-1, v2.2.2, v2.2.3, v3.0.0 |

`lab`, `platform`, `antibody` and `donor` are equal. So at blind inference every input row gets a
`pipeline` id and a `pipeline_version` id that are one lower than the ids the model learned. For
example a ChIP-seq row (`chip-seq-pipeline2`) is id 3 in training and id 2 from the blind tables,
and id 2 means `atac-seq-pipeline` to the model. The final configs embed the categorical
covariates (`covariate_injection` film; no `numeric_only` arm), so the model reads these ids.
Nothing in the chain detects this: the run completes and the values are wrong. The requested
output covariates are not affected, because the class-typical output covariates come from
`STATS_TABLES`, which `submit_finalblind.sh` sets to the new tables.

## 2. Input rows of the blind cells: same rows, same metadata, 12 of 44 tracks with other counts

The blind tables hold 12 blind cells (C05, C06, C07, C12, C19, C22, C28, C31, C38, C39, C40, C51).
Their training and validation rows are the model's inputs for a blind target.

| check | result |
|---|---|
| input rows in the blind cells | 367 in both tables, the same 367 measurement ids, 44 tracks in both |
| new accessibility rows in a blind cell | none: no track was added or removed in a blind cell |
| covariate fields of those rows (depth, run type, read length, deduplication, MAPQ, pipeline, version, lab, platform, antibody, donor) | equal on all 367 rows |
| counts file identity (`sha256`) | differs on 91 rows of 12 tracks |
| fragment length (`ext.tsv` `extsize`) | differs on 70 of those rows: median change 10 bp, maximum 30 bp (ruling D260) |

The 12 tracks whose counts differ: seven histone tracks (C12M17, C12M25, C12M26, C31M18, C31M20,
C31M21, C31M22), two controls (C12CTL, C31CTL) and three DNase-seq tracks (C19M02, C28M02,
C40M02). The three DNase-seq tracks have no fragment-length change, so their counts changed for
another reason (the rebuilt accessibility alignments). Of the 44 pooled base views, 9 differ; the
DNase-seq inputs are read through their undeduplicated views, which differ too. The blind tables
point at the old counts files on Nibi, so a blind run would feed the old counts for these 12
tracks. The other 32 tracks are identical by hash.

Outside the blind cells the tables differ more (55 rows only in the new tables, 49 of them
DNase-seq; 59 rows only in the blind tables, 54 of them controls). Those rows are not inputs of a
blind target. They enter only through the blind Average, which `submit_finalblind.sh` builds from
the new tables.

## 3. Processing metadata of the blind experiments themselves

The 552 blind rows exist only in the blind tables (the new tables hold 78 rows marked blind, all
from the separate testbed layer, and all 78 are also in the blind tables). The blind entry reads
each blind experiment's recorded processing from the blind tables and the blind evaluation set.
The dataset rebuild did not touch them.

## 4. Answer

Yes. A model trained on `eic_v1_7_acc34of34` would see inputs at blind inference that differ from
its training distribution, in two ways:

1. **Certain and on every input row:** the `pipeline` and `pipeline_version` ids are shifted by
   one. This is a defect, and it would be silent.
2. **On 12 of 44 input tracks:** counts built with the earlier fragment length (7 histone tracks,
   2 controls) or the earlier accessibility build (3 DNase-seq tracks).

## 5. Recommendation

Do not run the blind entry on the present blind tables. Rebuild the blind tables from
`eic_v1_7_acc34of34`: its `covariates.json`, its rows and counts for the 367 input rows of the
blind cells, and the 552 blind rows unchanged. This needs the 91 changed counts files on Nibi
(Globus from Fir) and a new blind evaluation set and freeze entry, which are the PI's. The smaller
fix, replacing only `covariates.json` in the blind tables, removes item 1 and leaves item 2; it is
also a change to the blind tables and also needs the PI.

`slurm/t434/submit_finalblind.sh` still names the present blind tables. It refuses to run until
the looks are registered, and the PI should not register them before this is decided.
