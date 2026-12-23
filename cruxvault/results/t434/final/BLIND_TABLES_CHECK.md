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

## 6. Prepared, not run: new blind tables in one command (2026-12-21)

The rebuild is the PI's decision. Nothing was built on a cluster.

| item | value |
|---|---|
| command, dry run | `bash slurm/t434/build_blind_tables_v17.sh` (ran 2026-12-21; the check passed on a temporary copy) |
| command, real | `PI_APPROVED=1 bash slurm/t434/build_blind_tables_v17.sh run`, repeated until it prints `done` |
| tool | `tools/t434/blind_tables_v17.py` (`build`, `check`, `files`, `evalset`); tests in `tests/test_t434_blind_tables_v17.py` |
| new tables | Nibi `/scratch/mforooz/t399/blind/tables/eic_v1_7_acc34of34_blind_t434_cap50M` |
| new evaluation set | Nibi `/scratch/mforooz/t399/blind/eval_tv_cap50M_v17/evalset_blind.json` |
| never written | the old tables `eic_v1_3_blind_t399_cap50M`, the old folder `eval_tv_cap50M` (evaluation set, freeze file, pass ledger). The tool refuses an existing output path. |
| cost | no SLURM job and 0 CPU-h; one Globus transfer of 91 counts files, 3,533,372,378 bytes (measured on Fir), from Fir `/scratch/mforooz/onion/measurements_ext_v2` to the same path on Nibi |

Content of the new tables. The training and validation rows come verbatim from
`eic_v1_7_acc34of34` (2,738 rows). The 552 blind rows come verbatim from the old tables, the 51
capped targets included. `covariates.json` is the training tables' file. 59 non-blind rows of the
old tables are absent from `eic_v1_7_acc34of34` and are dropped; none is an input row of a blind
cell.

Dry-run result of the row-by-row check: 12 blind cells; 367 input rows in the old tables and the
same 367 in the new tables; 0 rows with another covariate field; 91 rows (12 tracks) with other
counts; 552 of 552 blind rows byte-equal; vocabulary equal to the training vocabulary.

## 7. The evaluation set and the freeze text: both need a new version

1. **Evaluation set: yes.** The evaluation set file stores the hash of its tables, and
   `tools/minicandi/predict.py` refuses tables whose hash differs. The new file keeps the regions,
   the 51 targets and the pairs; only `tables`, `tables_dir` and `tables_sha256` change. The tool
   refuses unless every measurement the evaluation set names has equal columns 1 to 39 in the new
   tables. The sha256 of the file changes, so every place that pins it changes too.
2. **Freeze file: yes, a new file.** The freeze file sits beside the evaluation set and names the
   evaluation set and its tables hash. The new folder has none; the PI writes it. The old freeze
   file stays as the record of the earlier passes.
3. **Blind pass ledger.** `BLIND_PASSES.tsv` also sits beside the evaluation set, so the new
   folder starts with an empty one. The registration must state that the 32 looks spent so far
   stay counted (the look count is in the pre-registration, which does not move).
4. **Unchanged.** The truth tracks, the scored regions, the measures, the class-average control
   and the ridge (both built on Fir from training rows of `eic_v1_7_acc34of34`).

The registration text must then say: (a) the blind tables are
`eic_v1_7_acc34of34_blind_t434_cap50M`, with the tables hash that `build_info.json` records;
(b) the evaluation set is the retargeted copy, with its new sha256, and holds the same 51 targets
and regions as the one the earlier entries used; (c) the reason, in one sentence: the earlier
tables encoded the two pipeline covariates with a vocabulary one position off the training one,
and 91 input rows carried counts built before the fragment-length ruling; (d) earlier blind
entries were predicted on the old tables and are not re-predicted, so a comparison with them
mixes the model change with this input change. After the build, the blind chain reads the new
paths through `TABLES_BLIND`, `EVALSET` and `FREEZE` in the environment of
`slurm/t434/submit_finalblind.sh` (the defaults still name the old paths).

## 8. Guard against a silent vocabulary shift (in code since 2026-12-21)

`tools/minicandi/covariates.py check_vocab` raises when the categorical vocabulary of the tables
being read differs from the run's training vocabulary. `predict.py` calls it whenever the tables
are not the training tables, and refuses. The training vocabulary comes from `run.json`
(`covariate_vocab`, written by `train.py` for runs started after this commit), else from
`covariates_train.json` in the run folder, else from `covariates.json` of the tables that
`run.json` names. The six final models are older than the commit and are checked by the third
route: the blind chain already copies the training tables' `covariates.json` to the same path on
Nibi. Tests: `tests/test_minicandi_vocab_guard.py`.

Kits. The running trainings and the queued validation-board and board-4 jobs keep their kits
unchanged. Those jobs read the training tables themselves (confirmed on Fir: the evaluation set
`f2b197f2...` records tables hash `00b1d61e...`, which equals the hash of
`eic_v1_7_acc34of34` computed today and the hash in the runs' `run.json`), so they have no shift
and need no guard. The blind kit `T434FINALB` does not exist yet; `push_kit.sh` will build it
from the repo, so it will carry the guard. With the old blind tables the blind chain now stops at
the first prediction with the guard's message.

## 9. Built 2026-12-22, after the PI's approval

| item | result |
|---|---|
| new tables | Nibi `/scratch/mforooz/t399/blind/tables/eic_v1_7_acc34of34_blind_t434_cap50M`, tables hash `65c3dc36cbc2e931226f5b2dc304f84028a26f2c106dd51ee871a3dbc673992e` |
| row check | passed: 367 input rows, 0 covariate changes, 91 with other counts, 552 blind rows byte-equal (`blind_tables/check.json`) |
| counts files | Globus task `06db49f0-...` moved the 91 files with other counts. The files check then failed on 3 rows. Cause: 3 pooled DNase-seq rows (ENCSR083STA, ENCSR620QNS, ENCSR620WAR; tracks C28M02, C19M02, C40M02) have byte-equal counts but a new path, and the first batch listed only rows with another sha256. Globus task `5e683c78-...` moved the 3 files from Fir; their sha256 on Nibi equal the tables' values. The script now moves every path the files check reports. The check passed: 50 of 50 (`blind_tables/files.json`). |
| new evaluation set | `eval_tv_cap50M_v17/evalset_blind.json`, sha256 `d7dc4355053d6a490c9b92798ba5f43e7bab6d62c8174f3afa8ac6add9d2f359` |
| evaluation set check | First version of the check refused: 9 of 926 named rows differ in columns 1 to 39. All 9 are in cell C25 (not a blind cell) and are named by validation entries only (one input row of C25M22; C25M21 and 7 of its correction-pair rows), whose run type, depth and fragment length the complete dataset corrected. The check now requires equality for every row that an entry of the blind split names, presence for all rows, and lists the other differences in `retarget_diff.tsv` beside the file. |
| new freeze file | `eval_tv_cap50M_v17/FREEZE.md`: a header that names the tables, the evaluation set, the reason and the checks, and NO run. The blind gate stays closed until the PI appends the runs. |
| old files | sha256 of the old evaluation set (`4bdbb936...`) and the old freeze file (`bc1d9c8c...`) read after the build: unchanged |
| blind chain | `slurm/t434/submit_finalblind.sh` exports the three new paths. `submit_blind.sh` defaults still name the old paths, for the earlier entries. |
