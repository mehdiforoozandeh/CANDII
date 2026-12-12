# Decisions

## 2026-12-01 -- branch consolidation (integrate/2026-12-01)

Survey base: origin/main at 023595f8. 10 leaves ahead of main.

| leaf | verdict | reason |
|---|---|---|
| implementation/t390-eic-blind-scoring | hold | Commit today; dirty worktree (.claude/worktrees/eic-entry); open PR 70. |
| exp/start-vs-count-dedup | hold | Commits 2026-11-30; dirty worktree (.claude/worktrees/startcount); open PR 68. |
| implementation/t392-read-start-minicandi | hold | Dirty worktree (.claude/worktrees/readstart) with untracked run outputs; rescue those before the branch goes. |
| origin/implementation/t148-runall-pilot | drop | real = 0: main has every patch (PR 56). |
| claude/cool-almeida-494c2a | drop | Rescued t57 task file; main holds t57 under a later slug. |
| claude/vibrant-curie-c0e381 | drop | Rescued AGENTS.md and RECIPE.md rewrite; main deleted RECIPE.md (75b91adb) and rewrote AGENTS.md since. |
| docs/t3-golden-gate-cmd | cherry-pick (CLAUDE.md fix only, adapted) | Main's CLAUDE.md still says `python tools/golden.py` with no subcommand, which golden.py rejects (it needs save/check). The original adds 4 lines; CLAUDE.md is at its 120-line cap, so the fix is rewritten in 2 lines. The task file and TASKHUB lines are dropped: main's t3 is a different task. |
| worktree-agent-a78d490e6e79b8e04 | drop | t83 plan draft; main has the later re-scoped version (8cfd95bb). |
| implementation/t28-store-eval-units | drop | Shipped as PR 16 (ce212d05); candi.eval later removed by t30. |
| implementation/t23-train-from-store | drop | Main's train.py already has `--store` (t23). |

## 2026-12-02 -- t400, EIC recount under the ENCODE counting convention

| choice | options | reason |
|---|---|---|
| Bin value = MACS2 treat_pileup (no `--SPMR`) sampled at the bin-centre base 25 i + 12 | bin-centre sample; mean over the bin | An integer, so the NB/Poisson likelihoods stay on integer counts and the uint32 store layout of `eic_v1_2` is kept; the gate against MACS2 is then exact equality. The bin mean is reported beside it in the gate (nMSE). Also logged in `cruxvault/results/t400/REPORT.md` for the spec owner to copy into the spec. |
| Build on Fir, not Nibi | Fir; Nibi | The six `onion-work` tars behind `eic_v1_2` sit on Fir disk (`/scratch/mforooz/rs392/tars`, 1.19 TB, used by the t392 read-start build); on Nibi they exist only on `/nearline`, which compute nodes do not mount. The measurement dirs and tables are on both. The brief said Nibi to keep heavy compute off the laptop; Fir meets that. |
| fraglen per measurement: own pipeline xcor (`rep<i>.xcor.qc` of the run arm; pooled = rounded replicate mean, chip.wdl), derived views inherit their library's base-run value | own xcor per view by rerunning spp; inherit | Depth, MAPQ, dedup and antibody-proxy views were never pipeline runs, so they have no xcor; rerunning spp per view would add estimator noise to a one-knob counterfactual. Pipeline-run arms (`crop36`, `crop50`, `se`) use their own xcor. |
| Control extension = rounded mean fraglen of the ChIP experiments that name the control | treatment-specific control tracks; fixed median; mean of users | A control is one CANDI track but serves several treatments with different `--extsize`; one track needs one extension. The read-start store keeps the strand-specific starts, so a treatment-specific control can be re-derived. |
| ATAC: no second Tn5 shift | shift again; trust tagAlign | The onion ATAC tagAligns already carry the pipeline's Tn5 shift (`align_views.TN5_AWK`). |
| Gate MACS2: Alliance wheel MACS2 2.2.9.1 on Fir (job venv only), plus the pipeline image's MACS2 2.2.4 on Nibi for testbed tracks | image only; wheel only | The pipeline image is only on Nibi; the wheel needs no copy. The pileup code is the same in 2.2.x; the Nibi 2.2.4 runs check that. No repo dependency added. |

## 2026-12-02 -- t399 (h99), miniCANDI with an Average-anchored NB mean on extension counts

| choice | options | reason |
|---|---|---|
| Anchor form: log link, mu = s x anchor x exp(eta), anchor = Average x 2^24/1e6 + 0.1 l_a | Pearson add-back centred on the Average, mu = m + eta sqrt(m + m^2/r) with m = s x Average | The log link is the standard GLM offset: the slope on the Average is 1 by construction when eta does not track the Average, mu stays positive with no floor function, and at the zero-initialised head mu equals the anchor exactly. The Pearson form is linear in eta, needs the pos() floor, and is stuck where m is 0. |
| Average units: the file's rate (counts x 1e6 / depth_reads, the leave-one-cell-out mean of training base views) built on eic_v1_3, times depth_reads / 1e6 of the target | add a counts-per-read correction (1 + fraglen/25) per target | Under extension counts a read covers extsize/25 bin centres whatever its length (t400: 5.98-7.15 per read by class), so the per-read Average is already in the target's count units up to the target's own fraglen; the per-target residual is left to eta (track bias and C'). The read-length gap that caused the 1.6x blind deficit was an overlap-count effect. |
| Average file: reuse t401's `/scratch/mforooz/onion/aux/eic_v1_3_average.h5` | build a new one | t401 built it from the reference ids under a bit-exact gate; both arms then see the same Average. |
| Floor 0.1 l_a added to every anchor | no floor; larger floor | A bin whose Average is 0 must still be able to rise through exp(eta); 0.1 of the flat rate leaves the slope on the upper half of the Average at 1. |
| Fallback: a (window, track) with an all-zero Average, or dropped, uses the flat rate l_a, and the network's Average input is the same baseline | zero the input and keep a flag channel | The input always states the baseline the head decodes around, and no module is added: the anchored model has the same parameters and width as t401's (test). |
| avg_dropout 0.3 per (window, track) | 0.2 (cause report); per window for all tracks | PI's suggested value. Per track gives each target the same 30 % rate while other tracks of the window keep theirs. |
| Requires count_transform pearson and average_input; refuses read_start and sub-bin resolution | support every transform | The fallback and floor are the pearson l_a; the recipe is pearson. |
| Code base: main (this branch) for training, kit T399 = this branch | RCP9 + patch | Main differs from RCP9 in tools/minicandi only by the read-start arm (`rungs/unet.py`, `train.py`), which is off in this config, so the comparison with t401 (RCP9) changes only the flag. |
| Config at `tools/minicandi/configs/t399/`, not `configs/recipe/` | configs/recipe/t399 | `tests/test_minicandi_recipe_arms.py` allows only generated files under configs/recipe. |
| Count-to-p for extension counts: `signal_track(counting="extended")`, count = MACS2 treat_pileup at scale 1, no box spread; ChIP d = the treatment's store extsize, control pileup = control count x d / control extsize; ATAC/DNase d = 150; hotspot2 density = count x 1e6 / depth | keep `box_d` with scale d/(rl+25); fix in `src/candi/store/pval_from_counts.py` | The t400 report lists exactly these overlap assumptions. The bin value is already the pipeline's pileup at the treatment's own extension, so any rescale or box would count the extension twice. The MACS2 control is extended by the treatment's d; the store control was extended by its own (mean) extsize, so the ratio rescales its mean level. The symmetric d-window residual (t400 item 2) is left; it affects only the d term of lambda. The t400 report assigns the converter fix to task t402; this is the minimal switch the t399 scoring needs, default off. |
| Scorer: the t390 branch's `score_entry.py` unchanged, wrapped by `tools/t399/score_ext.py` (only `convert` replaced) | edit score_entry.py on this branch | score_entry.py lives on the open t390 branch (PR 70) with its ATAC route; editing a copy here would fork it. The wrapper keeps the overlap boards reproducible and adds two covariate columns (extsize, control_extsize). |
| Blind tables: a partial version `eic_v1_3_blind_t399` on Nibi (eic_v1_2_blind rows; eic_v1_3 rows point at copies of the Fir store; 65 blind rows built on Nibi from the Nibi tagAligns; the rest point at a NOT_BUILT path) | build all 554 blind rows; build on Fir | Only the 51 targets (observed totals, floor), their 11 controls (conversion) and 3 inputs not in eic_v1_2 are read. The blind tagAligns and the boards are on Nibi. Two of the 3 inputs (DNase-seq ENCSR083STA, ENCSR620QNS) had their tagAligns archived; 8 files restored from Nibi nearline tars onion-work__001/003. |
| Blind Average: t401's eic_v1_3_average.h5 (eic_v1_2 training ids), not a rebuild over the blind tables | rebuild over eic_v1_2_blind's training rows, as the overlap blind pass did | It is the file both models trained with; a rebuild would need the extension counts of 66 more training rows. Both models read the same file, so the comparison holds. |
| Extension-count validation floor: the scale error on 8 tracks (nMSE 1.6-15.4, gwcorr 0.63-0.98) is not a conversion bug; keep the conversion as is, report the floor with these tracks named | change depth_reads, extsize, lambda floor, or read-length/fraglen source; drop the 8 tracks | Probe `cruxvault/results/t399/floor_scale/` (2026-12-02): on chr21 the extended conversion of the observed extension counts matches our own pipeline's MACS2 signal.h5 (nMSE vs it 0.004-0.33), and that signal.h5 has the same error against the 2019 truth (C31M25 8.84 vs 8.61, C20M22 4.75 vs 4.77). The overlap-count floor (Fir 8034974) shows it too (C31M25 8.51, C20M22 4.36, C25M21 13.79). Float16 storage changes nothing. So the gap sits in our reprocessing versus the 2019 processing, upstream of count-to-p. C25M21 has its own cause: treatment ENCSR806XIU has about 3x the read density on chr1-chr10 (ext mean chr1 6.3, chr11 1.97, chr21 2.0) while its control is even, so chr1-10 give nMSE 13-30 and chr11-X 0.25-0.53; it looks like a store-row defect (an extra replicate on chr1-10 only), not checked further. |
| Fir /scratch at its file quota (997K of 1,000K, 2026-12-02): cancel the 8 PENDING predict shards and the metrics job of seed 0 (8034291-8034299) and submit them again (`slurm/t399/repoint_pred_store.sh`) with the store on /project (`ONION/pred_store_t399/...`, 735K files free) and TMPDIR unset; training 8034290 untouched. A first resubmission (8059234-8059243) still carried TMPDIR=/scratch/mforooz/tmp from ~/.bashrc through --export=ALL, so it was cancelled too; the live chain is 8059765-8059774 | leave them (they fail at the first file); delete scratch files (forbidden) | t401's seed 2 shard 7968927 failed in 19 s with "Disk quota exceeded: /scratch/mforooz/tmp/pip-uninstall-...", so both the store and pip's temp dir must leave scratch. Same scripts and arguments otherwise, so the p256 numbers stay comparable with t401. |
| Blind Average (revises the row "Blind Average: t401's eic_v1_3_average.h5"): eic_v1_3_average.h5 with its DNase-seq group rebuilt over 25 of its 34 cells (`tools/t399/blind_average.py`: `track` on Fir, `assemble` on Nibi); the other 35 groups unchanged | (a) the file as is; (b) swap the 9 single-end views for their paired-end base views; (c) rebuild every group over the blind tables, as t390 did | (a) fails `OnionDataset.average`'s role check on the blind tables (Nibi check 2026-12-02: DNase-seq sums 9 single-end views, ENCSR000ENI/EQB/FEK, 083STA, 184LMY, 237WJY, 620QNS, 620WAR, 731QLJ, whose paired-end base views are the blind tables' training views; all 35 other groups pass). (b) needs extension counts of 6 more paired-end views, whose tagAligns are on nearline. (c) needs the extension counts of every training row on Nibi. Dropping the 9 cells changes only the DNase-seq Average, by 9 of 34 cells, and is the same file for both models. Cost: one 4-CPU Fir job, and a ~1 GB Fir-to-Nibi copy of the rebuilt group. |
| Blind passes (2026-12-03): both models from `runs_t399_blind/<model>_blindavg` (checkpoint config average_h5 -> eic_v1_3_blind_t399_average.h5, weights tensor-equal, `tools/t399/blind_run_dir.py`), kit T399 for both, t390's array form (12 cells, 8 CPUs, 48000M, same fraglen table) with --time 20:00:00 and --exclude=c485; Nibi arrays 29353445 (anchor) and 29353446 (t401 seed 0) | t390's 14 h; RCP9 kit for the t401 model | t390's cells took 3-11 h and cell 19 timed out at 14 h on c485. The T399 kit with avg_anchor off is bit-identical to main (golden 0 ULP), so one kit serves both models. Leave-one-cell-out Average checked on all 12 blind cells before submission. |
| p256 validation metrics: rerun the seed-0 metrics job in the same (legacy, single-job) form with --time 24:00:00 (Fir 8247669) | the two-phase form (ONION_SCORE_PHASE=metrics, reads the prediction store, 1.5 h for the recipe runs) | The first metrics job (8059774) timed out at 6 h, as t401's seed 0 and 1 metrics did (7968914, 7968924): submit_train.sh copied t401's chain, which sets no ONION_SCORE_PHASE, so score.py predicts again inside the job. The two-phase form needs ONION_REFS_FROM, a baselines dir, and eval/eic_v1_3 has none; building one is t401's call. The legacy form is the same scorer, so the numbers compare with whatever form t401 uses. Cost: at most 16 CPUs x 24 h. |
| pytest gate | | Reruns with TMPDIR off scratch (Fir 8127725 T399, 8127726 main, logs /project/def-maxwl/mforooz/ONION/aux_t399/pytest/): 40 failed on both, the same 40 tests; T399 7307 passed, main 7298. No failure is new. The first pair (8032512/8032513) was void: 960-971 setup errors from the scratch file quota. |
| Validation genome-wide predictions (coordinator approval inside the PI's, 2026-12-03): both seed-0 models on Fir with `slurm/minicandi/predict.sh` (split val, tables eic_v1_3, evalset eval/eic_v1_3, 25 cells %12, 8 CPUs, 32000M, 20 h, kit T399, fraglen table e2/eic_v1_fraglen.tsv as t370's eic_val.sh); arrays 8248365 (anchor) and 8248374 (t401 seed 0); out /scratch/mforooz/t399/val_pred/<model>_seed0 | `slurm/onion_eval/eic_val.sh` | eic_val.sh hard-codes tables eic_v1_2; the models read extension counts (eic_v1_3). Same predict.py call otherwise. Started while the blind passes run on Nibi, so the two do not compete. Scored on the validation board with `run_score.sh submit` (extended conversion). |
| p256 metrics, two-step form (coordinator, 2026-12-04): Fir 8481564 (`slurm/t399/metrics_two_phase.sh`), afterok on the eic_v1_3 baselines jobs 8481338-8481341, ONION_SCORE_PHASE=metrics with the /project store and REFS_FROM eval/eic_v1_3/baselines, no ONION_SCORE_SAME_VIEW, 16 CPUs, 128000M, 6 h, out seed0/p256_sv_2phase; 8247669 left running and its result kept if it finishes first | wait for 8247669 | The single-step form runs on 1 core and the t401 24 h jobs reach the same point as the 6 h ones. The store has no same-view requests (1574, not the recipe's 1674), so SAME_VIEW stays unset, as for t401's two-step jobs 8481343-8481345. 128000M because the eic_v1_2 metrics job 5402501 peaked at 62.5 GB of 64 GB. |
| Prediction-store parity with t401 (2026-12-04): accept the anchored seed-0 store as matching | rebuild the store | The store holds 1574 requests and no same-view requests. Its requests_sha256 (873a8a8c9c43) and evalset_sha256 (4ece1ab354f2) prefixes equal t401's, so the two-step metrics read the same requests for both models. |
| Two-step metrics after the baselines timeout (2026-12-04): do not resubmit 8481564 until new eic_v1_3 baselines ids exist; reported to the coordinator | resubmit now without the dependency; resubmit the baselines myself | The baselines jobs 8481338-8481341 ended TIMEOUT at 4 h, so 8481564 and t401's 8481343-8481345 were cancelled (afterok never satisfied). The baselines belong to t401's session. The legacy rerun 8247669 also timed out at 24 h. |
| Validation board scoring (2026-12-04): `run_score.sh submit` with BOARD=validation on the 43 predicted tracks for each seed-0 model, TMPDIR unset; collect jobs 8493627 (anchored) and 8493671 (t401 seed 0); out /scratch/mforooz/t399/entry/val_<model>_seed0 | wait for C34M02 and C50M02 predictions | Neither model has a prediction for these two DNase single-end rows. Both models lack them, so the comparison stays fair; the organizers' rule counts them as worst. |
| Two-step metrics resubmitted (coordinator, 2026-12-04): Fir 8493838, afterok on the new eic_v1_3 baselines jobs 8493749-8493752 (8 h); the jobs.tsv line of 8481564 was renamed with the prefix `cancelled_` so the script's never-resubmit guard admits the new id | keep waiting | The coordinator resubmitted the baselines and found the old ones stalled during a Fir outage. Same script and settings as 8481564. t401's two-step jobs are 8493753-8493755, submitted by the coordinator. |
| Capped blind rerun, t401 seed 0 (coordinator, PI-approved 2026-12-04): the model sees the cap only through C' of each blind target. New tables `eic_v1_3_blind_t399_cap50M` (`tools/t399/cap_tables.py`): for the 51 target rows, depth_reads = 50000000 (as the t404 floor's cov_cap51.tsv, checked equal to each cap provenance's lines_kept_total), depth_fragments scaled by the row's own ratio, counts_path and sha256 of the t404 capped counts.h5. No other cell changes (checked). Eval set copied with the new tables_sha256 into `eval_tv_cap50M/` | rebuild the input tracks; cap the controls; use the uncapped depth | predict.py hides the target's own counts, and no blind target is an input of another (0 of 89 checked), so the input reads are already identical to the floor's. The t404 recipe leaves the control uncapped. covariates.meta reads only depth_reads for log2 depth. |
| Capped blind prediction pass (2026-12-04): Nibi array 29501961, the same sbatch form as 29353446 (12 cells %12, 8 CPUs, 48000M, 20 h, --exclude=c485, kit T399, the same fraglen table), run dir runs_t399_blind/t401_seed0_blindavg (ckpt sha256 ca347cf3… checked), eval set eval_tv_cap50M with its own FREEZE.md naming only this run; out /scratch/mforooz/t399/blind/pred/t401_seed0_cap50M. Scoring will follow with `run_score.sh submit` on t404's cov_cap51.tsv (depth_reads 50000000, capped observed counts, full control), then board_stats.py, as the blind_floor and t404 scoring | rescale the old predictions by 50 M / old depth | The model is nonlinear in C', so only a pass at the capped C' measures it. The conversion must use the same depth and control as the capped floor so the two compare. |
| Capped blind scoring (2026-12-07): array 29501961 checked once (12 of 12 COMPLETED, 51 counts, signal and lambda files, no parts left, ledger row `predicted`); `run_score.sh submit` (TIME 6:00:00, as the uncapped t401 scoring) on t404's cov_cap51.tsv, 51 track jobs 29701973 to 29702107 (ids in its JOBS.txt), collect 29702108, board_stats.py 29702109 (afterany); out /scratch/mforooz/t399/entry/blind_t401_seed0_cap50M | | Same scorer copy and sizes as the uncapped t401 blind scoring (29437749-29437801, 29443800). |
| Capped blind result (2026-12-07): pulled SUMMARY, boards, board_stats, nmse, covariates and JOBS into cruxvault/results/t399/blind_t401_seed0_cap50M/; compare.tsv adds the uncapped t401 rows and the t404 capped floor rows (from origin/data-acquisition/t404-blind-reprocessing, results/t404/blind_cap, renamed t404_floor_cap50M), all by `tools/t399/summarize_boards.py` | | One table for the three-way comparison the coordinator asked for. |

## 2026-12-02 -- ENCSR806XIU density check (data-acquisition/t400-encsr806xiu-density)

| choice | options | reason |
|---|---|---|
| Evidence folder `cruxvault/results/t400_encsr806xiu/` | reuse `results/t400/`; new folder | The id t400 was issued twice (ENCODE counts, and this check). `results/t400/` is frozen evidence of the other task. |
| Task file copied from implementation/t390-eic-blind-scoring | new crux task; copy | The task already existed on that branch; a second task would add a third t400. |
| No store row rebuilt or deleted | rebuild now; report only | The brief needs the PI's yes for any rebuild or delete. |

## 2026-12-02 -- ENCSR806XIU fix (data-acquisition/t403-encsr806xiu-fix, crux t403)

| choice | options | reason |
|---|---|---|
| Task id t403 | t399 (engine's next id on main); t403 | t399-t402 are already used on other branches. |
| A truncated mate turns its replicate single-end from the complete mate (code rule in fastq_uniform) | hand-assemble rows from the old se run; code rule and rerun | The se run kept no BAMs, so mapq0 and nodedup cannot be rebuilt from it, and arms from mixed sources break the shared read-level split. A code rule also fixes any future case. |
| Rerun build-list rows 46 (base), 95 (crop36), 96 (crop50) on Nibi into /scratch/mforooz/t403/rebuild | Fir; Nibi | Fir /scratch is at 997K/1000K files. Caper and the images live on Nibi. |
| Row 94 (se) not rerun; the existing pooled.uniform.se row stays | rerun; keep | It reads only the complete read 1, and the PI said to keep it. Under the new rule se would be NOT_APPLICABLE for this experiment, because base and se now hold the same rep1 reads. |
| Guard threshold 0.25 of the autosomal median density, judged on chr1-22 and chrX, chrY never judged | other thresholds | One X in a male sample gives about 0.5; a cut chromosome gives about 0. Calibrated against the store scan. |
| Control halves of ENCSR720GSE restored from nearline tar onion-work__003 (disk-resident) | Fir copy; tape restore | Data stays on Nibi; the tar is not released, so no tape recall. |
| Store scan on the Nibi overlap store only (3,400 rows) | also Fir stores | Nibi holds every Fir row plus 560; the extension and read-start stores are counted from the same reads and gated against it. |
| Rebuilt rows go to sibling store roots; new tables eic_v1_2_1 and eic_v1_3_1; old stores and tables frozen; interim drop stays for the old tables | (a) sibling roots + new tables; (b) overwrite in place | Main session answered "a" 2026-12-02: no running job's data changes and no run loses its scores. An overwrite would be the PI's call. |

## 2026-12-03 -- t403: recover from the chrom_sizes.json bug
- Choice: fix `read_sizes` to read the store's nested `chrom_sizes` key, and let `fastq_uniform.run` resume after a verified Caper harvest (HARVEST.tsv sizes match) instead of rerunning Caper. Options: rerun from scratch (about 2 h of Caper per row, 3 rows); resume. Reason: the three builds (Nibi 29344852) died in the guard after the harvest, so the outputs were complete.
- Cancelled my own signal pass 29344853: it was rerunning Caper for row 46 and would have hit the same bug.
- Restore of the ENCSR720GSE control files moved from a batch job to the Nibi login node: `/nearline` is not mounted on compute nodes (job 29344843 failed on it). gzip -t passed on all four tagAligns.
- Resubmitted with kit T403c (874b9655): scan 29376163, rows 95-96 29376164, row 46 29376215.

## 2026-12-03 -- t403: scan result and the cut score
- Scan of 3,400 Nibi overlap rows (jobs 29376163): 7 failed the 0.25 floor (ENCSR806XIU br1; six ENCSR539TKY pooled arms, chr14 0.17-0.21). The floor passed the eight defective pooled ENCSR806XIU rows (worst 0.46) and three ENCSR539TKY arms.
- ENCSR539TKY (H3K4me3, cell C25, track C25M22, in_eic = train) is a second coordinate-ordered cut: counts are full on chr1-chr3, stop near chr4:90 Mb, and are near zero after (chr5 sum 1,627; chr1 21.8 M). Its provenance says truncated_source = false: both ENCODE mates are complete gzip files of 9,633,957 records. No fix was made; a fix of a training row is the PI's call.
- Choice: add a genome-order cut score (median ratio before a split over the median after, at least 3 autosomes per side), fail at 2.0. Options: lower the floor (cannot separate: lowest clean 0.26-0.29 on chrX); compare to the control (needs a control; 1,317 rows have none); the cut score. Reason: clean rows at most 1.58, all 18 cut rows at least 2.59, no control needed.
- Rescan with the committed rule: 29411173 (store), 29411175 (the 11 rebuilt rows), kit T403d (b3e72526).

## 2026-12-03 -- t403: ENCSR539TKY stays defective; training drops listed files
- PI (via the peer session): "can you redownload and fix it?". Redownload on Nibi (job 29412470, /scratch/mforooz/t403/r539): all six FASTQs match the portal md5 and read count. ENCODE's own replicate-1 BAM ENCFF867DKI (GRCh38, from ENCFF290BQP) has 0.74-2.69 M reads on chr1-chr4 and 269-1,937 on each later chromosome. The portal serves the cut, so a redownload cannot fix replicate 1. Per the peer's step 3, the nine rows go on the defective list (both table hashes, 18 lines).
- Replicate 2 (ENCFF295XWS, ENCFF756KJS, mates archived but downloadable and md5-correct) is complete (BAM ENCFF790PIQ: 0.21-1.78 M reads per chromosome). A rebuild from replicate 2 changes which data the row is made of, so it waits for the PI.
- Choice: OnionDataset mode train deletes every listed file (id + counts sha256) from its rows; run.json records `dropped_defective`. Options: drop in train mode only; drop in every mode; a config key. Reason: score.py already drops eval jobs, deleting rows in eval modes would break job enumeration, and a key would let a run train on a known-cut file. Runs already started keep the data they loaded.

## 2026-12-03 -- t403: ENCSR539TKY rebuilt from replicate 2; new extension rows
- PI (via the peer session): rebuild ENCSR539TKY from its complete replicate 2. Build 29414187 (row 117, kit T403e) wrote six rows to /scratch/mforooz/t403/rebuild/measurements: base, depth0.50, depth0.25, depth0.125, nodedup, mapq0. Each row's provenance.json gained `source_change` (replicate 1 -> replicate 2, with accessions and the reason).
- Choice: build replicate 2 single-end from read 1. Options: single-end from read 1; fetch the archived mates and build paired-end. Reason: ENCODE aligned it single-end (BAM ENCFF790PIQ). The archived mates are not part of the released experiment.
- Choice: drop crop36, crop50 and se of ENCSR539TKY from the new table versions. Options: drop; keep the old cut rows. Reason: 36 bp reads cannot be cropped to 36 or 50 bp, and se repeats a single-end base. The cut rows must not return.
- Fragment length: replicate 2 cross-correlation gives 260 bp (replicate 1 gave 210). The extsize rule then moves the control ENCSR720GSE (mean over 10 treatments) from 205 to 210 bp. The H3K4me3 median and the all-ChIP median do not move. The recomputation reproduced all 600 derived eic_v1_3 rows exactly with the old value (script /scratch/mforooz/t403/derived.py on Fir).
- Choice: recount the 8 ENCSR720GSE extension rows at 210 bp, and add `patch_tables.py --ext-only` for rows whose overlap counts do not change. Options: recount; keep 205 and record the inconsistency. Reason: eic_v1_3_1 must follow its own extsize rule. The recount is 8 rows of cheap CPU work.
- The ENCSR806XIU extension and read-start jobs 29414356 and 29414357 failed: I passed `--work-root /scratch/mforooz/onion/work`, which the reader prefixes to paths already under /scratch/mforooz. Resubmitted with `--work-root /scratch/mforooz` as 29417892 and 29417893.
- The control's depth, mapq0 and nodedup read sets come from nearline tar onion-work__003 to /scratch/mforooz/t403/ctl. A first extraction ran with an empty member list and wrote 16 other experiments' work folders (30 GB, 558 files) into the same folder before I stopped it. The originals stay in the tar. The stray copies wait for the PI's word before deletion.
- Choice: mirror eic_v1_3 tables (11 files, 4.2 MB, sha256 checked) from Fir to Nibi /project/def-maxwl/mforooz/ONION/tables/eic_v1_3. Options: mirror; build eic_v1_3_1 on Fir after a Globus copy. Reason: the rebuilt rows are on Nibi; the mirror lets both versions publish now. Its counts paths name the Fir extension store, which Nibi lacks.

## 2026-12-03 -- t403: eic_v1_2_1 and eic_v1_3_1 published on Nibi
- eic_v1_2_1 (patch job 29419198) and eic_v1_3_1 (29420156) are in Nibi /project/def-maxwl/mforooz/ONION/tables/: 15 rows replaced (9 ENCSR806XIU, 6 ENCSR539TKY), 3 dropped (ENCSR539TKY crop36, crop50, se) with 38 pairs and 3 covariates_fill lines; eic_v1_3_1 also recounts the 8 ENCSR720GSE extension rows at 210 bp. 2,737 rows each. The defective list matches 18 rows in each old version and 0 in each new one.
- Jobs: ENCSR806XIU ext 29417892 and read-start 29417893; ENCSR539TKY ext 29419179 and read-start 29419180; control ext 29419181. All gates passed. ENCSR539TKY balance scan 29418311: cut scores 1.03-1.14.
- Choice: run patch_tables.py as a batch job (slurm/t403/patch.sh). Reason: build_tables imports torch, which the login node lacks.
- Not done: the read-start reader takes one root (`read_start_store`), so training on store_t403 needs a reader change; the per-cell average files must be rebuilt for the new tables; the three sibling roots and both table folders need a Globus copy to Fir (230 files, 4.6 GB).

## 2026-12-04 -- t403: stray extraction deleted; Globus copy listed
- PI (via the peer): "yes delete after restore". After EXTRACT_DONE, deleted the 16 stray folders in Nibi /scratch/mforooz/t403/ctl/onion/work/ (ENCSR490JVQ, ENCSR491CCY, ENCSR491VZZ, ENCSR495GRN, ENCSR496DCY, ENCSR499CAZ, ENCSR499IIR, ENCSR499RMZ, ENCSR500ZGF, ENCSR501JET, ENCSR502IWF, ENCSR503UNI, ENCSR503YOF, ENCSR509MHV, ENCSR517CFV, ENCSR521AIV; 558 files, 31.5 GB). ENCSR720GSE stays. The originals stay in nearline tar onion-work__003.
- PI: "yes run the globus copy". The peer runs it. Folder list with file counts and bytes: shared notes t403_globus_copy.md (5 folders, 251 files, 4,852,535,586 bytes).

## 2026-12-04 -- t403: read-start roots and average files for the new tables
- PI (via the peer): do the read-start reader change and the average rebuild in this session.
- Choice: `read_start_store` may be a list of roots; each row reads the root whose `starts.h5` gate `reference_sha256` equals the row's tables `sha256` (commit 6741a439). Options: a list resolved by sha256; a merged store of symlinks; a per-version config key. Reason: the order of roots cannot pick a wrong file, an old-tables run never reads a rebuilt row, and a symlink store adds 2,737 inodes to Fir /scratch, which is near its file limit. One root reads as before (golden 0 ULP).
- Choice: `patch_average.py` recomputes only the tracks that sum a rebuilt row and copies the rest; `--check` must first reproduce the stored file from its own tables (commit ea0b8f24). Options: patch tracks; full rebuild. Reason: the same rule and order as the builders (tests: bit-identical to a full rebuild), at a fraction of the reads.
- Tracks to recompute: H3K4me3 holds ENCSR539TKY.pooled.uniform.base in eic_v1_average.h5, eic_v1_3_average.h5 and (by its copied id list) eic_v1_2_read_start_average.h5; chipseq-control holds ENCSR720GSE.pooled.uniform.base, whose extension counts changed, so it is recomputed in the extension average only. ENCSR806XIU is in no average.
- The average jobs run on Fir: the extension rows of eic_v1_3 and the old read-start store exist only there. They wait for the Globus copy. Fir refused SSH sessions on 2026-12-04, so nothing is submitted yet.

## 2026-12-04 -- t403: average rebuild submitted on Fir
- The Globus copy landed on Fir (peer verified; recount 78/92/60/10/11 files). Kit T403g at git 56fcab87 at /project/def-maxwl/mforooz/onion_kit/T403g (src, tools, slurm, requirements; wheels symlink as T401).
- Each average is a check job (old file + old tables must reproduce bit for bit) and a write job with afterok on it. Check 8494182 / write 8494183: onion/aux eic_v1_2_1_average.h5 (H3K4me3). Check 8494184 / write 8494185: eic_v1_3_1_average.h5 (H3K4me3, chipseq-control). Check 8494186 / write 8494187: rs392/aux eic_v1_2_1_read_start_average.h5 (H3K4me3; roots store_t403 then store). Logs /project/def-maxwl/mforooz/ONION/logs/t403_avg_<id>.out. Never resubmit.
- Result (2026-12-04): all six jobs COMPLETED. Every check was bit-identical (H3K4me3 on eic_v1_average.h5; H3K4me3 and chipseq-control on eic_v1_3_average.h5; H3K4me3 on the read-start average). New files on Fir: /scratch/mforooz/onion/aux/eic_v1_2_1_average.h5 (H3K4me3: 48,615,597 bins changed), /scratch/mforooz/onion/aux/eic_v1_3_1_average.h5 (H3K4me3: 87,248,823; chipseq-control: 20,877,410), /scratch/mforooz/rs392/aux/eic_v1_2_1_read_start_average.h5 (H3K4me3: 27,619,784). Old files untouched.

## 2026-12-07 -- t406 correlation-gap diagnosis (implementation/t406-corr-gap)

| decision | options | reason |
|---|---|---|
| Orchestrated run on a new branch cut from origin/main, plan in the worktree's untracked .orchestrate/plan.md | extend exp/t399-average-anchor; new branch | PI asked to orchestrate the diagnosis and fix; it is a new issue, and the t399 branch is the anchor experiment |
| Diagnosis first on existing outputs (no retraining), fixes behind a gate chosen on validation only | retrain immediately; diagnose first | blind truth may only measure (D2); the gap also shows on validation (0.60 vs 0.92), so fixes can be chosen there |
| Planner on fable, builders on opus | per orchestrate and dispatch skills | the orchestrate skill names fable for the planner |
| Plan review acted on: defer the 3-seed validation prediction (939 CPU-h per seed, Fir sacct 8248374); use a paired bootstrap over validation tracks for wave-1 and post-hoc-fix noise | run 2 more seeds now (~1,900 CPU-h); bootstrap | the diagnoses describe one fixed prediction; 3-seed sd has ~50 % relative error |
| No candidate-fix variant or blend is scored on blind before the final comparison; one blind score for all of t406, after the PI's yes | blind descriptive tables of variants; blind only at the end | the cold review found three routes for blind truth to steer a choice (D2) |
| Added checks: lag scan, per-chromosome r, window edges, no-same-class-input flag, training-Average self-leakage, reproduction of Max's training-fitted blend (0.2517 -> 0.4666 on his scores) | as listed | coverage gaps named by the cold review |
| Final report format: a short deck, about 10 minutes | deck; PDF | PI prefers decks |

## 2026-12-07 -- t406 R1 read-out and gate table (chunk/t406-R1)

| decision | options | reason |
|---|---|---|
| Wave-1 chunks ran from frozen per-chunk code copies on scratch, not the shared folder that deploy.sh rsyncs with --delete (D1, D3, D4; D2 called deploy.sh once at submit) | shared code folder; per-chunk copy | deploy.sh --delete removes sibling chunks' modules under queued jobs |
| D4 deltas are taken against `entry_recomputed` (the entry reconverted with the frozen SE.read_cov, ROUTE_CLASS and _control), with a 1e-3 flag; it equals the scored entry to 3.1e-12 | scored entry; recomputed entry | D4 retry 1: the hand-copied covariates of attempt 1 dropped read_length; attempt-1 outputs (attempt1_a622129d/) are not used |
| D3 Avocado validation rows use MOESM6 Avocado_p0 and our train-only Avocado scores; no bigWig was rebinned | rebin bigWigs; published rows | Fir /scratch/mforooz/eicx/avocado holds 0 validation bigWigs (baselines/NOTES.txt) |
| R1 reads "best of D4's variants 2 to 8" (gate F1) as the variant with the largest median delta (scale_4) | largest median; largest interval lower bound | the rule ranks by median_delta_vs_entry; scale_2 also passes, so the verdict does not depend on the choice |
| R1 treats the F4 gap clause as not met when the gap to the best round-1 entry is not positive (validation: -0.0004) | met; not met | a non-positive gap leaves nothing to close; F4 passes on the acf clause alone |
| R1 keeps the extra tables the chunk runall.sh files pull (conversion/checks_val.tsv, baselines/entrants_long_{fir,nibi}.tsv, baselines/leak_part_{fir,nibi}.tsv, conversion/variants_summary_blind.tsv) in the folder and MANIFEST.tsv | delete them; keep | runall.sh pulls them on every rebuild, so the manifest check needs them; each is under 1 MB |
| D2's runall.sh was not edited: it calls deploy.sh only for a cluster with no JOBS.txt line, and both lines exist | remove the call; leave it | the call cannot run on a rebuild of this folder |

### PI rulings, 2026-12-07 (after the R1 read-out)
| decision | options | reason | date |
|---|---|---|---|
| Gate fixes on a sparse-input validation set: the 45 validation targets re-predicted with inputs thinned to the blind profile. First test whether sparse inputs cause the gap | sparse set; dense set; both | PI: "let's first make sure if the gap is actually due to sparse inputs" | 2026-12-07 |
| If sparse inputs are the cause, try cross-cell-type context: an eDICE-like attention (or another function) over other assays of the same cell type and the same assay in other cell types at each position, training cells only; a simpler arm is a ChromImpute-like regression tree on the same inputs | as stated | PI: CANDI has never read other cell types at a position, only the training-set per-position Average | 2026-12-07 |
| Retrain pilots approved: sparse-input dropout, bin-equal loss, longer training (4x windows) | any subset; none | PI selected all three | 2026-12-07 |
| F1 and F3 on dense validation are held | run now; hold | their gains are at most +0.02 on a set that cannot see the blind gap | 2026-12-07 |
| Start the training of the three approved retrain arms (F4 long, F4 bin-equal, P1 sparse-input dropout) before the sparse-input verdict, with prediction on the sparse eval set chained after training | wait for R2; start training now | the PI asked for parallel work; training does not depend on the selection set, and selection still happens on the sparse set after R2; at most ~375 CPU-h of training is at risk if the verdict refutes | 2026-12-07 |
| Write X1's code now, submit no X1 job until R2 passes X1 and decision (v) is answered | wait; code now | code costs no compute and shortens the path if the hypothesis is supported | 2026-12-07 |
| PI ruling: test Max's measurement model v2 as one arm only (his seed-0 checkpoint predicted and scored on the sparse validation set); no full regenerate and rescore | one arm; full rescore; not now | PI: the measurement model targets the counts-to-p-value step, which R1 found costs 0.07 of correlation, not the sparse-input loss | 2026-12-08 |
| PI ruling: drop the one-arm check of Max's measurement model from t406; a fair arm needs his head trained on the same data (eic_v1_3), and the whole comparison is deferred to a separate session after the blind gap is addressed | keep one arm; retrain now; defer | PI: his checkpoints were trained on older EIC data, and the work is unrelated to the blind gap | 2026-12-08 |
| P1 (sparse-input dropout) trains on eic_v1_3_1 tables and eic_v1_3_1_average.h5, not eic_v1_3 | old tables (refused by main's role check); patch the check; corrected tables | train 9097746 failed: main's dataset refuses the eic_v1_3 Average because it sums the defective ENCSR539TKY view; the corrected tables are main's data. Confound vs the t401 baseline and the F4 arms: the t403 rows of ENCSR539TKY and ENCSR806XIU only | 2026-12-08 |

## 2026-12-08 -- Sparse-input dropout arm: evaluate on an eic_v1_3_1 copy of the sparse set
- Choice: build the sparse validation set again on eic_v1_3_1 tables, with the same thinning rule and assignment, and predict the dropout model on it. Report the comparison on all 43 targets and on the 42 targets outside the t403 rows.
- Options: (a) this; (b) retrain the dropout arm on eic_v1_3 (fails: the eic_v1_3 Average sums the defective t403 rows); (c) bypass the predictor's table check (breaks a fairness guard).
- Reason: the predictor refuses a model trained on other tables than the eval set's. The two table versions differ only in the t403 rows.

## 2026-12-08 -- Next blind-gap diagnostics after the sparse-input refutation
- Choice: (1) run S2, the four wave-1 diagnostics on the sparse prediction; (2) a new covariate-shift audit of blind and validation targets and inputs against training ranges, from metadata only.
- Options: these; the truth-shift test as first proposed; waiting for the three retrain arms.
- Reason: the truth-shift premise was a misreading. The acf numbers compared prediction with truth, and the blind truth's acf (9 bins) equals the validation truth's (8 bins). Blind r_mu_obs is 0.511 against 0.718 on validation, which points at the conditioned count prediction itself. The eDICE/ChromImpute work moved to its own session (PI, 2026-12-08).

## 2026-12-08 -- Covariate counterfactual on validation, on three chromosomes
- Choice: test the out-of-range target covariates on validation. The 43 sparse targets are re-predicted with the blind setup (100 bp, paired-end, Snyder lab, platform OBI:0002049), and with a clamp rule. The test runs on chr1, chr8 and chr21 only.
- Options: three chromosomes (at most 250 CPU-h); genome-wide (about 1,400 CPU-h for two arms); probe blind targets directly (that would choose on blind data, so it is unfair).
- Reason: the covariate audit found 48 of 51 blind targets out of their class training range, against 1 of 43 on validation. The test is paired, so a chromosome subset keeps it fair at about 1/6 of the cost. The clamp rule is fixed before any result.

## 2026-12-08 -- Cross-cell-type context: design record (PI, alacarte walk)
- Choice (PI): regression fusion late (ridge stacks miniCANDI's prediction); attention fusion arms early (replaces the Average channel, default) and intermediate (cross-attention at bottleneck or decoder); pool arms empirical K=8 nearest (default) and ontology-nearest (PI added: organ/system slim then graph distance, empirical fallback); value scale depth-scaled counts; fine-tune from t401 seed 0 with a matched no-cross-cell control; no sparse-input dropout now. Fixed: training cells only; scored on the sparse validation set plus a dense no-harm check; no blind scoring.
- Options: as in the walk (late/early/intermediate per design; empirical/random/all/ontology pool; counts/fold enrichment; scratch/fine-tune; dropout yes/no/both).
- Reason: PI choices, 2026-12-08. Run count: 5 CPU fine-tunes (2 fusion x 2 pools + control) and 2 CPU regression passes.

## 2026-12-08 -- Cross-cell branch is stacked on the corr-gap branch
- Choice: cut exp/t409-cross-cell-context from origin/main, merge origin/implementation/t406-corr-gap into it, and open the draft PR against that branch.
- Options: (a) this; (b) plain origin/main (lacks xcell_regress.py, the sparse set tooling and h101, which the task must reuse); (c) copy the files over (duplicates PR 82's content).
- Reason: the reuse is required and PR 82 is open. GitHub retargets the PR to main once PR 82 merges.

## 2026-12-08 -- Crux counters advanced past ids used on other branches
- Choice: set counter_q 98, counter_h 103, counter_t 408, counter_f 425 before adding nodes, so the new ids (q99, h104-h106, t409) collide with no branch.
- Options: this; accept the engine's local next ids (t408 and q98 already exist on other branches).
- Reason: ids are allocated per branch; a collision breaks the merge of the vault.

## 2026-12-08 -- Fine-tunes train on eic_v1_3_1 tables and score on the eic_v1_3_1 sparse copy
- Choice: all cross-cell fine-tunes and the matched control use eic_v1_3_1 tables; scoring uses /scratch/mforooz/t406/sparse_v131/evalset_sparse.json.
- Options: this; eic_v1_3 (main's dataset refuses its Average, as for the dropout arm).
- Reason: the matched control absorbs the table change against t401; comparisons are always arm vs control.

## 2026-12-08 -- Cross-cell implementation choices (t409)
- Late fusion is a fixed equal-weight blend, expm1(0.5 log1p(miniCANDI) + 0.5 log1p(regression)). Options: ridge with miniCANDI as a feature fit on training stand-in cells (miniCANDI's prediction there is in-sample, since it trained on those tracks); fit on validation targets leave-one-cell-out (reads validation truth); fixed blend. Reason: only the fixed blend reads neither. The regression itself stays fit on training cells only.
- Ontology closeness: two cells are close when they share an ENCODE organ slim; score = Jaccard of kind-tagged organ, system and cell slims (1 for the same term). Terms read from the ENCODE portal per EIC experiment (cruxvault/results/t409/cell_ontology.tsv; 51 cells, one term each). Graph distance in CL/UBERON was dropped: it needs an ontology file download. 8 of 51 cells have no close cell; their slots fall back to the empirical order.
- Empirical similarity is recomputed per window from that window's own inputs (mean chr21 Pearson r of log1p rates over shared input assays), so sparse inputs at prediction rank neighbours exactly as the sparse set sees them. Options: one fixed table per cell.
- Intermediate fusion: per bottleneck position, cross-attention to K rank-slot tokens (slot k = the k-th nearest cell of each assay, the 36 assays' pooled log1p rates and masks), added through a per-channel gate that starts at 0. Options: one token per (assay, slot) (288 tokens per position; too costly on CPU).
- The pinned `c_cross` covariates of the other cells are not used. Reason: no current need; the attention scores read the cells' values and rank.
- Fine-tune budget 40,000 windows (one quarter of t401's 160,000) at lr 3e-4, for every arm and the control. Options: full 160,000; 20,000. Reason: about 4 h on 12 CPUs per arm by t401's rate; the control absorbs the effect of extra training.

## 2026-12-08 -- Cross-cell first pass on three chromosomes (PI)
- Choice (PI): score all five fine-tuned models (control + 4 arms) on chr1, chr8 and chr21 only, sparse and dense sets, paired against the control; then genome-wide sparse and dense for the winning arm only.
- Options: this (about 1,800 core-h); genome-wide for all (about 9,000-10,000); sparse genome-wide, dense for the winner (about 5,000).
- Reason: PI choice; the comparison stays paired at about 1/5 of the cost. Counts as the PI's yes for the first-pass compute.

## 2026-12-08 -- Cross-cell first pass held for the EIC-fair rulings
- Choice: hold slurm/t409/submit_first_pass.sh until (1) tables without the uncited and cell-less ChIP controls exist, and (2) the fair-protocol validation predictor exists (class-typical C', 50 M depth, predicted control, class-median fragment length). Reuse the blind-gap session's builds of both.
- Options: run now on eic_v1_3_1 with observed covariates (breaks the PI's control ruling and judges on an unfair protocol); build both here (duplicates the blind-gap session's work).
- Reason: PI rulings of 2026-12-08 (implementation/t406-corr-gap DECISIONS.md, EIC_PROTOCOL_AUDIT.md). The smokes and the neighbor table only measure cost, so they continue.
## 2026-12-08 -- PI ruling: what training data is fair against the EIC entrants
- Ruling (PI): miniCANDI trains on the original EIC dataset only. No new experiments, biosamples or donors may be added. Reprocessing, modification, augmentation and synthetic counterfactual generation of the EIC data are fair game. Inputs are counts, not signal p-values.
- Consequence: the option of adding 100 bp paired-end source experiments is dropped.
- Also ruled: (1) audit our protocol against the EIC paper and its supplements, step by step; (2) explore synthetic training data (built from scratch with biology and covariate priors), in its own session on Solar, with a fast loop from idea to result.

## 2026-12-08 -- EIC-fair blind protocol
- Choice: before any further blind score, rebuild the blind protocol to use only what an EIC entrant had: (1) target covariates = the assay class's training-typical setup (mode of categorical, median of numeric training rows), depth 50 M (the published cap); (2) count-to-p-value conversion with the model's predicted control, never the blind observed control; (3) fragment length = training class median; (4) MOESM4 scored on the raw submitted track, with no quantile normalization from blind-truth levels. Validate the same protocol on validation first, commit the gate table, then run one blind pass.
- Options: this; keep the current protocol and note the departures (unfair: it uses blind-only information).
- Reason: the EIC protocol audit (paper pp. 6-8, 15-18; Synapse wiki 2.4, 2.7, 3.3; ENCODE-DCC imputation_challenge code) shows entrants had no blind metadata, controls or reads, and their submissions were not quantile-normalized. PI asked for exact EIC steps (2026-12-08).

## 2026-12-08 -- PI rulings: controls and validation tracks in training
- Controls (PI): train only on ChIP controls that an EIC experiment cites. Drop the 8 uncited controls and any control without a cell. The predicted control stays for the fair p-value conversion.
- Validation tracks (PI): the final blind model trains on training plus validation tracks (EIC wiki 2.3, 2.4). All design choices stay on the train-only model, judged on validation.

## 2026-12-08 -- Cross-cell arms judged under the EIC-fair protocol
- Choice: the first pass predicts with tools/t406/fair_protocol.py (class-typical C', 50 M depth, predicted control, class-median d; commit 310568a3) on chr1, chr8, chr21, and scores with tools/t409/score3.py score-fair, which converts counts exactly as the validation board does (conversion.convert, on_grid) and refuses an observed control. The late blend will use the control fine-tune's fair prediction (its mu and predicted control) and the regression's mu rescaled from the target's depth to 50 M.
- Options: predict.py with observed covariates and controls (the protocol the audit ruled unfair); score genome-wide through score_ext.py (5x the cost; the PI chose three chromosomes).
- Reason: the blind-gap session's protocol (PI rulings 2026-12-08); arms judged on validation the same way they would be on blind.

## 2026-12-08 · t409: hold for the eic_v1_3_2 rebuild
- Choice: do not use the first eic_v1_3_2 build; wait for the verified rebuild (same paths; Average at /scratch/mforooz/onion/aux/eic_v1_3_2_average.h5).
- Options: use the first build now; wait.
- Reason: the PI amended the control rule (keep every cited control, with or without a cell label; drop only the 9 uncited ones). The first build dropped cited controls with no cell, so 340 rows lost their control. Relayed by the EIC blind-gap session.
- Also: score3 score-fair passed its Fir test (job 9297094, 20 s) on the blind-gap session's chr21 fair smoke: C09M20 gwcorr_sub 0.644.
## 2026-12-08 -- PI ruling: controls, amended
- Ruling (PI): training keeps every ChIP control that an EIC row cites, with or without a cell label. Only the controls that no row cites are dropped.
- Reason: the first build dropped cell-less controls too (21 experiments), and 340 kept rows lost their control (ENCSR001BSB alone was cited by 88 rows). A cited control is the organizers' processing input for an EIC experiment.
- Consequence: eic_v1_3_2 is rebuilt under the amended rule. The first build is not used.

## 2026-12-08 -- PI ruling: laptop relay for the Solar data move
- Ruling (PI): the synthetic-data session may stream the v3 EIC data Fir -> laptop network -> Solar, without writing to the laptop disk. This is a one-time exception to "datasets never come to this laptop", for this move only.

## 2026-12-08 -- PI alacarte: next round for the EIC blind gap
Evidence: cruxvault/results/t406/ideas/{model_training,data_inputs,outputs_ensembles}.md, rankloss/RANKLOSS.md.
| fork | choice | reason |
|---|---|---|
| selector | sparse validation AND a new paired-end hold-out fold (13 PE training + 2 PE validation experiments held out, retrain, score vs official EIC bigWigs); a fix must pass both | validation lacks the PE shift and orders methods opposite to blind |
| cheap fixes (arms) | (1) per-assay Average stack a*model+b*Average+c in p-value space, out-of-fold on training, over Max's head; (2) input +-30 SD clamp diagnostic (20 CPU-h), retrain only if many peak bins clip; (3) dedup-off pre-test on validation | only the stack has blind evidence (CANDI 14th->1st); clamp and dedup are cheap, untested causes |
| big bet | none now; decide after the cheap round (~3 days) | stack may suffice; fold must exist first |
| final model | train+val, 3-seed mean, passing fixes, one blind score both truths | PI earlier ruling; seed mean is a free gain |
Deferred: PE DNase rebuild (21 bases), p-value head, GBT member. Refuted: TTA, rank inputs, group DRO, sharpness covariates, peak-gain map, upper quantile, prediction clip.

## 2026-12-08 -- PE fold round: planner's open items, decided by the foreman
- (i) Measurement head in the stack: run the head arm (H1, ~1,370 CPU-h) only if the plain stack passes. Options: parallel now; drop. Reason: the stack refits scale, so the head can add little unless the stack works; halves the round's cost. Still honours the PI pick (head is tested, sequenced).
- (ii) Pass rule: gain on the PE fold (CI lower bound > 0) AND no harm on the sparse set (upper bound >= 0, median >= -0.010) AND mse guard on both. Option: gain on both. Reason: the model already beats the Average on validation, so "gain on both" rejects the stack by construction.
- (iii) Retrained arms compare against a plain fold-0 model on both sets (+482 CPU-h once). Reason: removes the table-version confound.
- (iv) Accept the planner's four corrections: 14 scored targets (H3F3A has no training track left); DNase signature not testable in the fold; ENCSR987PNT reads its control only; ENCSR539TKY and ENCSR806XIU stay though their count rows are single-end.
## t408: Max's measurement-model v2 head against miniCANDI (2026-12-08)

| Decision | Options | Reason | Date |
|---|---|---|---|
| PI ruling: no pre-registered expectation or decision rule; report how much the head changes imputation, correction and calibration | pre-register (as briefed); report the change per axis | PI, in chat, 2026-12-08 | 2026-12-08 |
| The three axes are read from the project's own instrument: `scores.json` of the 256-region confirm set (same-view pass, two-step metrics with eval/eic_v1_3/baselines) through `arm_report.py headline`, the same scorer and kit that scored t401 | this instrument; the t112/t117/t118 test beds | it is what imputation 0.503 / correction 0.818 / calibration 0.717 were read from, so the comparison has no scorer difference; the test beds need separate prediction code and were not in the PI's restated ask | 2026-12-08 |
| Port the training-time head only (core, fragment-length scaling, SE deduplication cap on the gamma, moment-matched size); the MACS2 p-value renderer and the post-hoc calibrated mixture are not ported | head only; head + renderer + mixture | the brief: the head is the only difference; the renderer and the mixture are prediction-time layers that could be put on either model | 2026-12-08 |
| Port as a `model_file` (tools/minicandi/mm_head.py) on the rung-4 U-Net, not as a key inside unet.py | model_file; edit unet.py | registry already supports model_file; no existing file changes, so the golden check is trivially 0 ULP and kit RCP9 plus one file trains it | 2026-12-08 |
| eic_v1_3 targets are MACS2 pileups (reads extended to extsize, read at the bin centre), so Max's per-read bins (L + 24)/25 become d/25 with d = the row's extsize (ext.tsv); mu0 = mu_net d / 150 bp | d from ext.tsv; Max's read-length rule | the read-length rule describes overlap counts, which eic_v1_3 no longer stores (t400) | 2026-12-08 |
| Deduplication records as Max's trained arm (INTEGRATION.md section 3): removal depth = the library's kept reads before depth thinning (depth_reads, or the parent's for a depth view), PCR factor 1, f = 1 | these; reads before deduplication with NRF | our tables hold no reads before deduplication; Max's own v2 trainings used exactly these records | 2026-12-08 |
| Kit T408 = copy of kit RCP9 (which trained and scored t401) plus mm_head.py, mm_track_table.py, the test and the t408 config | RCP9 + files; a kit from this branch | RCP9's unet.py differs from main's; training on RCP9 keeps the head the only difference from t401's seeds | 2026-12-08 |
| Train all 3 seeds now (~190 CPU-h); predict and score seed 0 only, then ask the PI before seeds 1 and 2 (~940 CPU-h each) | as briefed | the brief | 2026-12-08 |
| Question numbered q98 and task t408 by hand: branch implementation/t406-corr-gap already holds a q97 and t407 exists | renumber; keep the engine's ids | avoid an id collision at merge | 2026-12-08 |
| Submitted on Fir: side table 9108887, unit tests 9108888, training seeds 0-2 9108889-9108891 (kit T408). Never resubmit | — | — | 2026-12-08 |

- 2026-12-08: seed-0 prediction submitted on Fir: predict shards 9165859-9165866, metrics 9165867 (afterok). Seeds 0 and 2 trained in 3.9 h and 3.6 h; seed 1 still running. Never resubmit.
- 2026-12-08: seed-1 training (9108890) hit its 10 h limit at step 8000 of 20000; node fc30132 ran ~3x slower than seeds 0 and 2 (35,452 s for 8000 steps vs 13,615 s for 20000). Options: resume from ckpt.pt, restart from zero, drop seed 1. Chose resume (train.py resumes exactly; cost ~2-3 h of 12 CPUs), excluding fc30132: job 9202415, recorded as train_s1_resume in jobs.tsv. Never resubmit.
- 2026-12-08: PI yes to predict seeds 1 and 2 (~1,900 CPU-h). Seed 1: predict 9283966-9283973, metrics 9283974. Seed 2: predict 9283975-9283983, metrics 9283985. Never resubmit. Seed-0 headline vs t401 built on Fir at runs_t408/compare_p256_sv/headline.tsv (symlinked arms; arm_report headline, sub p256_sv).
- 2026-12-08: the EIC protocol audit from the blind-gap session (implementation/t406-corr-gap, cruxvault/results/t406/EIC_PROTOCOL_AUDIT.md) does not apply here. This head-to-head uses only the 256-region same-view confirmation set (p256_sv) and quotes no blind scores. Blind scoring of either arm, if ever wanted, goes through the blind-gap session.
- 2026-12-08: seed-2 predict shard 1 (9283976) hit its 6 h limit at 150 of 197 requests on fc30540; metrics_s2 (9283985) was cancelled by its dependency. predict.sh skips stored requests, so I reran only that shard (9346152, predict_s2_1_rerun) and the metrics (9346153, metrics_s2_rerun, afterok). Options: rerun the shard, raise --time on all shards, drop seed 2. Chose the shard rerun (cheapest; ~1.5 h). Never resubmit.

### t408 close-out (2026-12-08)
- Seeds 1 and 2 of Max's head scored (metrics 9283974, 9346153; shard rerun 9346152). `results/t408/runall.sh` built summary.json; 15 of 15 outputs match MANIFEST.tsv.
- Deck headline rule: a sub-part (CRPS scale error) that clears 2× SD while no headline metric does is named in the axis title. Reason: the first build said "no metric moves" while the scale error fell 78%, which hid the main imputation effect. Options were: keep headline-only titles, or name the moved part. Chose the latter.
- Finding confidence on q98 set to moderate, not strong. Reason: 3 seeds per arm, one confirmation set, no blind scoring.
- Deck published as a private artifact: https://claude.ai/artifact/XWDU6ANsZHvD1JhpzbtQqx; mirrored in `cruxvault/results/t408/DELIVERABLE.md`.

## 2026-12-12 -- integration round (branch integrate/2026-12-12)

Base: origin/main 91898d90. Survey: 19 leaves, 10 open draft PRs.

| leaf | verdict | reason | date |
|---|---|---|---|
| implementation/t401-retrain-extended-counts | merge | retrain on ENCODE-convention counts done and scored (PR 76) | 2026-12-12 |
| implementation/t390-eic-blind-scoring | merge | blind scoring and Avocado board done, findings recorded (PR 70). Worktree is dirty only in longrun hook counters (term_counts, vocab, LOG), so the work is not active | 2026-12-12 |
| exp/t399-average-anchor | merge | anchor verdict and capped blind boards done, finding recorded (PR 77) | 2026-12-12 |
| exp/t407-sparse-input-dropout | merge | sparse-input dropout arm scored, profile is default off (PR 83) | 2026-12-12 |
| implementation/t406-corr-gap | merge | blind-gap diagnosis closed out on 2026-12-12; its session is idle (PR 82). Commits in the last 48 h are close-out commits, so the 48 h hold rule does not apply | 2026-12-12 |
| exp/t409-cross-cell-context | merge | first pass closed out 2026-12-12, genome-wide run cancelled by the PI, ids renumbered for this merge (PR 85, stacked on PR 82) | 2026-12-12 |
| exp/t412-synthetic-data | merge | closed out 2026-12-12, ids renumbered for this merge (PR 86, stacked on PR 82). Worktree dirty only in a hook counter | 2026-12-12 |
| implementation/t392-read-start-minicandi | cherry-pick b4ba7a78 | one plan-log line, finished. The worktree's untracked investigation outputs stay where they are | 2026-12-12 |
| data-acquisition/t405-epi4d-build (and the spec branch it subsumes) | hold | Epi4D build is unfinished (canary and wave not run); the spec branch is the main checkout's branch, with uncommitted edits | 2026-12-12 |
| chunk/t405-C14 | hold | parity smoke half submitted; belongs to the Epi4D build | 2026-12-12 |
| exp/start-vs-count-dedup | hold | iteration 2 of the read-start study is in flight (training arrays pending on Fir); worktree dirty | 2026-12-12 |
| implementation/t400-eic-encode-counts | drop | code is in main through PR 75 (merged); the leftover decisions are already in main; the Epi4D vault commits travel with the held Epi4D line | 2026-12-12 |
| origin/implementation/t148-runall-pilot | drop | real = 0, a merge commit only | 2026-12-12 |
| claude/cool-almeida-494c2a | drop | rescue of a t57 task file; main has the t57 task | 2026-12-12 |
| claude/vibrant-curie-c0e381 | drop | August rescue of an AGENTS.md and RECIPE.md rewrite, 2,386 commits behind; main's docs have moved on | 2026-12-12 |
| docs/t3-golden-gate-cmd | drop | the golden-gate command fix is in main's CLAUDE.md | 2026-12-12 |
| worktree-agent-a78d490e6e79b8e04 | drop | t83 re-scope plan; main has its own plan/T83_PREDICTION_WRITER.md | 2026-12-12 |
| implementation/t28-store-eval-units | drop | main has tests/test_store_eval_units.py and the store-backed scorer | 2026-12-12 |
| implementation/t23-train-from-store | drop | main's train.py opens a CANDI_STORE (t23 block) | 2026-12-12 |

PR verdicts: carried 70, 76, 77, 82, 83, 85, 86. Keep 68, 73, 81 (their branches are on hold). Close none.

Tests: after each merge, a fast local check (pytest collection in the candii env and `crux validate --check=tree,tasks`); the full suite runs once on Nibi at the end (memory rule: suites run on Nibi). Options were full suite per merge locally, or on Nibi per merge. Chose this for laptop cost and turnaround.
## 2026-12-02 -- t401, retrain the final miniCANDI recipe on eic_v1_3

| choice | options | reason |
|---|---|---|
| Overlap arm = the t370 confirm runs (`runs_rcp/rcp_combo_w2x_unet`, 3 seeds, eic_v1_2), not a rerun | reuse; retrain on eic_v1_2 | The new arm trains and scores with the same frozen kit RCP9, so the tables and the average file are the only change. A rerun would repeat about 970 CPU-h for the same numbers. |
| Kit RCP9 for training and scoring, not current main | RCP9; main | RCP9 produced the confirm numbers. Main has changed since; using it would mix a code change into the counting-convention comparison. The new helpers run from kit T401. |
| Average file rebuilt with the reference's ids and arithmetic, gated by a bit-exact rebuild of the eic_v1_2 file | rebuild by reference ids; `dataset.build_average_h5` fresh | The dataset refuses an average file whose ids are not training base views; reusing the ids keeps the leave-one-cell-out set identical. The gate proves the builder reproduces the file in use. |
| Eval set = the eic_v1_2 eval set retargeted to eic_v1_3 (same regions, targets, pairs) | retarget; rebuild with `evalset.py build` | Same bins and tracks in both arms. Columns 1-39 of measurements.tsv are byte-identical (t400), so targets and pairs cannot differ; the helper refuses otherwise, and `evalset.py check` runs after it. |
| Scores are compared within each count space (each arm against its own truth and noise floor); no base-model bars rebuilt on eic_v1_3 | within-space; rebuild bars | The question is whether the recipe holds on the new counts. Bars on eic_v1_3 cost three more base-model trainings; they wait unless scores move beyond the seed range. |
| No dispersion recalibration in this pass | score raw, as in the t370 confirm table; add recal | The confirm table (imputation 0.503, correction 0.818, calibration 0.717) is pre-recalibration; the same scoring keeps the comparison like for like. |
| Resubmit seed 2's 8 predict shards and metrics once (8128852-8128860), same commands | resubmit; drop seed 2 | All 8 failed in seconds on the Fir /scratch file quota (996,926 of 1,000,000 files; another session cleared it to 463K). No output existed and training had finished, so a rerun changes nothing but completion. |
| Rerun scoring at a 24 h limit: seed 1 now (8232248); seeds 0 and 2 only if their 6 h jobs fail (8232249 afternotok 7968914; 8232250 afternotok 8128860) | 24 h rerun; wait and resubmit by hand; drop a seed | Seed 1 scoring (7968924) hit the 6 h limit, while the same job on eic_v1_2 took 1 h 16 min. The prediction stores still exist, so only scoring repeats. A conditional dependency costs nothing if the first job finishes. Cause (from the EIC-entry session): with no ONION_SCORE_PHASE set, score.py runs in single-step mode and predicts again inside the scoring job; the two-step mode needs eic_v1_3 baselines that do not exist. Kept single-step so the anchor retrain (Fir 8247669) and this one are scored the same way (2026-12-03). |

## 2026-12-04 -- t401: build eic_v1_3 baselines, rescore in the two-step form
- Choice: build `eval/eic_v1_3/baselines` (4 baselines + oracle floor, the recipe of Fir jobs 4581644-4581648, kit RCP9) as Fir 8481338-8481342. Then score each seed in the two-step form from the existing prediction stores (8481343-8481345), after the baselines and after that seed's running single-step job ends. Script: `slurm/t401/submit_twostep.sh`.
- Options: (a) wait for the 24 h single-step jobs; (b) build the baselines and score in the two-step form; (c) both.
- Reason: the single-step jobs score the model serially on 1 core; seed 1 was silent for 12 h at the pair step. The recipe runs were scored in the two-step form with eic_v1_2 baselines (1.3 to 1.5 h per seed). The EIC-board session (local_cbd87810) asked for (b), and for any SCORED file from (a) to be kept; score.sh skips a seed whose SCORED exists, so (c) costs nothing extra. The two-step metrics jobs ask for 128000M, because the eic_v1_2 metrics job 5402501 peaked at 62.5 GB of its 64 GB.
## 2026-12-08 -- PI ruling: pass rule and round focus
- PI agreed with rule (a): gain on the PE fold, no harm on sparse validation, mse guard on both. PI: "don't worry about the pass or fail threshold now. focus on finding actionable insights and leads". The round reports effect sizes and leads per arm; thresholds are secondary. Only compute-saving gates stay.

## 2026-12-09 -- Submit the one fair-protocol blind pass
- Choice: submit the EIC-fair blind pass (Nibi 29905882-84) after the validation gate table was committed (a8dee5d7).
- Options: submit now; wait for the paired-end fold verdict first.
- Reason: the fair protocol is a fairness correction, not a candidate fix. Validation showed no loss (median gwcorr delta +0.006 [-0.018, +0.024], n 43). The PI approved one blind score for it on 2026-12-08. Its number becomes the honest baseline that every later fix is compared against.
- 2026-12-09 -- After the paired-end fold rejected: PI chose 'diagnose the blind set' (options: diagnose blind set; stack on sparse val; wait for fair blind). Reason: gap sits in the blind set, no fold copies it.
- 2026-12-09 -- Kept the PI's "diagnose the blind set" choice after correcting its premise (the blind Average margin is 0.04, not 0.36). Options: re-ask; proceed with the diagnosis refocused on the shrinking model-minus-Average lead and the DNase-seq MOESM2/MOESM4 flip. Reason: the diagnosis is cheap (at most 60 CPU-h) and stays useful under the corrected numbers; the PI can redirect.
- 2026-12-10 -- PI chose "correlation, then recipe" after Max's sprint 27 deck (options: correlation then recipe; recipe first; correlation only; ask Max first). Next: round E1 re-scores three correlation leads (broad-mark mean-scale conversion fix, raw vs quantile-normalized scoring, training-fit peak recalibration) on sparse validation + paired-end fold; then round E2 ports Max's height steps (requested covariates, cap, shrink by validation correlation) with numbers fitted on our validation only, disclosing that the recipe's design was chosen with blind scores in sight.
- 2026-12-10 -- Recipe port design (PI asked to run it in parallel with the correlation round): fit the cap ceilings and shrink factor on sparse validation, gate on the paired-end fold (mean raw R² gain CI above 0, gwcorr lower bound >= -0.005), plus a leave-one-cell-type-out cross-fit. Options: fit and evaluate on the same validation targets (circular); fit on validation, gate on the fold (chosen). Budget 300 CPU-h; no blind scoring.

## 2026-12-10 Broad-mark conversion scale joins the recipe round as a combined arm
- Choice: after the recipe jobs finish, add one arm to the recipe round: conversion scale 4 on broad histone marks, then the recipe's cap and shrink. Gate it on the paired-end fold with the recipe's pre-registered rule.
- Options: (a) combined arm in the recipe round; (b) gate scale 4 alone on broad marks; (c) drop it.
- Reason: the scale raised correlation on the fold (+0.020 [+0.011, +0.033], n 6) but inflated height; the shrink step corrects height. The scale was tuned on sparse validation, so only the fold counts as evidence.

## 2026-12-10 Test the shrink on the fair protocol (added after the recipe result)
- Choice: add one re-scoring arm, fair protocol + shrink by validation correlation (no requested processing, no cap), gated on the paired-end fold with the recipe's rule.
- Options: (a) this arm; (b) stop the recipe line; (c) fair + cap + shrink (needs new conversion jobs).
- Reason: in the recipe round the requested processing lost height and the cap did nothing, while the shrink alone gained +1.089 [+0.253, +2.236] raw R² on the fold. The arm was chosen after seeing fold results, so its fold pass is weaker evidence than a pre-registered one; the report says so.

## 2026-12-10 One blind score for fair protocol + shrink
- Choice: score the fair blind predictions, shrunk by the validation-fit rho per mark group (fit_rho_fair.tsv), once on both blind boards.
- Options: (a) score it now; (b) wait for the PI.
- Reason: it passed the gate on the paired-end fold and on the sparse cross-fit; the PI's standing rule is one blind score per passing fix, and the PI asked for overnight work without stops. Re-scoring only, at most 60 CPU-h. The arm was chosen after the recipe result; the report states it.

## 2026-12-10 Next height fix: per-group calibration curve, fitted on validation
- Choice: replace the linear shrink with a monotone calibration curve per mark group, i.e. isotonic regression of the validation truth on the fair prediction (an estimate of E[truth | prediction]). Gate it on the paired-end fold with the recipe rule, plus a pre-registered check that fold mse1obs does not get worse than fair. One blind score only if it passes.
- Options: (a) isotonic calibration per group; (b) two-piece shrink (shrink below a quantile, keep above); (c) stop the height line and go to the final model.
- Reason: the blind score of fair + shrink left both positions unchanged (16, 15): the linear shrink gained on background squared errors but lost 5-10 rank places on top-1% observed bins. The squared-error-optimal map is E[truth | prediction]; the linear shrink is only its straight-line case. Isotonic needs no new knob, and its monotonicity leaves gwspear unchanged. Re-scoring only, at most 150 CPU-h.

## 2026-12-10 PI: find the depth behind the blind truth before more height fixes
- Choice (PI directive): three parallel rounds. (1) Find the target depth and processing the EIC organizers used to make the blind truth p-values: paper, Synapse, ENCODE metadata; if not documented, infer it from the data. (2) Check whether validation has the same unknown-depth problem, and why miniCANDI still ranks first on validation. (3) Research the control side and the count-to-p-value conversion: how to predict a good control and which target and control covariates give the best p-value conversion.
- Budgets set by foreman: (1) and (2) at most 50 CPU-h each; (3) at most 200 CPU-h and 20 GPU-h, inference only, no training.
- Reason: the PI's reading of the depth offset showed the height error sits outside the count model (p-value conversion, unknown truth depth and control).

## 2026-12-10 PI: one blind score of the truth-matched render
- Choice (PI, AskUserQuestion): render the fair blind predictions at the organizers' processing (ChIP-seq 60 M tags with class-typical fragment length: narrow ~210 bp, broad ~180 bp; DNase-seq/ATAC-seq 100 M tags with a 73 bp window) plus the mixed control (half predicted, half class-average EIC training control), no shrink; score once on MOESM2 and MOESM4.
- Options: (a) this; (b) the same plus shrink; (c) no blind score, final model at 50 M.
- Reason: the blind truth is about 1.3-1.8x taller than the 50 M render (blindtruth/REPORT.md), so blind predictions are too short; validation cannot test it (ties 50 M, pconv/REPORT.md). The setting came from diagnosing the blind truth; the paper must say so. Class-level settings only; no per-target metadata.

## 2026-12-11 PI: train the final EIC entry now
- Choice (PI, AskUserQuestion): train the final miniCANDI on EIC train+val with 3 seeds (same recipe as the train-only seed-0 model behind the blind scores), predict the blind targets, average the 3 seeds, render with the truth-matched setting plus mixed control, and score once on MOESM2 and MOESM4.
- Options: (a) train now; (b) wait for the genome-wide late-fusion result, then train once; (c) keep working on the background error first.
- Reason: train+val data and seed averaging are independent of the other fixes, and this gives the true standing of the final protocol. If late fusion helps, a second final training follows. The train-only models stay for validation-based choices.
- Budget (foreman): about the cost of the earlier 3-seed extended-counts retrain (~970 CPU-h measured then) plus at most 100 CPU-h for blind prediction, render and scoring.

## 2026-12-11 Final model: rebuild the Average under train+val
- Choice: rebuild the training Average and the blind Average from the train+val tracks before the final training (about 24 CPU-h).
- Options: (a) rebuild; (b) keep the train-only Average and patch the conflicting control roles.
- Reason: under train+val, one control (ENCSR815BDB, validation) becomes a base control, and the train-only Average fails the role check. An Average built from the actual training set is the fair input. Blind predict for 3 seeds (about 1,450 CPU-h, measured 483.8 CPU-h for one seed) goes to the PI, because it is far above the stated 100 CPU-h.

## 2026-12-11 PI: predict all 3 seeds for the final blind entry
- Choice (PI, AskUserQuestion): predict the blind targets with all 3 final-model seeds, about 1,450 CPU-h (483.8 CPU-h per seed, measured).
- Options: (a) all 3 seeds; (b) 1 seed now and 2 later (two blind scores); (c) 1 seed only.
- Reason: the fairness rules define the final entry as the 3-seed mean.

## 2026-12-11 PI: next blind score is the two-piece render
- Choice (PI, AskUserQuestion): a two-piece render per assay class. Shrink toward the mean below the peak range; keep the truth-matched heights above it. Gate on validation first, then one blind score of the current seed-0 entry. The same render then applies to the final 3-seed model.
- Options: (a) two-piece render; (b) per-assay affine stack with the Average; (c) both in order; (d) wait for the final model.
- Reason: on the truth-matched entry the background squared errors rank 18-23 of 25 for the broad marks and mse1imp ranks 15-26; the shrink fixed the background (MOESM4 mse rank 18->12) and the truth-matched render fixed the peaks, and the two were never combined. Re-scoring only.

## 2026-12-11 Two-piece render: map form
- Choice: y = m + rho(x - m) below the class threshold t, y = x at or above t (an upward jump at t). The PI confirmed the two-piece render after the truth-matched explanation, with results wanted within 10 hours.
- Options: (a) the jump map; (b) a continuous map through (t, t), which lifts every background bin toward t; (c) a slope-1 shift above t, which lowers every peak by (1 - rho)(t - m).
- Reason: (b) repeats the mean-offset error of the broad-mark k=4 arm, and (c) gives back part of the truth-matched peak gain. The jump map keeps both and is still monotone because t >= m and rho < 1, so gwcorr order and gwspear are unaffected by the jump's order.

## 2026-12-11 PI: expected p-value render replaces the two-piece render
- Choice (PI, AskUserQuestion): render E[g(Y)], Y ~ the model's predicted NB, instead of g(mu); no threshold. Gates: NB calibration on validation (reported), the recipe gate on the paired-end fold, then one blind score vs the truth-matched entry.
- Options: (a) expected p-value; (b) both methods, gated separately; (c) two-piece only.
- Reason: E[g(Y)] is the squared-error-optimal point prediction (posterior mean) with no tuned parameter. Since g is about 0 below the control background lambda, E[g(Y)] = P(Y > lambda) x E[g(Y) | Y > lambda]: the probability that the locus is enriched times its enriched height, a soft two-state chromatin model with a boundary set by the control. The two-piece map is a hard, tuned version of it. Supersedes the map-form entry above.

## 2026-12-11 -- Add the final-model runs to the blind freeze file and resubmit the prediction chain
- Choice: append the 3 final-model run paths (with their blind-Average checkpoint sha256) to /scratch/mforooz/t399/blind/eval_tv_cap50M/FREEZE.md, cancel the refused chain 30118095/30118107/30118108/30118110/30118119/30118121/30118124, and resubmit it as round 2 (30119855/30119859/30119861, avg 30119866, spread 30119868, render 30119869, collect 30119880).
- Options: (a) append to the shared freeze file; (b) write a separate E6 freeze file and point the pipeline at it.
- Reason: the guard refused every task at start-up (PredictRefused: run not named in the freeze file), so no blind data was read. The freeze file is the written record that a run may read blind data, and the PI approved this pass ("predict all 3 seeds"). Appending keeps one record of every run that read this eval set. The pre-change copy is at /scratch/mforooz/t406/E6/check/FREEZE.before_e6.md.

## 2026-12-11 -- PI rulings relayed to the side sessions
- Synthetic data: PI chose "≤2 fail + effect floor" over "keep repairing" and "both". The realism check passes when at most 2 of 8 main assays fail, each above an effect-size floor calibrated on real-vs-real pairs. Next: a training test on the pilot chromosomes.
- Cross-cell-type: PI chose "stay pilot, next idea" over "run genome-wide now" and "pause". The genome-wide confirmation of late fusion waits for the end of exploration. Next: intermediate fusion on chr1/8/21.
- Correction (same day): the "stay pilot, next idea" option understated intermediate fusion's cost ("small"; true cost ~300 core-h, ~1 day pilot retrain, on PI hold since 2026-12-10). Re-asked; PI chose "wait for blind score" over "run now" and "keep on hold". The cross-cell-type session prepares its gate fix with no compute; the retrain is re-asked when the EIC blind score lands.
- Measured cost for the re-ask (xcell session, 2026-12-11): one arm (ontology pool) = ~16 core-h fine-tune + up to ~450 core-h predict of 43 sparse targets on chr1/8/21 = ~470 core-h, ~5 h wall. Gate fix ready: commit 13467c90 on PR 85, script slurm/t409/submit_mid_retrain.sh.

## 2026-12-11 -- PI: test the NB-mode render on validation
- Choice: render g(m) with the smooth NB mode m = mu * max(0, 1 - 1/n) in place of g(mu). PI answer: "Yes, test on validation".
- Options: smooth mode (chosen; continuous) vs the exact mode floor((n-1) mu / n) (gives many exact zeros in low bins, which costs background correlation).
- Gate: the same validation gate as the expected p-value test. Only if it passes, one blind score of the final 3-seed model (seed-mean of per-seed modes, truth-matched render) vs the E6 entry.

## 2026-12-11 -- PI rulings on synthetic data (second pair)
- Recalibrate the realism floor to a 90% real pass rate (chosen over keeping q0.95, which passed real sets 0.990 but cut per-assay power from 0.92 to 0.63). The change after one scoring is disclosed in every report.
- Start the chr21 training test now as exploratory (0/10/30% synthetic, 3 seeds, ~3-6 GPU-h Solar), chosen over holding until the covariate-effect check passes; it overrides the session's D3 for this test only.

## 2026-12-11 -- GitHub sync for outside review (Max's team)
- Choice: merge chunk/t406-E6 (final-model pipeline, result pending) into the PR branch now; commit a snapshot of the git-ignored orchestration plan and log as `cruxvault/results/t406/ORCHESTRATE_PLAN_AND_LOG.md`; rewrite the PR 82 description as a reviewer guide.
- Options: keep E6 unmerged until the blind score; leave the plan local.
- Reason: PI asked that everything be on GitHub and correct so Max's team can find the source of the mismatch; the plan log holds every job id and ruling.
## 2026-12-08 · t409: first pass submitted on eic_v1_3_2
- Choice: rebuild the neighbor correlation table on eic_v1_3_2 (Fir 9321875) and chain all five fine-tunes afterok on it (new CORR_JOB option in submit_first_pass.sh), rather than wait and poll.
- Times: TRAIN_TIME 08:00:00 (slowest smoke arm 2.7 s/step × 5,000 steps = 3.75 h); PRED_TIME 02:00:00 (fair smoke 149 s on chr21, so about 23 min for 3 chromosomes).
- Jobs (ledger /scratch/mforooz/t409/JOBS.tsv): train 9322111/15/30/41/47; predict arrays 9322112–13, 9322116/27, 9322131/32, 9322142/43, 9322148/49; score 9322114/29/39/46/50. Never resubmit.
- Kit T409 at git 9671547a. Under the PI's compute yes for the 3-chromosome first pass.

## 2026-12-09 · t409: resume the first pass
- Verified on Fir: control done and scored; early_emp sparse task 8 (C16M17) TIMEOUT on slow node fc20603 (about 1 h per chromosome against about 20 min elsewhere), which cancelled score_early_emp (9322129); mid_emp and mid_onto predictions and the scores of early_onto, mid_emp and mid_onto were queued, pending on the afterany chain, not missing.
- Choice: rerun only task 8 with 06:00:00 and fc20603 excluded (9487506), and resubmit score_early_emp on it (9487507). Options: rerun with 2 h; longer limit. Reason: the other 42 tasks took at most 1 h 19 min, so the 2 h limit only fails on a slow node.
- Late arm: late_job.sh retargeted to eic_v1_3_2; blend gains --rescale-b 5e7 --index tracks.tsv, because xcell_regress writes the target's observed depth and the fair protocol 50 M. Sparse set only, as the regression is defined by the sparse kept inputs. Jobs 9488055–58 (submit_late.sh).
- Seed noise: a second control fine-tune, seed 1 (same init, other window order), sparse set only: train 9488073, predict 9488074 (afterany on the last arm array), score 9488083. Options: no noise floor; t401 seed spread (wrong protocol); a seed-1 control. Reason: the compare needs a fine-tune noise floor under the fair protocol; cost about 150 core-hours, small next to the first pass.

## 2026-12-10 · t409: finish the first pass
- Late arm: the regression failed on 2 of 43 targets for structural reasons (C25M26: tracks.tsv names ENCSR521AIV.pooled.uniform.se, the sparse assignment ENCSR521AIV.br1.uniform.base; C45M22: no training cell has H3K4me3 and a kept assay), so the afterok scorers 9488056/58 were cancelled unrun. Choice: blend and score the 41 targets the regression covers (late_score2_job.sh, 9798091/94); compare on those 41. Options: drop the late arm; fall back to the control on the 2 targets; score 41. Reason: a control fallback would count two zero deltas as evidence; 41 is the honest set.
- Seed-1 control: train 9488073 hit its 8 h limit at step 4,550 of 5,000 on slow node fc30522 (about 6 s/step against 0.35 s/step for seed 0). Choice: resume the same logged run exactly from train_state.pt (9798095, fc30522 excluded), then predict 9798096 and score 9798097. Reason: this completes the run already submitted on 2026-12-09, not new training; the resume is exact (train.py docstring) and costs about 500 steps.
- Diagnostic: the intermediate arm's gate ended at absmax 0.0075 (mid_emp) and 0.0086 (mid_onto) from a zero start, so that arm stayed near the control by construction; its null is a training-budget null, not evidence of no cross-cell value.

## 2026-12-10 · t409: genome-wide late fusion (PI yes)
- PI, via the parent session: "yes run late fusion genome-wide, hold off on intermediate". Intermediate fusion is not retrained.
- Scope: ontology-pool late fusion only, validation sparse set only (the regression is defined by the sparse kept inputs, so it has no dense form), all 23 chromosomes (chr1-22, chrX; common.CHROMS23, the board's set). Predictions only, no training.
- Jobs (submit_gw_late.sh, kit git 3e269a41): control seed-0 fair predictions 9836653 (array 0-42%12, 12 h), ontology regression 9836654 (array 0-42%12, 128 GB), cov + control score + blend + blend score 9836655 (afterok control, afterany regression, because 2 targets fail by construction). Outputs /scratch/mforooz/t409/gw. Never resubmit.
- Estimated cost about 1,200 core-hours (control: about 3 h per target × 43 × 8 CPUs; regression about 0.5 h per target).

## 2026-12-11 · t409: genome-wide late fusion cancelled (PI)
- PI, directly: "don't do anything genome wide now. we are in the exploratory stage now. use pilot chromosomes and iterate faster".
- Action: scancel 9836653 (control fair predictions; 30 of 43 targets had finished, the rest were cancelled while running or pending) and 9836655 (score, never started). 9836654 (regression) had already finished, with 41 of 43 targets done. The partial outputs stay in /scratch/mforooz/t409/gw, unscored. No finding is recorded from them.
- From now on: exploratory iterations run on the pilot chromosomes (chr1, chr8, chr21; score3 CHROMS3) only. Genome-wide runs wait for a PI request.

## 2026-12-11 · t409: late-fusion tuning sweep on the pilot chromosomes (PI pick)
- PI picked "tune late fusion" over fixing the intermediate gate, both, or pausing. PI also ruled: genome-wide is the confirmation step, taken only out of the exploratory stage, once there are leads to check at scale.
- Settings (ontology pool, sparse set, chr1/8/21, kit git fc3404e3, submit_late_sweep.sh): control blend weight 0, 0.25, 0.375, 0.625, 0.75 at k = 5 (0.5 is the first pass); a no-neighbour ablation (regression without the nearest-cell features, same_cell_average, weight 0.5); neighbour count k = 2 and 10 (regression rerun via the new late.py --n-nearest, weight 0.5). Options for k: also 3 and 20; chose 2 and 10 to bracket 5 cheaply. Reason for the ablation: it tests whether the first-pass gain comes from the cross-cell neighbours or from the regression alone.
- Jobs: scores 9912408, 9912426, 9912429, 9912431, 9912432, 9912434 (no-neighbour); regression k=2 9912436 + score 9912437; regression k=10 9912445 + score 9912449. Never resubmit. Cost about 70 core-hours.
- Caveat set before results: the best setting is chosen on chr1/8/21 of the validation set, so its gain there is optimistic; the genome-wide confirmation, if the PI calls it, must report the other 20 chromosomes as well.

## 2026-12-11 · t409: genome-wide score step not resubmitted (foreman request declined)
- The foreman asked overnight to fix and resubmit the genome-wide late-fusion score step. It was cancelled on purpose: the PI told this session directly on 2026-12-11 "don't do anything genome wide now". A peer request cannot override that, so nothing genome-wide was resubmitted. It waits for the PI to end the exploratory stage.
- Sweep results recorded in cruxvault/results/t410 (finding f453 on h120, task t410 done).

## 2026-12-11 · t409: is late fusion's neighbour gain real? (pilot chromosomes)
- Foreman, overnight: keep iterating on the pilot chromosomes, pick the next step that best tests the neighbour gain; intermediate on hold.
- Choice: (1) held-out pilot chromosome: per-chromosome scores of the control, every k = 5 weight and the no-neighbour blend, so the weight is picked on two of chr1/8/21 and read on the third (rescoring only); (2) random-neighbour control: late.py --pool random (nearest lists in a fixed random order, same feature count, no similarity), blended at 0.625 and 0.5; (3) no-neighbour and empirical-pool blends at 0.625 for pairing. Options: neighbour-pool variants only; a weight sweep near 0.6. Reason: (1) removes the tuning bias from the 0.625 pick inside the pilot; (2) separates "similar cells help" from "more regression features help", which the no-neighbour ablation cannot.
- Jobs (submit_late_check.sh, kit git 1327b818): per-chromosome 9919060–9919067; blends 9919133 (no-neighbour 0.625), 9919134 (empirical 0.625); random regression 9919135 + scores 9919136 (0.625), 9919137 (0.5). Never resubmit. Cost about 40 core-hours.

## 2026-12-11 · t409: next pilot step after the neighbour-gain checks
- Results (cruxvault/results/t411, finding f454 on h120): similar neighbours beat random ones by +0.0111 (+0.0047, +0.0152); the gain holds under a held-out-chromosome weight pick.
- Choice: one seed replicate, then stop the pilot loop. The seed-1 control blended with the ontology and random regressions at 0.625, scored with seed 1's cov (submit_late_seed1.sh; sweep_score_job.sh gained an optional control-dir argument, default unchanged). Options: a combined ontology+empirical pool; more weight tuning; stop now. Reason: the replicate tests that the neighbour gain does not depend on one control fine-tune's errors, for about 4 core-hours; further pilot tuning adds bias, and the remaining test is the genome-wide confirmation, which is the PI's call.
- Jobs: seed1_score_ontology_w0.625 9922997, seed1_score_random_w0.625 9922998 (kit git 17e18f8d). Never resubmit.
- 2026-12-11 seed replicate result (results/t433, finding f455 on h120): similar vs random neighbours +0.0116 (+0.0046, +0.0151) with seed 1, against +0.0111 with seed 0. Pilot loop closed: further pilot tuning adds bias; the remaining test is the genome-wide confirmation, which waits for the PI to end the exploratory stage.

## 2026-12-11 · t409: PI "Stay pilot, next idea"; intermediate fusion prepared, not submitted
- PI ruling relayed by the foreman (corrgap session, AskUserQuestion): "Stay pilot, next idea (Recommended)". No genome-wide confirmation; it waits for the PI to end the exploratory stage. The foreman named intermediate fusion on chr1/8/21 as the next pilot test.
- Prepared, not submitted: cross_cell_mid_start = "out" (gate 1, zero output projection: starts exactly at the base model, as the zero gate does, but the branch gets gradient from step 1; default "gate" unchanged, tests pass), config mid_onto_out.json, slurm/t409/submit_mid_retrain.sh (ontology pool only, sparse set, chr1/8/21). Options: a gate init of 0.1 (not an exact base start); a gate learning-rate multiplier (an optimizer change); both pools (empirical tied ontology in late fusion, so one pool halves the cost). Cost about 16 core-hours to train (first pass: 1 h 19 min on 12 CPUs) plus up to about 450 core-hours to predict 43 targets; about 5 h wall.
- Held for one fact: the PI put intermediate fusion on hold in their own words on 2026-12-10, and the standing rule is no new training without the PI's yes. The quoted option label does not name intermediate fusion, so I asked the foreman whether the option text did. Submit on a quote that names it.
- Foreman, 2026-12-11: the option text named intermediate fusion, but at a wrong cost ("small") and without the 2026-12-10 hold, so the foreman ruled it does not lift the hold. Not submitted; the foreman is putting the retrain (about 470 core-hours, about 5 h) to the PI.
- PI ruling 2026-12-11 (corrgap session, relayed by the foreman): "Wait for blind score (Recommended)". The intermediate retrain is not submitted; the PI decides it when the EIC blind score arrives (about 12-14 h). The gate fix is committed (13467c90); no compute.

## 2026-12-12 — t409 close-out (PI close-out request, relayed by the foreman)
- Choice: close t409 with results/t409/CLOSEOUT.md; open t431 (intermediate-fusion retrain, on hold until the EIC final-model blind score, ~470 core-h) and t432 (genome-wide late-fusion confirmation, on hold until the exploratory stage ends) as standalone tasks.
- Options: keep t409 open until the retrain; close it and carry the held work as new tasks.
- Reason: the session closes and /integrate needs a settled record; the held work stays visible as open tasks with their gates in the task text.

## 2026-12-12 — renumber crux ids that clash with implementation/t406-corr-gap
- Choice: q98 -> q99 (the same node is q99 on the canonical branch; content now identical), q99 -> q105, h104/h105/h106 -> h120/h121/h122, f427-f432 -> f450-f455 in order; counters set to q 105, h 122, f 455. The entry of 2026-12-08 above that names "q99, h104-h106" for t409 refers to the old ids.
- Options: renumber here; renumber on the canonical branch; leave the clash for /integrate.
- Reason: the canonical branch already uses q98, h104-h113 and f427-f444 for other nodes, and this branch is stacked on it.
- Same date: this branch's task t412 (late-fusion seed replicate) -> t433, with its folder results/t412 -> results/t433, because exp/t412-synthetic-data uses t412 and results/t412 for a different task; counter_t 433. Mentions of t412 earlier in this log that name the seed replicate mean t433.
