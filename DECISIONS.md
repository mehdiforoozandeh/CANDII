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

## 2026-12-08 -- PI ruling: what training data is fair against the EIC entrants
- Ruling (PI): miniCANDI trains on the original EIC dataset only. No new experiments, biosamples or donors may be added. Reprocessing, modification, augmentation and synthetic counterfactual generation of the EIC data are fair game. Inputs are counts, not signal p-values.
- Consequence: the option of adding 100 bp paired-end source experiments is dropped.
- Also ruled: (1) audit our protocol against the EIC paper and its supplements, step by step; (2) explore synthetic training data (built from scratch with biology and covariate priors), in its own session on Solar, with a fast loop from idea to result.

## 2026-12-08 -- Synthetic training data (t412): set-up decisions
| decision | options | reason | date |
|---|---|---|---|
| PI ruling: copy the chr1, chr8, chr21 subset of every non-blind measurement of eic_v1_3_1 (base rows and all augmented views: depth, mapq, nodedup, se, crop, abproxy) to Solar, with pseudoreplicate halves, Average and genome for those chromosomes (~24 GB) | 3-chromosome subset; chr21 only; no data on Solar | PI: the data ladder (original, augmented, synthetic) must all be tested on Solar | 2026-12-08 |
| The fast loop trains and scores on chr1, chr8, chr21 only | these three; genome-wide; chr21 only | they are the chromosomes of the covariate counterfactual test, so its blind-setup arm is directly comparable; EIC splits by track, not by locus, so training and scoring on the same chromosomes is fair | 2026-12-08 |
| Branch exp/t412-synthetic-data is based on implementation/t406-corr-gap, and its PR targets that branch | origin/main; t406 branch | the fast loop reuses tools/t406 (sparse set, counterfactual arms), which is not on main; same pattern as PR 85 | 2026-12-08 |
| crux id counters were raised (q 103, h 109, t 411, f 440) before new nodes were opened | raise; leave | sibling branches already hold q99, h106, f426, t409, and the local counter (h 102) was below an existing h103 | 2026-12-08 |
| Copy route to Solar: stage the subset on Fir /scratch/mforooz/t412/subset, then the PI runs one interactive rsync on the Solar head node that pulls from Fir (one Duo push) | laptop relay; Solar pull with PI's Duo; Globus Connect Personal on Solar | Fir cannot open Solar port 24 (no SFU VPN); Solar reaches Fir port 22; datasets never transit the laptop; GCP would be a new install | 2026-12-08 |
| Covariate priors are measured on in_eic = train rows only | train only; train + val | priors measured on validation targets would leak validation truth into synthetic training data and void the validation metric | 2026-12-08 |
| Four parallel builders: Fir subset staging, covariate-effect study (Fir), generator code, Solar fast-loop harness | serial; parallel | the parts touch disjoint files and only meet at the data layout, fixed in advance (/project/compbio-lab/mfa76/t412/data) | 2026-12-08 |
| PI (relayed by the parent session): "v3" EIC data may move to Solar. The subset stages eic_v1_3_1 (v3 with the t403 fix; its counts_path already points at the extended-read counts) plus the fragment-length table e2/eic_v1_fraglen.tsv, with sha256 for every file | eic_v1_3; eic_v1_3_1 | eic_v1_3_1 differs only in the t403 rows, and main's dataset refuses the eic_v1_3 Average (DECISIONS 2026-12-08); a direct cluster-to-cluster push is impossible (Fir cannot reach Solar), so the Solar-side pull stays | 2026-12-08 |
| PI allowed Fable 5.2 for subagents (relayed 2026-12-08); used only for hard design or judgment work | as stated | PI named the model | 2026-12-08 |
| Adopt the EIC-fair protocol in the fast loop (relayed from the blind-gap session): primary arm predicts each target at its class's training-typical setup (mode/median of train base rows) with depth 50 M; the blind-setup arm stays as a diagnostic only | fair arm primary; blind-setup arm primary | the blind board will be judged under the fair protocol, so blind targets will not ask for unseen setups | 2026-12-08 |
| Add a shifted-setup holdout as a fast-loop eval set: narrow-histone paired-end 100 bp and Snyder-lab training tracks, held out of training in every fast-loop arm with all their views, scored at the fair setup | this holdout; validation only | validation is 41/43 single-end, so it cannot see the blind truth shift; this holdout is the only real data whose truth carries the blind setup | 2026-12-08 |
| New hypothesis h112 (fair-protocol robustness) beside h110 (blind-setup robustness, now a diagnostic) | edit h110; add h112 | h110's expectation was stated before the protocol change and before any evidence; a separate node keeps both readable | 2026-12-08 |
| Staged tables drop ChIP controls no EIC experiment cites and controls without a cell (PI ruling 2026-12-08) | as ruled | PI | 2026-12-08 |
| PI (relayed 2026-12-08): show synthetic data on all three axes. The fast loop reports the existing headline metric for imputation, correction and calibration (taken from the leaderboard and rescoring code, no new metric), and the ablation is original; original+augmented; synthetic; synthetic+augmented; synthetic+augmented+original, 3 seeds each | as asked | PI: the three axes are CANDI's targets; seed spread is the noise floor the quoting rules require | 2026-12-08 |
| Generator v2 after the design review (tools/t412/SYNTHGEN_REVIEW.md): per-view lab/platform effects unless a measured prior fixes the label; smooth log-normal jitter per (cell, assay) and per view; NB size shared across fragment classes; biology controls `shifted` and `single`; blind views carry an empty antibody with probability 0.7 | v1; v2 | v1 made acetyl-family assays exact copies, views differ by read noise only (overconfidence), and fabricated one fixed effect per real lab name | 2026-12-08 |
| Anchoring synthetic element placement to the training Average (`--anchor-average`) runs as its own arm beside the unanchored generator; neither is the default until the fast loop compares them | anchored only; unanchored only; both as arms | the review predicts unanchored synthetic genes conflict with real DNA and the real Average; anchoring reads an aggregate of in_eic = train counts, which fits the fairness ruling as a prior but is less "from scratch" than the PI's definition; the loop result decides, and the PI sees both | 2026-12-08 |
| The shifted-setup holdout is narrowed to the narrow-histone Snyder / paired-end 100 bp experiment ENCSR987PNT (H3K27ac, cell C38) with all its views; Snyder ATAC-seq rows stay in training | all Snyder rows; narrow-histone only | all 4 ATAC-seq experiments are Snyder-lab, so the wider rule removed ATAC from training; the holdout is one experiment and is reported as a single-experiment check | 2026-12-08 |
| Subset staged (Fir job 9295886, 31.08 GB, 2,529 rows, verify passed). Control citation matched by experiment, not row id | experiment; row id | row id would drop 353 of 408 control rows, every view of a cited control included; by experiment drops 130 rows over 21 experiments (20 cell-less, 1 uncited with a cell: ENCSR814EAU) | 2026-12-08 |
| Rebuild the Average over the kept rows (aux/eic_v1_3_1_c3_average.h5) | reuse source Average; rebuild | the source Average sums the dropped controls and the dataset refuses it; 35 of 36 groups are bit-equal to the source | 2026-12-08 |
| Keep the source sha256 column; cut eval regions to chr1/chr8/chr21 (256 -> 35, fit 16 -> 4) | as stated | the source hash keeps the defective-row drop identical to the baseline; off-subset regions would tile absent chromosomes | 2026-12-08 |
| Five sparse targets (C17M29, C23M26, C27M03, C27M13, C27M24) cite a dropped cell-less control; the count-level fast loop does not read the control, so they stay in the count metrics; signal export for them would fail | keep; drop from metrics | the loop's metrics are count-level | 2026-12-08 |
| Fast loop built (tools/t412/fastloop/; decisions table in its README.md): baseline recipe on chr1/chr8/chr21, 160,000 windows (the baseline's budget; ~25-30 min estimated on a 2080 Ti, to be checked on the first real run); headline imputation, correction and calibration terms from the project scorer (onion_eval/score.py) unchanged; fast metric r_mu_obs for arms F (fair, primary), A, B; one job per GPU, 4 in parallel | as built | no tools/minicandi change was needed; the synthetic GPU smoke (Solar job 512248) ran end to end in 140 s | 2026-12-08 |
| The covariate study's mappability-proxy track (Fir features.h5, 257 MB, built from in_eic = train MAPQ-0/base pairs) is added to the staged subset as aux/t412_covstudy_features.h5, with MANIFEST and SHA256SUMS updated | add to the pull; recompute on Solar | the generator needs it on Solar; it is a derived aggregate of training rows, and the pull has not run yet | 2026-12-08 |
| PI 2026-12-08: "handle the data pull command yourself; I give you permission for the whole data move process". The subset streams Fir -> laptop -> Solar as 4 parallel tar pipes over the existing authenticated tunnels (no file on the laptop disk), then sha256sum -c on Solar | Solar-side pull (needs the PI's Duo); laptop stream | the Solar-side pull needs a Duo login only the PI can give; the PI waived the no-transit rule for this move; measured 2.4 MB/s per stream | 2026-12-08 |
| The parent session flagged the laptop relay against the PI's no-transit rule; the stream was stopped (1.3 GB copied) and the PI was asked directly. PI chose "Stream via laptop OK" over running the Solar pull; relay resumed | laptop relay; PI's Solar pull | PI's explicit answer in this session, 2026-12-08 | 2026-12-08 |
| 2026-12-08 | t412: generator variation goes to signal shape | (a) label-only covariate variation, (b) shape variation (peak concentration, extsize smoothing, background) with label-only kept as a control arm | The parent's covariate counterfactual on implementation/t406-corr-gap (44b7becd, cruxvault/results/t406/covcf/COVCF.md) showed the blind setup labels cost only 0.009 gwcorr, so labels alone cannot close the 0.36 vs 0.72 gap. Shape ranges are calibrated from EIC train rows only. |
| 2026-12-08 | t412: run the ablation on the calibrated sets with known gate misses | (a) fix broad-mark domains, GC slope and the cross-assay table first, (b) run iteration 1 now and fix in iteration 2 | Most per-assay checks pass, and the shape spread reaches 0.7 of measured. A learning signal from iteration 1 tells us which miss matters. The misses are listed in SYNTHGEN.md and will be reported with the results. The sets will be regenerated on Solar once the relay delivers tables/ and genome/, and checked against the Fir reference hashes. |
| 2026-12-08 | t412: exclude the PI's paired-end hold-out fold (15 experiments) everywhere | (a) exclude from training tables only, (b) exclude from training tables, the anchor Average and the prior calibration | The PI ruling (logged on implementation/t406-corr-gap from 2bae770e) makes the fold a second selector. Priors or an anchor fitted on those experiments would leak their extsize and peak shape into every synthetic arm. The calibrated sets of 9bdf934b are superseded; regeneration waits for the parent's exact list. |
| 2026-12-08 | t412: add 1-100 kb domains for broad marks in the same regeneration | (a) leave the miss for iteration 2, (b) fix now | The sets must be regenerated anyway, and the parent's rank-loss attribution shows H3K27me3 and H3K9me3 cost the most blind rank. H3K36me3 autocorrelation was 8.5 vs 56 bins. |
| 2026-12-08 | t412: the fold list is fixed; prior weakening recorded | (a) keep ENCSR987PNT in the peak-concentration and extsize priors, (b) drop it | The PI fold (origin/implementation/t406-corr-gap f34b078e, cruxvault/results/t406/pefold/HOLDOUT_EXPERIMENTS.txt; copy at tools/t412/pefold_holdout.txt, ids in pefold_exclude.txt) holds out 15 experiments. Dropping ENCSR987PNT removes the single +4 SD peak-concentration outlier and the extsize 402 bp tail point, so the upper tail of both priors is now set by the remaining rows only. H3F3A has no training track left, so the generator draws its shape from the family prior. |
| 2026-12-08 | t412: data on Solar verified; baseline submitted | - | sha256sum -c over SHA256SUMS passed on Solar (job 512628, EXIT 0). Baseline original_aug on eic_v1_3_2_c3, seeds 0-2: Solar jobs 512629-512631. Never resubmit them. |
| 2026-12-09 | t412: fast-loop walltime 1:30 -> 4:00 | (a) cut the scored set, (b) raise the limit and time each step | Jobs 512629-512631 trained in 25-26 min each (160k windows; checkpoints and DONE are on disk), then hit the 1:30 limit inside the headline scorer without logging a step. The resumed jobs skip training (DONE) and time the scorer; the scored set will be cut only if one scoring pass is above 30 min. |
