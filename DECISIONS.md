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
