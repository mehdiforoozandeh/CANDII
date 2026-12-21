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

## 2026-12-02 -- t399, Epi4D pilot reruns on Solar cs-venus-03

| choice | options | reason |
|---|---|---|
| Paired-end bam2ta runs with the pipeline's default out_dir (cwd = the arm's `ta/` dir), not `--out-dir` | default out_dir; patch the image's script; write our own PE bam2ta | chip-seq-pipeline v2.2.2 `bam2ta_pe` calls `samtools_name_sort(bam, nth, out_dir)`, so a non-empty `--out-dir` lands in `mem_gb` and crashes. chip.wdl calls it with the default `''`, so the default reproduces ENCODE exactly and leaves the image untouched. All 11 paired-end preps had failed on this. |
| Accept a filter failure only at its last step (index of the copied raw input BAM), when the PBC QC already exists; finish the script's temp cleanup ourselves | accept; re-sort the raw BAM first; drop the experiments | Two ENCODE DNase-seq BAMs (ENCSR175OHT, ENCSR006XED) cannot be indexed ("NO_COOR reads not in a single block at the end"). That index only feeds temp cleanup; every output was written before it. Re-sorting would change the input bytes for nothing. |
| Resubmitted builds ask 48G (ENCSR000AMH and ENCSR055XHN 64G; 055XHN build 489491 was OOM-killed at 16G after 6 h 40 min, resubmitted as 490584), was 16G | raise memory; lower `--ctl-subsample` | ENCSR000AMH's build was OOM-killed in the pipeline's control subsample (`shuf -n 200000000`, which holds the control in memory). Lowering the subsample would change ENCODE's control; memory is cheap on the lab node. |
| Cancel the 14 jobs stuck on DependencyNeverSatisfied and resubmit the failed chain (preps 489995-490006, builds 490007-490019, PE-to-SE 490020-490021) | resubmit; leave them | Slurm never releases or kills them; the ids are in `cruxvault/results/t399/pilot/jobids.txt`. |
- 2026-12-03, t399 pilot: the ENCSR000AMI build (489488) ran out of memory at 16G after 17 h 47 min, inside the gate-only MACS2 call (all count views were already written). Options: resubmit at 64G; switch the gate to `macs2 pileup`; drop AMI from gate (b). Chose a single resubmit at 64G, 1-12:00 (492380), because gate (b) was fixed before results as "every experiment, same MACS2 callpeak treat_pileup"; changing the method after a failure would loosen a pre-registered gate. The build resumes and skips finished views.

## 2026-12-04 -- Epi4D replan: decision record moved to the spec folder
- The PI walked 17 forks of the 2-week Epi4D build (scope, cap, views, sources, gates, clusters, rollout, groups, split). The full record, with options and reasons, is `cruxvault/INSTRUCTIONS/BigDataSet-Dec01/DECISIONS.md`. Agent decisions A1-A3 are logged there too.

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
## 2026-12-13 -- EIC blind entries may use each blind experiment's recorded processing (PI ruling)
- PI ruling, agreed with Max: an EIC blind entry may use each blind experiment's recorded processing metadata (run type, depth, fragment length, deduplication, read length). Reason: the organizers would have released these covariates to any entrant who asked; they were unpublished only because no one thought them important.
- This replaces the t406 fair-protocol rule "no target's own metadata" (`tools/t406/fair_protocol.py`, class-typical covariates). The other fairness rules stand: EIC data only (plus augmentation and synthetic data), choose on validation, one blind score per passing fix.

## 2026-12-21 -- Epi4D ENCODE step, Fir download pool speed-up (encode agent, foreman request)
| choice | options | reason |
|---|---|---|
| Staged-bytes cap 4.5 TB for every new fetch task; waiting fetch tasks replaced | keep 2.5 TB; 4.5 TB | Foreman order; the 1.5 TB-free rule still binds. |
| curl resumes at the byte offset (`-C -`); restart from byte 0 only on curl 33 or 36 | restart every failed transfer from 0; resume | ENCODE (S3) and IHEC both answered a range request with HTTP 206 on 2026-12-21; a 4 s cut-off test file resumed and passed md5. The 9,310 curl (18) lines had each restarted a whole file. |
| One fetch task runs 4 units at once (2 cores); top-up holds 50 such tasks | more 1-unit tasks; multi-unit tasks | The rate grows with streams in flight (about 0.3 MB/s each) and 1-core tasks wait on priority. |
| Count pool throttle up to 150; 50 more 12-core count tasks; pending count tasks get Nice 500 | same count pool; more | 45 units/h needs about 90 to 100 count tasks; Nice keeps downloads first in our queue. |

## 2026-12-20 -- Epi4D build step C1 (catalogue, split redraw)

| choice | options | reason |
|---|---|---|
| Redraw from the R6 per-experiment table plus Max's dates table, after asserting that the R6 scope and cap are reproduced exactly | rerun three_source_split.py from the raw survey, GEO dates and experimentList | Same rules and code (contrast_cap copied verbatim); the assert proves the inputs equal R6; minutes instead of re-fetching 390 MB |
| Removals (row al, Mint-ChIP-seq, leaks) leave the pool before scope and cap are applied again, so a capped group can refill and a state can fall below scope | remove after the cap (no refill) | VISION section 4: "the build plan applies the drop before it redraws the split, so the redraw applies the scope rule" |
| Leak joins: ENCODE accession join (EpiATLAS through the survey read-set component) and GEO sample join (ChIP-Atlas), against Enformer and Borzoi targets; a validation or test hit leaves the pool | flag only | A hit is not prospective (VISION section 12); there were 0 hits, so the choice changed nothing |
| ChIP-Atlas records no control per ChIP experiment (peaks are called with no control). A ChIP track's input control and a control's d source are paired inside the exact cell state: same layout, then nearest read length, then nearest SRX number, then smaller id | median d of the state; no pairing | Ruling 30 says "its ChIP experiment" (singular); agent row k already ties controls to states by exact match |
