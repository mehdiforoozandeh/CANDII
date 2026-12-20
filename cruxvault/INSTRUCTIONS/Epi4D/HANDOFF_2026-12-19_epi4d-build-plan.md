# Handoff: write the Epi4D build plan

Written 2026-12-19. Every path below was listed on disk, and every commit and branch was read from git, in the turn that wrote this file.

Repo root (call it REPO): `/Users/mforooz/Desktop/research/libbrechteam@sfu/CANDII`
Epi4D folder (call it E): `REPO/cruxvault/INSTRUCTIONS/Epi4D`

## 1. Goal

Write `E/BUILD_PLAN.md`: the plan to build the Epi4D dataset that `E/VISION.md` fixes. Do not execute any build step.

The PI's words (2026-12-18): the plan covers "where to build it, which clusters (nibi, fir, or solar, or parallelize across all of them and then merge them)", and it needs "checkpoints and time estimates and verification steps, quality control". Order set by PI ruling 23: VISION.md final, then the build plan, then execution.

## 2. Read these first, in order

1. `E/VISION.md`. The final vision. Section 14 holds "Requirements on the build plan" (items a to g) and the table of measured rates. Section 7 holds "Known limits of the recipe". Section 10 holds costs.
2. `E/DECISIONS.md`. PI rulings 1 to 30 and agent decisions a to ao. A ruling wins over any other text.
3. `E/conversion_check/METHODS.md`, section 3. The frozen ChIP-Atlas conversion recipe, step by step (revision of 2026-12-19).
4. `E/conversion_check/MATEFIX.md`, `SOURCE_DETECTION.md`, `FRESH.md`, `FRESH2.md`, `FRAGLEN.md`, `DIAGNOSIS.md`, `HELDOUT_CAONLY.md`, `REPORT.md`. The evidence behind the recipe; read the summary section of each, and the cost sections of FRESH.md and FRAGLEN.md.
5. `E/evidence/R7_fastq_alignment_timing.md` (alignment timing on Fir), `R4_costs.md`, `R6_three_source_split.md` (the split rules and counts), `R1_chipatlas.md`.
6. `E/Epi4D_vision_deck.pdf`. The 41-slide deck of the vision; slide 29 lists the known limits and the gates.
7. `REPO/cruxvault/INSTRUCTIONS/BigDataSet-Dec01/` (`SPEC.md`, `PLAN.md`, `DESIGN.md`, `HANDOFF_2026-12-04_epi4d-build.md`). The earlier build effort, written before VISION.md. Where it disagrees with VISION.md, VISION.md wins.
8. `REPO/CLAUDE.md`, `REPO/STORE.md`, `REPO/DATA.md`. Repo rules, the corpus store format, and the input contract.

## 3. Settled decisions: do not reopen

All are in `E/DECISIONS.md`. The ones that shape the build plan:

- Ruling 23 (2026-12-18): no large download, file processing or build step starts before the build plan is written and the PI has it.
- Ruling 22 (2026-12-18): Max Libbrecht approved the plan, on the condition that the ChIP-Atlas conversion recipe is reliable. Ruling 24: the PI confirmed each of the 15 checklist items.
- Three equal sources (ENCODE, EpiATLAS, ChIP-Atlas); split by date (train before 2018-07-12, validation to 2020-01-01, test after); 15 assays plus the input control; cap of 3 with same-donor technical contrast; donor is not a model covariate.
- Count space: the fragment-extended pileup at 25 bp.
- Ruling 17: the 225 ChIP-Atlas ATAC-seq and DNase-seq measurements are aligned from FASTQ.
- Ruling 25: fragment length per ChIP-Atlas experiment by cross-correlation of the first 5 million reads streamed from the sequence archive, with the MACS2 value from the ChIP-Atlas log as fallback.
- Rulings 21 and 26: an anchor set of 300 ChIP-Atlas test experiments also aligned from FASTQ (20 for each of 7 assays, 40 for each of 4), and three-way reporting.
- Ruling 27: the pass rule of the run-type experiment is frozen; the experiment is a step of the build plan.
- Ruling 29 (2026-12-19): the recipe is frozen with the mate-aware paired-end decoder. The build plan must hold: a quality-control score per converted track, a retry rule for failed fragment-length streams, and a pilot of about 100 tracks.
- Ruling 30 (2026-12-19): ChIP-Atlas input controls stay (1,281 kept); a control gets the fragment length of its ChIP experiment; the pilot scores about 10 control pairs with a rule made for controls, fixed before the pilot.
- Ruling 18: the pass rule of the conversion check is frozen. Ruling 20: Mint-ChIP-seq is out of the recipe's scope.
- Agent decision al: the 6 kept tracks with strongly variable read length are dropped. Agent decision an: the split totals were not recomputed for this drop; the build reruns the split.

## 4. Verify yourself before trusting

- Every rate in the table of VISION.md section 14. Each row names its source file; several are from 3 to 6 experiments. The table marks what was not measured (count-track size per measurement; recipe time with the mask and the mate-aware step; download time inside jobs; queue wait at full scale).
- The bigWig mirror size "about 5.2 TB": derived from 34 files that are not a random sample (agent decision ao).
- The state of the earlier build branch `data-acquisition/t405-epi4d-build` (draft pull request mehdiforoozandeh/CANDII#81, last commit read as `f658a0e3`) and its `chunk/t405-C*` branches. They hold build code written against the earlier spec (catalogue, split, canary, wave, consolidation). Check what is reusable with `git log` and `git diff origin/main...origin/data-acquisition/t405-epi4d-build --stat` before you plan new code. I did not review that branch.
- Cluster storage and quotas: run `hpc run <cluster> 'diskusage_report'`. Nibi `/scratch` soft quota is 20 TB (PI, 2026-11-17).
- Where each source's data already lives on each cluster (ENCODE and EpiATLAS BAM files, the EIC data). I did not check this.
- What Max is doing: on Fir, read-only, `/project/def-maxwl/maxwl/epi_imputation/notes_mirror/notes/project_state.md` and the newest sprint report, per `REPO/CLAUDE.md`.
- The conversion recipe code is research code under `E/conversion_check/scripts/` (`recipe.py`, `build_pair.py` with the flag `--mate-aware`, `fraglen_*.py`, `mapq_mask.py`). The stand-alone command line of `recipe.py` does not apply the mate-aware step (MATEFIX.md section 9). A production converter does not exist yet.

## 5. Never do

- Do not start any download, alignment, mirror, conversion at scale, or other build step. The task is the plan only.
- Do not merge into `main` or push to `main`. Do not approve or merge a pull request. Do not post or send anything to Max or anyone else.
- Do not authenticate to a cluster. If a command exits 69, tell the PI to run `hpc up <cluster>`.
- Do not move a dataset to the laptop, and ask before moving any dataset to Solar.
- Do not delete or overwrite anything under `/scratch/mforooz/epi4d_*` on Fir or `/project/compbio-lab/mfa76/epi4d_conversion/` on Solar without asking the PI.
- Do not change `E/VISION.md`, the frozen recipe, or a frozen pass rule. If the plan needs a change there, ask the PI.
- Do not touch `E/zero.md` (the PI's file, untracked) or the uncommitted changes elsewhere in the repo that are not yours.
- No new package or environment change without asking.

## 6. Traps

- Subagents on Opus stopped twice at the 5-hour usage limit while their cluster jobs still ran. Results sat unread for hours. When an agent stops this way, read the result files yourself or resume the agent after the reset.
- A background subagent that waits on cluster jobs notifies "waiting on its own background work" many times. That is not a result.
- A `git push` hung once on an SSL timeout and exited 128; the retry worked. Check `git status -sb` after every push.
- In `python3 - <<'EOF'` scripts, a `%` inside a string breaks `%`-formatting. Build strings with `+`.
- I misread a table once and told the PI "993 controls"; the right count is 1,281. Read table headers before you quote a count.
- Fragment-length streams from the sequence archive failed or stopped early for 7 of 11 experiments in the last round (cause not checked). At full scale this decides the quality of the fragment length; the plan needs the retry rule of requirement (b).
- The conversion check jobs used 40 CPUs and 86 to 96 GB per pair. Production conversion does not run the check and needs far less; do not size the build from the check jobs.
- Fir: request memory in the header at 4000 MB per core; more than 12 parallel torch imports off one virtualenv fail.

## 7. State

- Branch `data-acquisition/t399-epi4d-spec`, last commit `346f9e87`, pushed, in sync with origin. Draft pull request mehdiforoozandeh/CANDII#73. This handoff file is committed after that commit.
- Uncommitted in the Epi4D folder: only `zero.md` (the PI's, leave it).
- No Epi4D cluster job is running (checked on Fir, 2026-12-19).
- Fir, research outputs of the conversion check, about 283 GB under `/scratch/mforooz/`: `epi4d_caonly` 90 G, `epi4d_matefix` 87 G, `epi4d_srcdet` 62 G, `epi4d_fresh` 25 G, `epi4d_fresh2` 19 G, `epi4d_fraglen` 6.8 M. Fir `/scratch` purges files after 60 days. They hold the near-repeat masks and the virtualenv that the recipe scripts use.
- Solar: `/project/compbio-lab/mfa76/epi4d_conversion/` (about 45 GB, development pairs; size not rechecked today).
- Fir, Nibi and Solar tunnels were up at the time of writing.
- The crux vault has untracked question and finding files for this work (`cruxvault/q94*` to `q97*`, `h92*`, `f408*` to `f412*`). They are not committed. Load the `crux` skill before you touch the vault.

## 8. Definition of done

- `E/BUILD_PLAN.md` exists and holds: the step list with dependencies; the cluster for each step, with the reason; storage and file-count budgets per cluster; time and core-hour estimates, each derived from a measured rate with the arithmetic shown; checkpoints with a quality-control check and a stop rule each; the pilot; and how the pieces merge if the build is split over clusters.
- Each of the requirements (a) to (g) of VISION.md section 14 maps to a named step of the plan.
- Every direction fork (for example one cluster or several) was put to the PI as a question with options and a recommendation before it was written in, and the answer is logged in `E/DECISIONS.md`.
- The plan is committed and pushed on a working branch. The PI reviewed it.

## 9. Stop condition and what to report

Stop and ask the PI when a choice changes cost or scope by a large amount, when a needed rate is not measured and a small timing job would measure it, or when the plan needs a change to VISION.md. Stop when the plan is written; do not start execution.

The final report holds: the plan's path, the total time and core-hour and storage estimates per cluster, the checkpoints, the rates that are still not measured, and the decisions that wait on the PI.
