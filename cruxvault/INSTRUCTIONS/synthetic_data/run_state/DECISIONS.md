# Decisions in force

One row per decision. Superseded rows stay, with Status `superseded by <id>`. Cap: 10 KB.
Provenance: PI, agent proposal approved, agent (code-level or supplementary only).

| ID | Decision | Source (verbatim or file:line) | Provenance | Supersedes | Status |
|---|---|---|---|---|---|
| D1 | Ground truth = per-assay training Average (fold-free xpe file), eta = A/mean(A); nothing cell-type specific | pi/redirect_2026-12-10.md; pi/idea.md:3,7,15 | PI | planted-biology generator v1-v3 | in force |
| D2 | Framework fixed (Average -> one science-based transform per covariate -> random sampling); details are the agent's to research and optimize | pi/direction_2026-12-10.md, earlier rulings | PI | | in force |
| D3 | Quality first: train CANDI only after the generator passes realism QC; iterate the generator until it passes | pi/direction_2026-12-10.md:3; earlier rulings | PI | repo DECISIONS 2026-12-10 "train before the realism gate passes" | in force |
| D4 | A covariate transform is wired only if it beats both identity and a fair random transform on held-out real pairs (95% CI lower bound > 0); log-ratio metrics need a depth-matched null | results/t412_covfx/SUMMARY.md; tools/t412/covfx/common.py | agent | | in force |
| D5 | Wired in v5: depth (nested thinning), read length (map slope), MAPQ (k-scaled "calibrated" set), dedup (P=40 cap); library spread prior only. Not wired: lab/platform, library transform, run type | repo DECISIONS.md 2026-12-10 rows; results/t412_covfx/SUMMARY.md | agent | | in force |
| D6 | Training bar for any synthetic set: beat the label-only control at share 0.1 (+0.032 [+0.019,+0.043] hold-out, 6 seeds) on hold-out and val | results/t412_share01_control; repo DECISIONS.md 2026-12-10 | agent | original_aug as bar | in force |
| D7 | Hard constraints: EIC-fair data only; PE-fold experiments (tools/t412/pefold_exclude.txt) excluded everywhere; never score the blind board; never merge to main; Solar compute via Slurm only; no new dependency without asking | CLAUDE.md, memory eic-fair-training-data, PI 2026-12-08 | PI | | in force |
| D8 | Run state lives in cruxvault/INSTRUCTIONS/synthetic_data/run_state (.longrun is a symlink to it); PI texts in pi/ are protected | pi/direction_2026-12-10.md:21 | agent | | in force |
| D9 | Figures are drawn as SVG by a standard-library renderer from numpy-computed JSON (no matplotlib on Solar or local) | C12 retry, .orchestrate/plan.md | agent | | in force |
