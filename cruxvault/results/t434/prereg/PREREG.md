# t434 registration of blind looks

This file is append-only. Each look gets one dated section, written by
`python -m tools.t434.prereg register` before its score exists. A look is one scoring of one blind
board (MOESM2 or MOESM4). The protocol is the PI's "follow Max" choice: (1) each look is registered,
committed and pushed to `origin/exp/t434-final-recipe` before its jobs are submitted, (2) each
change of recipe is a dated amendment, (3) every look is disclosed. There is no cap on the number
of looks. `LOOKS.tsv` holds one row per look. `python -m tools.t434.prereg gate --look ID` must
exit 0 before any blind job is submitted. `python -m tools.t434.prereg count` gives the number of
looks spent.

## 2026-12-13 looks spent before this registry (t406)

The blind-gap task t406 spent 6 looks (3 entries, each scored on both boards). They predate this
registry, so their `prereg_commit` is `legacy`. Their `date_utc` is the time of the commit that first
recorded the result (`git log --diff-filter=A` of each `BLIND.md`), not the scoring time. Model:
t401 seed 0, Nibi. Positions are of 26 entries, scope `all_published`, from each `board_stats.tsv`.

| look | entry | MOESM2 | MOESM4 | record |
|---|---|---|---|---|
| `t406_fair_moesm2`, `t406_fair_moesm4` | fair protocol | 16 | 15 | `cruxvault/results/t406/fair/blind/BLIND.md` |
| `t406_fair_shrink_moesm2`, `t406_fair_shrink_moesm4` | fair protocol plus shrink | 16 | 15 | `cruxvault/results/t406/shrink_blind/BLIND.md` |
| `t406_truthmatched_moesm2`, `t406_truthmatched_moesm4` | truth-matched render | 11 | 9 | `cruxvault/results/t406/truthmatched/BLIND.md` |

Looks spent before t406 are not in this registry. `cruxvault/results/t406/fair/blind/BLIND.md`
cites an earlier t399 entry with own covariates (position 17 on both boards).
