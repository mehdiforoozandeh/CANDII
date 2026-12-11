# Origin of the copied source files

These files are read-only copies from sibling worktrees. The deck build reads the copies, so `crux deck --verify` resolves inside this vault.

| session | worktree | branch | commit | copied paths |
|---|---|---|---|---|
| synthetic training data (PR 86) | `.claude/worktrees/jolly-agnesi-85fd07` | `exp/t412-synthetic-data` | 55801fa612f6f9a73c34e5874aa76d70cb74d2e1 | `synthetic/cruxvault/results/t412_v6_r{1..6}/qc2.json`, `synthetic/cruxvault/results/t412_v6_r7/v6_r7/qc2.json` |
| cross-cell-type context (PR 85) | `.claude/worktrees/busy-dewdney-45aef6` | `exp/t409-cross-cell-context` | d904ce3fb16d96190f46d5f04dfb5291ebb27f5a | `crosscell/cruxvault/results/t409..t412/compare/*.tsv` (7 files) |

Each copy keeps the path it has in its own worktree, under `sources/<session>/`. No file is over 1 MB (the largest is 282,640 bytes).
