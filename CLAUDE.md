# CLAUDE.md

This file loads on **every turn**. The other docs do not. Keep it a front door, not a spec —
`tests/test_docs.py` holds it to 120 lines. Content that outgrows this belongs in one of the
files below, with a router line here pointing at it.

## What this is

CANDI — a self-supervised epigenome imputer/denoiser over **raw counts**, emitting a Negative
Binomial `(n̂, p̂)` per assay per 25 bp bin. ~2.35 M parameters. It is conditioned on four
experimental covariates on both the input and the output side, so it does zero-shot imputation
and denoising on cell types it has never seen. `README.md` is the five-minute version.

## Where things live

| you need | read |
|---|---|
| invariants, frozen construction order, common tasks | `AGENTS.md` §3, §4 |
| validation gates, failure signatures | `AGENTS.md` §5, §6 |
| pre-CANDII results, and the rules for quoting any number | `AGENTS.md` §7 |
| h5 schema, masking, the input contract | `DATA.md` |
| the CANDI_STORE corpus store — how to use it, layout, codecs, manifest | `STORE.md` |
| what `candi.bench` and `candi.monitor` measure, the keys they write, quoting rules | `EVAL.md` |
| every open question, hypothesis, task and result | `cruxvault/` |
| what Max (PI) is doing — scan it before you start any task, so we do not duplicate his work | Fir, read-only: `/project/def-maxwl/maxwl/epi_imputation/notes_mirror/` — start at `notes/project_state.md`, then the newest `sprints/*/report.html` |
| Nibi `/scratch` quota | soft quota is 20 TB (PI, 2026-11-17). If a write there fails with "Disk quota exceeded", report it to the PI; never delete to make room |

Where a doc and the code disagree, **the code is right and the doc is the bug.**

## How we work

The old repo failed by accumulation, not by being wrong. Everything below exists to keep this
one legible after a hundred more commits.

### Every piece of work is a crux task first

Science goes in the tree (`cruxvault/` questions and hypotheses). **Doing** goes in the taskhub.
A task may serve many hypotheses; a hypothesis may need no task at all. Load the `crux` skill
rather than driving the CLI from memory.

```bash
crux task add "add a Bernoulli peak head" -c implementation \
    --ref h7 --ref h9 --blocked-by None --why "unblocks the peak arm of q2"
```

### A branch is one whole issue

What a task gets is decided by the **task**, not by the size of its diff:

| the task is | where it lands |
|---|---|
| trivial — a typo, a constant, one doc line, and nothing hangs off it | straight to `main` |
| a whole issue — it stands alone and reviews as one thing | branch → PR → merge |
| part of a bigger task (`--parent`) | its parent's branch — no branch, no PR of its own |

The parent is the unit that ships: decompose with `crux task add … --parent t12`, open **one**
branch for `t12`, and land every child on it. A child that wants its own PR was never a child.
Flag-only work changes no code — so an experiment that only moves flags still runs from `main`.

```bash
git fetch origin && git switch -c <lane>/<taskid>-<slug> origin/main   # e.g. exp/t12-peak-head
git push -u origin <lane>/<taskid>-<slug>  # AT CREATION, not when it is finished
gh pr create --draft --fill                # same moment — the PR is where the work is reviewed
```

The lane is `exp` for a task with hypothesis refs (an *experiment*), else the task's category. A
branch starts at fresh `origin/main`, never at a sibling. Push at creation, not at the end: work
on one laptop is already lost. `origin` is the record; `firmerge` is a truck to Fir, not a home.

### What lets a PR merge

**Non-experiment lanes** — the PR must not move a number:

```bash
pytest tests/ -q                      # green
python tools/golden.py check ref.pt   # 0 ULP vs `golden.py save ref.pt` run before the change
```

If a `docs/` or `implementation/` branch moves a number, it was mislabelled. Find the bug or
relabel the task.

**Experiment lanes** (`exp/`) — merge when both hold, with the stamped row committed on the branch:
```bash
python tools/golden.py check ref.pt   # (a) bit-exact vs `golden.py save ref.pt` run on origin/main
python tools/leaderboard.py add <score.json> --board <regime> ...  # (b) stamp the row; see --help
python tools/leaderboard.py check     # (b) every row gate + a bit-exact double build
```

### Closing the loop

```bash
crux task done t12 --output "[Merged 9a3f1c2](results/t12/DELIVERABLE.md)"
crux finding h7 -d supports -c moderate -w "<why>" -e results/t12/DELIVERABLE.md
```
An output must **resolve** — a vault file or `[[wikilink]]`, never a bare hash — and enters the
tree only as a finding's evidence. State derives from findings: nothing is accepted or closed; park
a dropped node (`crux park h7`). Recording, settling and parking are yours; **merging a PR is the PI's**.

## Where numbers live

- **Before this repo** → `AGENTS.md` §7. Frozen. Never append to it. The runs behind it are in
  the read-only archive vault at `~/Desktop/research/libbrechteam@sfu/CANDI/cruxvault`.
- **From CANDII on** → `cruxvault/`. Never copied back into `AGENTS.md`.
- The quoting rules in `AGENTS.md` §7.2 govern **both**: quote the noise floor with every
  number, and never quote raw CRPS without its `oracle_scaled` / `scale_error` split.

## The vault

`cruxvault/` is tracked, except `cruxvault/raw/` (332 MB of source PDFs; local, never committed).

- `cruxvault/results/<task-id>/` holds the small evidence pulled down from the cluster. A folder
  is tracked once converted: `bash runall.sh` reruns it (no arguments, skip-if-exists),
  `MANIFEST.tsv` hashes every output (big files stay on the cluster), no file is over 1 MB, and
  `.gitignore` gets one `!` line. Once a finding cites it, it is frozen; a redo is a new task. Unconverted folders stay untracked. The contract: `AGENTS.md` §4.11.

Only the literature wiki was inherited from the old vault. No old hypothesis was migrated. Routine lint is `crux validate --check=tree,tasks`; the full wiki lint needs a local `raw/`.

## Exceptions on record

- `docs/claude-md` (2026-08-18) predates the vault and is the only branch with no task id.
