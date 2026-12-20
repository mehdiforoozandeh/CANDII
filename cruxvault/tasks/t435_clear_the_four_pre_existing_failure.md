---
id: t435
type: task
title: clear the four pre-existing failures of the results-folder contract test
category: implementation
parent: 
blocked_by: None
refs: 
hypothesis_refs: 
status: open
created: 2026-12-20T02:53:43
updated: 2026-12-20T02:53:43
---

# t435 — clear the four pre-existing failures of the results-folder contract test

Refs:: _(none)_

## Why

no guard stays red: while test_results_folders.py fails for four unrelated reasons it cannot report that a newly converted folder broke the contract, and t434 is due for conversion after the retrain's board pass

## The four causes, measured 2026-12-20

Run in a pristine worktree at HEAD (c4e1ba42), so these are the tree's own faults and not a
working-tree artefact: `python -m pytest tests/test_results_folders.py -q` gives 4 failed.

| test | what it names | what is wrong |
|---|---|---|
| `test_no_tracked_result_file_over_cap` | `cruxvault/results/t371/compare/_x` | tracked in git, absent from disk, so `stat` raises before any size is compared |
| `test_tracked_folders_have_runall_and_manifest` | `cruxvault/results/t407/` | tracked without `MANIFEST.tsv` |
| `test_manifest_git_rows_are_tracked_and_unchanged` | `cruxvault/results/t412_libvar/../../../tools/t412/fits/libvar_params.json` | a `git` row of the manifest points outside the results tree, so the tracked-path lookup fails |
| `test_finding_evidence_in_tracked_folders_is_tracked` | `f142` cites `results/t370/control/control_read.md` | the finding's evidence path is inside a tracked folder but is not itself tracked |

Each failure is the first one pytest reports for that test, so **a test may hide further
offenders behind the one named**. Fix the named cause, rerun, and repeat until green rather than
assuming one fix per test. This warning matters more than the table above: the table is a
starting point, not an inventory.

**Two symptoms, probably one cause.** `crux validate --check=tree,tasks` reports one error,
`✗ t371: task 't371': output '[Merged' does not exist` — the same folder whose missing
`compare/_x` breaks the size check. A single fix that restores or retires `results/t371/`
coherently is better than two fixes that each clear one symptom. Start there.

## Why this is urgent rather than tidy

`cruxvault/results/t434/MANIFEST.tsv` currently has a header and zero rows: t434 has never been
converted. Conversion is due after the retrain's board pass. This test is the guard that would
report a botched conversion, and while it is red for four tolerated reasons it cannot report a
fifth. Do this **before** t434 is converted.

Standing rule this serves, recorded in `results/t434/blind2/DECISIONS.md`: **no guard stays red.**
Either it is fixed, or the thing it protects is retired deliberately and on the record.

## Output

<!-- required before `done`, and the engine checks it resolves. Either form:
     - [Deduped table](results/dedupe/table.tsv)   - [[wiki/candi-datasets]] -->
_(none yet)_

## Evidence

_(experiments only: what this run showed, in prose. The structured fact is
`hypothesis_refs` in the frontmatter; this is the narrative beside it, and the
engine never parses it.)_
