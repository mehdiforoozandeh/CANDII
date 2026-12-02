---
id: t400
type: task
title: "check the store row of ENCSR806XIU: about 3x read density on chr1-chr10 against chr11-22 (extension mean count chr1 6.3 vs chr15 1.73), control even; find the cause and list the training and evaluation rows that use it"
category: data-acquisition
parent: 
blocked_by: None
refs: q94
hypothesis_refs: 
status: done
created: "2026-12-02T15:23:07"
updated: "2026-12-02T16:07:36"
---

# t400 — check the store row of ENCSR806XIU: about 3x read density on chr1-chr10 against chr11-22 (extension mean count chr1 6.3 vs chr15 1.73), control even; find the cause and list the training and evaluation rows that use it

Refs:: [[q94_which_part_of_minicandi_s_training_or_ar\|q94]]

## Why

found by the t399 floor probe (results/t399/floor_scale on exp/t399-average-anchor); it inflates one validation experiment's error 13-30x on chr1-10

## Output

<!-- required before `done`, and the engine checks it resolves. Either form:
     - [Deduped table](results/dedupe/table.tsv)   - [[wiki/candi-datasets]] -->
- [ENCSR806XIU density REPORT](results/t400_encsr806xiu/REPORT.md)

## Evidence

_(experiments only: what this run showed, in prose. The structured fact is
`hypothesis_refs` in the frontmatter; this is the narrative beside it, and the
engine never parses it.)_
