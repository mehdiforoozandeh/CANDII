---
id: f168
type: finding
schema: 3
title: A same-seed copy of the interim 2x2 trained on CPU instead of a GPU slice…
parent: h57
direction: no-answer-yet
confidence: weak
why: "A same-seed copy of the interim 2x2 trained on CPU instead of a GPU slice moved start-space skill by up to 0.050 (start in, count out: 0.447 slice vs 0.397 CPU), while count in/start out beat start in/start out by +0.022 (slice) and +0.020 (CPU); the gap is smaller than the run-to-run spread, so the start-space test still has no answer; the count-space order (count in, count out first) held in both copies."
evidence: results/t396/factorial_quick/cpu_copy/table.tsv
created: "2026-11-30T06:51:47"
updated: "2026-11-30T06:51:47"
---

# f168 — A same-seed copy of the interim 2x2 trained on CPU instead of a GPU slice…

Parent:: [[h57_the_read_count_model_still_beats_the_rea]]
