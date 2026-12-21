# The EIC dataset in count space (12 slides, draft 2026-12-21)

Open `index.html` from disk. Rebuild with `python build_deck.py`; check with
`crux deck --verify index.html --strict` and `crux deck --lint index.html` (both were clean at commit).
Not published as an artifact: the prezit skill does not call for one, and the PI has not asked.

The arc is motivation, method, results and discussion. Slides:
1. Title.
2. Why the published tracks do not suffice.
3. Published track against our measurement.
4. Size grid.
5. Processing.
6. (a) Read counts.
7. (b) Fragment length.
8. (c) Exact blind DNase-seq reproduction.
9. (d) Full reproduction.
10. (e) Identity decoys.
11. The fragment-length trade-off.
12. Pending rows and limitations.

Every number comes from the files listed in `build_deck.py`. Their sha256 values are in the
deck-sources manifest. The dataset size comes from `results/t434/eic_dataset/size.py`, run on
the Fir tables `eic_v1_6_acc30of34`. Its output is `dataset_size.json`, which carries the table's
sha256.

## Decisions made while drafting (the PI was away)

1. **Arc.** I used the paper arc, which is the skill's default. The tree arc does not fit,
   because this deck describes a dataset, not one question.
2. **A measurement is one table row.** A row is one experiment at one unit (pooled or a
   replicate) and one view. Controls are counted separately and are not an assay type. The
   cell type and assay type counts cover only the training and validation tables, plus 7
   blind test rows. The 51 blind tracks are counted from the challenge census.
3. **The fragment-length slide shows two options with no ranking.** The current rule is the
   PI's standing ruling. The slide states its measured consequence: 34 of 94 tracks against
   20 of 169 fall under 0.8.
4. **DNase-seq read check.** The deck shows 13 of 14 replicates exact. The source note in
   `dnase_recovery/STATE.md` says "14 of 15", but its own table lists 14 replicates. The deck
   counts the table.
5. **All five rows still building are marked pending.** This holds whether
   `ALLOWED_CHANGES.tsv` lists the row as pending or does not list it yet.
