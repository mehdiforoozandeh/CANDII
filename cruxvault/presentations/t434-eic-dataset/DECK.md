# The EIC dataset in count space (12 slides, refreshed 2026-12-21 for the final tables)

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
11. (f) The ENCODE3 fragment-length result (PI ruling D260).
12. Pending ablation rows and limitations.

Every number comes from the files listed in `build_deck.py`. Their sha256 values are in the
deck-sources manifest. The dataset size comes from `results/t434/eic_dataset/size.py`, run on
the Fir tables `eic_v1_7_acc34of34` with their evaluation set. Its output is `dataset_size.json`,
which carries the table's and the evaluation set's sha256. The reproduction slides read
`results/t434/eic_verify/full_pass_final.tsv` (FULL_PASS.md section 9).

## Decisions made while drafting (the PI was away)

1. **Arc.** I used the paper arc, which is the skill's default. The tree arc does not fit,
   because this deck describes a dataset, not one question.
2. **A measurement is one table row.** A row is one experiment at one unit (pooled or a
   replicate) and one view. Controls are counted separately and are not an assay type. The
   cell type and assay type counts cover only the training and validation tables, plus 7
   blind test rows. The 51 blind tracks are counted from the challenge census.
3. **The fragment-length slide shows the ruling and its result.** The PI ruled for the older
   (ENCODE3) values (D260). The slide shows the 92 re-extended tracks before and after: 33 under
   0.8 with ENCODE4 lengths, 21 with ENCODE3 lengths on the final tables. The earlier draft showed
   two options with no ranking.
4. **DNase-seq read check.** The deck shows 13 of 14 replicates exact. The source note in
   `dnase_recovery/STATE.md` says "14 of 15", but its own table lists 14 replicates. The deck
   counts the table.
5. **Pending rows.** All five missing tracks landed, so the grid has no open ring. The pending
   slide lists the 25 ablation rows of five experiments that are being restored from the Nibi
   tape archive (coordinator ruling, 2026-12-21). The other 20 ablation rows of four experiments
   in `drop_arms.txt` are named in one line as not started.
6. **Accessibility chip split by assay.** The coordinator's "34 of 34" is DNase-seq training;
   ATAC-seq training is 4 of 4. The chip shows both.
