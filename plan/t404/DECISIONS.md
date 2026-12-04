# Decisions in force

One row per decision. Superseded rows stay, with Status `superseded by <id>`. Cap: 10 KB.
Provenance: PI, agent proposal approved, agent (code-level or supplementary only).

| ID | Decision | Source (verbatim or file:line) | Provenance | Supersedes | Status |
|---|---|---|---|---|---|
| D1 | Tiers set by agent from the PI's one request; not asked (the PI set the goal and the done-test). | PI_REQUEST.md | agent | | in force |
| D2 | Fairness rule: public sources only; blind truth only to measure, never to choose among variants. | PI_REQUEST.md:13 "Blind truth may be used only to measure..." | PI | | in force |
| D3 | Public recipe source for the 2019 truth = Genome Biol 24:79 (2023) Methods "Data processing": ENCODE pipeline, replicates merged, each subsampled "to a maximum of 50 million reads", -log10 p vs control, hg38, paired-end dedup for paired-end experiments. | PMC10111747 Methods > Data processing (read 2026-12-04) | agent | | in force |
| D4 | Blind store keeps every read (118-357 M tagAlign lines); the 50 M cap is the first candidate. Decided before any blind score is read. | /scratch/mforooz/t399/blind/cov_blind51_ext.tsv depth_reads | agent | | in force |
| D5 | "Reads" for a paired-end cap = tagAlign lines (one per mate), the ENCODE pipeline's own unit. | chip-seq-pipeline2 v2.2.2 src/encode_lib_genomic.py:271-298 subsample_ta_pe shuf -n subsample/2 pairs | agent | | in force |
| D6 | Cap placement (per replicate before pooling, as the pipeline's subsample_reads does, vs on the merged pool, as the paper's sentence reads) is chosen on VALIDATION tracks deeper than 50 M (C20M22, C31M25, C47M18), never on blind truth; then applied once to blind. | D2; GB 24:79 Methods "Reads ... were then merged ... subsampling each to a maximum of 50 million reads"; chip.wdl:181,753-756 | agent | | superseded by D7 |
| D7 | Cap the MERGED replicate pool at 50 M tagAlign lines (the paper's sentence order: merge, then subsample), mates kept together, seed 0. Written in plan/t404/RECIPE.md and committed (97d446d1) before the 51-track score. The validation calibration of D6 was not run: Fir was unreachable, and the paper's text settles the order. | GB 24:79 Methods; plan/t404/RECIPE.md | agent | D6 | in force |
| D8 | Control is not capped (the paper caps the merged replicates; the pipeline subsamples a control only above 5x its treatment). | RECIPE.md; chip.wdl ctl_depth_ratio | agent | | in force |
| D9 | chrM reads are excluded from the cap count only for DNase/ATAC ("after excluding reads mapping to mitochondria"). | GB 24:79 Methods | agent | | in force |
