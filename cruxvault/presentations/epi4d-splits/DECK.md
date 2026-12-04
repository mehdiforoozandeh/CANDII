# Epi4D splits for review (deck)

Published artifact: https://claude.ai/artifact/PmVZ1soiUksm5bgWY8tgCZ (private, 2026-12-04). Source: `index.html` beside this file, built by `build_deck.py` from `results/t405/split/audit/summary.json` and `results/t405/split/literature.json`. The numbers are in those files. The written reports are `results/t405/split/SPLIT_A_BALANCE.md` and `SPLIT_B_BALANCE.md`.

The deck has 13 slides:
1. Title: 330 cell types × 16 assay types, 5,421 measurements.
2. Motivation: an EIC processing shift (single-end training, paired-end blind) let the per-assay average beat 21 of 23 entrants.
3. Epi4D as a cell type × assay matrix, with views of each measurement.
4. Split A holds out whole cell types (zero-shot). Split B holds out single cells inside training cell types (EIC-format).
5. Arms: train 3,337; Test A 551; group validation 533; Test B 375; track validation 363; set aside 262.
6. The draw: groups, leakage rules, diversity, eligibility, then a search over 20 seeds. The criterion is SMD > 0.25 and the permutation null's 95th percentile.
7. Comparison with AlphaGenome 2, AlphaGenome/Borzoi/Enformer, Corgi, eDICE/Avocado/PREDICTD and the EIC.
8. Pooled SMD hides within-assay imbalance in Test A (run type pooled 0.20, within-assay 2.25). Test A exceeds the null in 29 of 78 cells. Test B exceeds it in 0 of 54.
9. Cancer lines are 41.7% of Test A and 2.9% of train. POLR2A is single-end in 13 of 14 Test A tracks and in 13 of 70 train tracks.
10. In Test A, 167 of 551 measurements have a strict relative in train. In Test B, 165 of 197 cells have a same-group, same-assay sibling in train, and the median Test B cell type keeps 6 training assays.
11. Assays with fewer than 10 test tracks.
12. Bugs: pooled donor strings and duplicate Roadmap records. Unchecked: class and lineage labels, and metadata gaps.
13. Options, with no recommendation: (A) fix and report; (B) redraw; (C) redraw and add test sets.
