# Late fusion seed replicate (t412, child of t409)

Date: 2026-12-11. Exploratory stage, pilot chromosomes chr1, chr8 and chr21. Validation sparse set, 41 of 43 targets, EIC-fair, k = 5, control blend weight 0.625. The seed-1 control fine-tune replaces seed 0; each blend is scored with seed 1's cov. Median per-target gwcorr delta, paired-bootstrap 95% interval.

| comparison | seed 1 (this run) | seed 0 (t410, t411) |
|---|---|---|
| ontology neighbors vs control | +0.0176 (+0.0043, +0.0281), 28/41 up | +0.0174 (+0.0046, +0.0261), 28/41 |
| random neighbors vs control | +0.0026 (-0.0040, +0.0165), 24/41 up | +0.0005 (-0.0084, +0.0129), 21/41 |
| ontology vs random neighbors | +0.0116 (+0.0046, +0.0151), 30/41 up | +0.0111 (+0.0047, +0.0152), 30/41 |

The neighbor gain replicates on a second control fine-tune almost exactly: similar neighbors beat random ones by +0.0116 with seed 1 against +0.0111 with seed 0. It does not depend on one fine-tune's errors. The +0.0176 against the control uses the weight picked on seed 0's pilot data, so it carries the same tuning bias as t410's +0.0174; the held-out-chromosome estimate (t411) is +0.012 to +0.014.

Rebuild: `bash runall.sh`. Jobs 9922997, 9922998 (DECISIONS.md 2026-12-11).
