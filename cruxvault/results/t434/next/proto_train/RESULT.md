# Three training-side ideas for miniCANDI, tested as prototypes (INTERIM, 2026-12-22)

Status: interim. Five arms are scored on all 15 experiments. Three arms (average-pool shortcut,
lab conditioning in the trunk, inputs plus coarse loss), the second seed of peak weighting and the
lab-scramble evaluation are trained and are in the scoring chain on Fir. When the chain ends, the
tables are in `/scratch/mforooz/t434/proto/train/summary_c1.txt` and `summary_lab.txt` on Fir.

Branch `exp/t434-proto-train`. Proxy of `../single/RESULT.md` section 4: 15 validation
experiments, chromosomes 1, 8 and 21, model alone, recipe version 2 rendering, trainings of
80,000 windows. Each number is the arm minus the mean of the 4 baseline seeds. Primary score:
mean log(squared error / squared error of the 3-seed baseline ensemble); negative is better.
Noise floor: 0.034 (primary), 0.0047 (correlation). One seed (seed 0) per arm.

| idea | arm | primary | correlation | verdict so far |
|---|---|---|---|---|
| A | input channels with running means over 200 bp, 1 kb, 5 kb | +0.010 | -0.0075 | tie to slightly worse |
| A | input pyramid (block sums at each encoder level) | +0.050 | -0.0115 | worse |
| A | coarse loss on 200 bp and 1 kb block sums | -0.010 | -0.0006 | tie |
| B | peak weighting of the loss | +0.077 | +0.0043 | worse on squared error; DNase-seq correlation +0.060 |
| C | depth as an exact multiplier | +0.275 | -0.0267 | worse; DNase-seq squared error 20 times higher |

No arm beats an unchanged single model. No arm is recommended for a whole-genome training yet.
