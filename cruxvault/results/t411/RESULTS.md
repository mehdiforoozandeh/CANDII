# Is late fusion's neighbor gain real? (t411, child of t409)

Date: 2026-12-11. Exploratory stage, pilot chromosomes chr1, chr8 and chr21 only. Validation sparse set, 41 of 43 targets (the regression fails on 2 by construction), EIC-fair protocol, k = 5 nearest cells. Every number is the median per-target gwcorr delta with its paired-bootstrap 95% interval. The seed-to-seed noise floor (t409) is -0.0018 (-0.0036, -0.0000).

## 1. Held-out pilot chromosome (removes the tuning bias of the weight pick)

For each chromosome, the control blend weight was picked on the other two (loco/choice.tsv), then read on the held-out one against the control.

| held out | weight picked on the other two | gain on the held-out chromosome | targets up |
|---|---|---|---|
| chr1 | 0.5 | +0.0118 (-0.0008, +0.0310) | 26/41 |
| chr8 | 0.5 | +0.0140 (-0.0004, +0.0301) | 26/41 |
| chr21 | 0.625 | +0.0117 (+0.0026, +0.0243) | 27/41 |

The pick is stable (0.5 or 0.625), and the gain holds on every held-out chromosome at +0.012 to +0.014. That is a little below the in-sample +0.0174 of t410, as expected from tuning bias. Two of the three intervals touch 0 at their lower end (-0.0008, -0.0004).

## 2. Random-neighbor control (similarity against extra features)

The random pool keeps the same nearest-cell features but fills them with training cells in a fixed random order.

| comparison, weight 0.625 unless stated | median delta (95% CI) | targets up |
|---|---|---|
| random neighbors vs control | +0.0005 (-0.0084, +0.0129) | 21/41 |
| random neighbors vs control, weight 0.5 | -0.0043 (-0.0186, +0.0114) | 20/41 |
| no neighbors vs control | +0.0052 (-0.0137, +0.0171) | 23/41 |
| empirical neighbors vs control | +0.0105 (-0.0000, +0.0181) | 26/41 |
| **ontology vs random neighbors** | **+0.0111 (+0.0047, +0.0152)** | 30/41 |
| ontology vs random neighbors, weight 0.5 | +0.0127 (+0.0063, +0.0197) | 30/41 |
| empirical vs random neighbors | +0.0089 (+0.0015, +0.0131) | 28/41 |
| ontology vs no neighbors | +0.0084 (+0.0035, +0.0148) | 30/41 |
| random vs no neighbors | -0.0003 (-0.0043, +0.0039) | 20/41 |
| ontology vs empirical neighbors | +0.0000 (-0.0017, +0.0032) | 18/41 |

## What it shows

1. The gain needs similar cells. Random neighbors add nothing over no neighbors (-0.0003), while similar neighbors beat random ones by +0.011 (CI clear of 0, 30/41 targets up, about 6x the seed noise). The extra regression features alone do not explain the gain.
2. Both similarity pools work. Ontology and empirical neighbors are tied at weight 0.625 (+0.0000, CI -0.0017 to +0.0032). The ontology adds nothing over expression-based similarity here.
3. The gain survives the held-out weight pick at about +0.012 to +0.014 per chromosome, but two of three intervals reach 0. This is still pilot scale: 41 targets on 3 chromosomes.

Rebuild: `bash runall.sh`. Jobs: slurm/t409/submit_late_check.sh, ids in DECISIONS.md (2026-12-11).
