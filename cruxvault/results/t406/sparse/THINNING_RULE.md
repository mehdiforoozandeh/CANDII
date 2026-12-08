# t406 S1: the thinning rule of the sparse-input validation set

The planner fixed this rule in the t406 plan (chunk S1, Amendment 2, 2026-12-07) before any prediction or truth was read. This file is a copy. It was committed with `blind_profile.tsv` and `assignment.tsv` before `JOBS.txt` existed. The code is `tools/t406/sparse_set.py`.

## Rule

1. `blind_profile.tsv` has one row per blind target (51): `track, assay_name, assay_class, n_inputs, n_same_class_inputs, input_assays` (sorted assay names, comma-joined). It comes from `tracks.tsv` and the input lists of Nibi `/scratch/mforooz/t399/blind/eval_tv_cap50M/evalset_blind.json`. No blind track is opened. The class of an input is its `assay_class` in the vocabulary of `tracks.tsv`. The ChIP-seq control (`chipseq-control`) counts as an input and is in no target's class.
2. Slots. The 9 joint cells of the blind profile are scaled to 43 targets by the largest-remainder method: 43 × count / 51, floor, then the 5 left-over targets go to the largest remainders. Result: (1,0) 18; (2,0) 5; (2,1) 1; (3,0) 9; (3,1) 2; (5,2) 2; (9,0) 2; (9,4) 2; (12,0) 2. 36 of 43 slots have no same-class input, and 18 of 43 have one input.
3. Assignment. The 43 `leave_one_assay_out` validation targets are sorted by measurement id and ordered by `numpy.random.default_rng(0).permutation`. The slots are filled from the largest `n_inputs` to the smallest (ties: larger `n_same` first). Each slot takes the first unassigned target in that order that is feasible, i.e. it has at least `n_same` same-class inputs and at least `n_inputs - n_same` other inputs in its dense input list. If a slot has no feasible target, the build stops; the rule is not changed.
4. Kept inputs for a target with slot (n, k):
   (a) If n is 2 or more and the dense list holds the control, the control is kept.
   (b) k same-class inputs are kept in the priority order `H3K4me3, H3K27ac, DNase-seq, ATAC-seq`, then the rest in the order of `default_rng(0).permutation` over the sorted remaining assay names.
   (c) The list is filled to n with inputs of another class in the priority order `DNase-seq, ATAC-seq, H3K4me3, H3K27ac`, then the same seeded order. The control is taken last when n is 1.
   Kept inputs are a subset of the dense list, so every kept input is a training track.
5. `assignment.tsv`: `track, measurement_id, assay_class, n_inputs_dense, n_inputs_sparse, n_same_sparse, kept_inputs, kept_assays, pattern_exact` (1 when `kept_assays` equals the `input_assays` of some blind target).

## Implementation notes

- Class vocabulary: `tools/t406/sparse_set.assay_class` maps the `assay_class` of `measurements.tsv` as `tools/t406/build_index._class` does (`accessibility_dnase` and `accessibility_atac` become `accessibility`). This is the vocabulary of `tracks.tsv`. It also gives a class to input assays that `tracks.tsv` does not list (for example H2BK120ac). The control keeps the class `control`.
- A "fresh" `default_rng(0)` is drawn for each seeded order (step 3 once; step 4 once per target and step).
- The target's track name is the `eic_track` of its row in `measurements.tsv`, as `predict.py` uses.
- The profile step checked `n_inputs` and `n_same_class_inputs` of every blind row against `tracks.tsv` columns 8 and 9: all 51 agree. The joint counts equal the plan's.

## Build

```
# Nibi (input lists only)
python3 -m tools.t406.sparse_set profile \
  --blind-evalset /scratch/mforooz/t399/blind/eval_tv_cap50M/evalset_blind.json \
  --index tracks.tsv --out /scratch/mforooz/t406/sparse/blind_profile.tsv
# Fir
python3 -m tools.t406.sparse_set build \
  --evalset /project/def-maxwl/mforooz/ONION/eval/eic_v1_3/evalset.json \
  --tables /project/def-maxwl/mforooz/ONION/tables/eic_v1_3 --index tracks.tsv \
  --blind-profile /scratch/mforooz/t406/sparse/blind_profile.tsv \
  --out /scratch/mforooz/t406/sparse --evalset-out /scratch/mforooz/t406/sparse/evalset_sparse.json
```

Thinned eval set: Fir `/scratch/mforooz/t406/sparse/evalset_sparse.json`, sha256 `898c24c06be5e8080ad528085048c3790e81f731ba68fc2996c4b182c1b6bff7`. It is a copy of the dense eval set in which `imputation_targets` holds only the 43 targets, each with `regime: leave_one_assay_out`, `split: val` and the kept `inputs`. Every other key is unchanged.

## Result of the build

43 targets; 36 with `n_same_sparse` 0; 18 with `n_inputs_sparse` 1; 9 with `pattern_exact` 1. No slot was infeasible.
