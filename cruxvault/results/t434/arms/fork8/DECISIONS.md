# C16 decisions (fork 8, late fusion on the cores)

Builder decisions of chunk C16. Each entry: the choice, the options, the reason, the date.

## 2026-12-14

1. **Kept inputs of the ridge = every training track of the target's cell that is an Average
   member** (the target's assay and experiment left out). Options: t406's sparse kept inputs (what
   t409 measured); the dense list. Reason: the t434 cores come from the dense validation eval set
   (`ONION/eval/eic_v1_3/evalset.json`), so the model sees every training track of the cell; the
   ridge gets the same cell context. Consequence: the t409 gain (+0.0174 gwcorr at w = 0.625,
   sparse set) is not the expected size here; this run measures it afresh.
2. **Neighbor pool = ontology** (`cruxvault/results/t409/ontology.tsv`, md5 equal to Fir
   `/scratch/mforooz/t409/neighbors/ontology.tsv`), 5 nearest cells, ridge backend, xcell_regress
   defaults (400,000 sampled bins, alpha 1). Options: empirical (tied with ontology in t411).
   Reason: the plan glossary defines neighbor cell types by the ontology table.
3. **Tables and Average = `eic_v1_3`** (`ONION/tables/eic_v1_3/measurements.tsv`,
   `/scratch/mforooz/onion/aux/eic_v1_3_average.h5`). Options: `eic_v1_3_2` (t409). Reason: the
   base model and the C8 cores use `eic_v1_3`.
4. **Core conversion of the ridge: v_ridge = mu_ridge x G_BP / (1e7 x d).** The ridge predicts at
   the index depth; the generated index sets `depth_reads = COMMON_DEPTH = 1e7`, so T = 1e7 and the
   target's depth cancels. d = extsize (ChIP-seq, ext.tsv via targets.tsv) or ACC_D = 150
   (DNase-seq, ATAC-seq), the d of the recorded render (`recipe.processing_for`). Stated
   approximations: (1) the fit cells' counts are deduplicated observed counts, while the core is
   the density before deduplication; at 1e7 reads the loss is small outside towers; (2) a ChIP-seq
   fit cell's counts are extended at its own d, not the target's.
5. **The blend fuses every source** (seed0, seed1, seed2, ens_arithmetic, ens_geometric) in place,
   ensemble included: fused ens = blend(ens core, ridge). Options: blend each seed, then average.
   Reason: one ridge per target; the recipe reads the ensemble file of the fused store
   (`recipe.materialize`, `cross_cell.mode late`). Seeds are fused for the seed-noise estimate.
6. **n and ctl_v are copied unchanged**; only v is blended. The ridge predicts the target assay's
   mean only.
7. **Weight 1 copies the input file bytes** (`shutil.copyfile`), so the bit-for-bit test holds
   with no float round trip through expm1(log1p(x)).
8. **A target the ridge cannot fit keeps the model core** (attribute `fusion` = `{"mode": "none"}`,
   record `_ridge/.../rows/fail_<track>.txt`, pulled into `fails/`). Options: drop the target from
   both sides. Reason: the fused store must hold every target for the entry.
9. **Ceiling and rho are refitted on the fused renderings** (leaving the target's cell type out),
   through `tools.t434.arms.arm_tables` on the fused grid. Options: reuse the unfused fits. Reason:
   the recipe fits them on whatever core it renders (as fork 7 refits on the predicted-control
   renders); the fusion changes r, so the unfused rho would be miscalibrated.
10. **Comparison orientation (I7)**: default = late fusion (PI fork 8), arm = no fusion (C15's
    default table, recomputed from `../default/grid`). No fusion replaces late fusion only if its
    primary interval is above 0 and its gwcorr median is not lower. A `replace` goes to the PI.
11. **One job per target does ridge, blend and score** (`slurm/t434/fusion_job.sh`, SCORE_GRID set).
    Options: three chained arrays. Reason: no dependency chain; a target is independent.
    `fusion_job.sh` takes an optional 5th argument (targets file; default
    `/scratch/mforooz/t434/fusion/targets_<split>.tsv`) and environment overrides (FUSED, WEIGHT,
    LOOK); the pinned 4-argument form works unchanged. Fused store default: `<store>_late`, i.e.
    Fir `/scratch/mforooz/t434/cores_late`.
12. **Probe at 8 CPUs, 32,000 MB** (t409 ridge MaxRSS 15.7 GB on the sparse set, job 9488057);
    the batch takes max(2, ceil(1.5 x probe MaxRSS / 4000 MB)) CPUs.

## 2026-12-14, retry 1 (foreman review: the blind path)

13. **Blind targets file = `fusion targets --split blind`**, built by `recipe.load_blind_rows` (recorded
    metadata columns only). measurement_id = `blind:<track>`; cell = the track's cell prefix. Checked
    on Fir: 7 of the 51 blind experiments have rows in tables `eic_v1_3` (78 rows, all in_eic blind,
    layer testbed); the other 44 have none. The ridge therefore takes cell, assay and experiment
    from the targets row and never needs the target's tables row. Options: map each blind target
    to a tables row. Reason: 44 have none, and the ridge needs only the cell's training tracks.
14. **The ridge of the blind entry runs on Fir; the blend runs where the blind core is** (STEPS
    env of `fusion_job.sh`). Checked on Nibi (login node, ls only): the tables file is identical
    (md5) and the Average exists, but 38 of 2328 training counts_path files exist there. Options:
    copy the training counts to Nibi. Reason: the ridge reads training rows only, so running it
    on Fir needs no blind gate and moves no dataset; only the small ridge outputs move.
15. **Every cluster path of the job body is an environment override** (O, TABLES, AVERAGE,
    TRUTH_CACHE, AVG_CTL, PAVG, KIT, FUSED). The Fir values are the defaults.
