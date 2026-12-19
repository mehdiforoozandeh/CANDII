# t434 C18 decisions (fork 6 smooth arm: geometric seed mean, no ceiling)

Builder decisions, 2026-12-14. Each entry gives the choice, the options, and the reason.

1. **Rho of the arm and the ablation.** Options: refit rho on the geometric renders; keep the
   default's rho. Chosen: the default's leave-one-cell-type-out rho (mixed control), read from
   `../default/fit_loco.tsv`. The plan says "no constant is fitted", and the brief says to keep the
   rho as in the default. The default's rho is fitted on the uncapped arithmetic render, so the arm
   reuses a constant fitted on a different core; the shrink slope is not re-tuned for the
   geometric core.
2. **Ablation source.** The ablation (arithmetic mean, no ceiling, default rho) is computed from the
   C15 default grid (`../default/grid`, ceiling inf) and needs no new compute. It equals C15's
   `../fork6/pt_fork6_no_ceiling.tsv` row for row (checked in `collect`; FORK6S.md states it).
3. **Scoring path.** Options: a new scorer for the cap-free render only; `tools.t434.arms score
   --ensemble geometric` unchanged. Chosen: `arms score` unchanged, from kit T434C15b (its
   `arms.py`, `proxy.py`, `recipe.py`, `core.py` equal this commit's by sha256; runall.sh checks it).
   It renders every ceiling and the corrected family too (about 3 to 4 CPU-h more than the cap-free
   render alone, inside the 20 CPU-h cap), and it uses the same scorer bins and top 1 % threshold as
   the default. No new kit is pushed.
4. **Job body.** `slurm/t434/arms_job.sh` hardcodes `--ensemble arithmetic`, and C18 does not own
   it. The job body is `smooth_job.sh` in this folder, a copy of its task and progress modes with
   `--ensemble geometric` and no per-seed cores. Fir work dir: `/scratch/mforooz/t434/arms/fork6_smooth`.
5. **Seed noise.** The geometric mean of one seed is that seed, so the ensemble rule has no per-seed
   analog in the existing renders. A leave-one-seed-out pair ensemble would need 6 new core stores
   and a new kit. Not run. FORK6S.md quotes the C15 per-seed SDs (fork 6 no-ceiling delta SD and the
   default's per-seed primary SD) as the noise reference.
6. **Blacklist.** The blacklist bins are cut from prediction and truth (the scorer bins of
   `arms.align`), as in C15 (foreman ruling: no blacklist rows).
7. **Fork label.** ARM.tsv rows carry fork `6s`; the set label is C15's (`val43_pilot_chr1_8_21_trainonly_ens3`).
8. **CPUs and memory.** 2 CPUs and 8000 MB per task, as C15 (probe MaxRSS 3.4 GB at C15). The array
   excludes C15's bad-node list.
