# t434 C13 decisions (ChromImpute on the ICC board)

2026-12-14, builder of chunk C13. Code: `competitors/chromimpute/icc/icc.py`, launcher
`slurm/t434/rival_chromimpute.sh`, store and metric jobs through `slurm/t434/rival_score.sh` with
kit T434C13.

1. **The jar and java already exist on Fir; nothing was installed.** Jar:
   `/project/def-maxwl/mforooz/tools/ChromImpute.jar`, sha256 `a5b9854b...cdfde`, prints "This is
   version 1.0.5 of ChromImpute" (the version `competitors/chromimpute/README.md` names; the
   README's `~/scratch/t51_chromimpute/tool/` path no longer exists). Java: the CVMFS `java/21.0.1`
   binary by absolute path, with `JAVA_TOOL_OPTIONS` removed (the module's `-Xmx2g` overrides
   `-mx`).
2. **Compendium: the scorer's training base views** (`ds.train_base` of the identity run, the t408
   train-only seed 0, as C10, C11 and C12): 305 tracks, 52 cells, 36 assays on Fir. Every column
   must be an `in_eic == train` row and none may be an item target, else `FairnessError`. The
   control assay is a mark too, because the store and the dispersion fit need a prediction for
   the control target. The one training control row with no cell id gets the sample name
   `NOCELL`.
3. **Value: extension counts x REF / depth**, depth = 2**log2_depth of the row's C', REF = median
   depth of the columns; a prediction is rescaled to the target's own C' depth and clipped at 0.
   This is the depth rule of the Average, Avocado and eDICE. Options: this, or ChromImpute's
   native -log10 p. Chosen: counts, because plan I9 trains rivals on extension counts and the
   store needs a mean count. The jar has no transform; it rounds its converted and imputed values
   to 0.01, which is far below one count.
4. **Grid: each of the 272 position-panel regions is one declared chromosome** (`r000`..`r255`
   scored, `r256`..`r271` fit_regions), the rule of the repo's D32 region grid: no feature window
   spans two regions. The training grid and the apply grid are the same panel, as plan I9 defines
   rival training.
5. **Each region-chromosome carries 400 bins of its real flank on both sides.** Measured on Fir
   with the jar (synthetic 1,000- and 1,500-bin chromosomes): `Apply` writes 0 on the first and
   last 400 bins of every declared chromosome (the default wide window). Without the flanks,
   4.9% of every scored region (800 of 16,384 bins) would be a structural zero. The flanks are
   training libraries' counts at the adjacent positions (0 left of a chromosome start); the
   prediction is read from the middle 16,384 bins only. The flanks widen the training positions
   by 4.9% beyond the panel; no validation library is read there.
6. **Published recipe: every ChromImpute option at its default** (`README.md`, "What we do not
   pass"): `-f 100000` training locations, `-b 1`, `-k 10`, `-n 20`, `-w 20 400`, `-i 1 20`,
   `-m 20`. On a panel of 272 x 17,184 = 4,674,048 bins the 100,000 locations are a 2.1% sample
   (published genome-wide: 0.08%). The jar is unchanged and run with its five data commands.
   Apply is called with `-printonefile` (one output file per target instead of 272).
7. **Probe: one target at real scale**, the target whose assay has the most compendium tracks
   (the costliest GenerateTrainData, Train and Apply), after the full Convert and
   ComputeGlobalDist. The projection of the rest counts allocated CPU-h (foreman review,
   2026-12-14): 16 x sum over GenerateTrainData (G - 1 items), Train and Apply (N - 1 items each)
   of ceil(items / 16) x the probe's item seconds, x 1.3, so CPUs idle at a stage barrier are
   counted. `runall.sh` computes it on the laptop (`icc.py project`) from probe.json's item
   seconds; the same figure, rounded up, is the full job's ledger cap. The full job resumes the
   probe's work directory, so the probe's work is not repeated.
11. **A TIMEOUT of the full job gets one resume, `t434_chromimpute_full2`**, with twice the
    walltime (at most 24 h), after the same cap check with the measured CPU-h of probe and full.
    Any other failure stops `runall.sh`.
8. **Cap: 80 CPU-h** (the brief), not 87 (`tools/t434/budget_caps.tsv`). `runall.sh` stops before
   the full job when the probe's measured CPU-h + the projection + 52 (store 16 + metrics 36,
   the ledger caps of `rival_score.sh`) is above 80.
9. **One seed** (the jar's default). The ICC board's tie rule gives a one-seed rival the other
   row's seed SD (plan I8).
10. **Store pair files are copied from the Average's finished store** (`--pairs-from`), as C11 and
    C12: the pair arrays do not depend on the rival, and the Average's store job cost 27.6 CPU-h
    (Fir 10528556: 3 h 27 min on 8 CPUs) mostly for them.
