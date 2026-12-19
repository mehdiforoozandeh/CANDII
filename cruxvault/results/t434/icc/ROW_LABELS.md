# Row labels for the imputation-correction-calibration board

PI ruling (2026-12-15): on this board, "the frozen recipe" means **the recipe minus its shrinkage
step**, labelled as such on the row. No count-space shrinkage is substituted. A row's label must
say plainly which of the recipe's steps were applied, and that the shrinkage step has no
definition on a count board, so a reader never assumes all five were applied.

The stamping chunk uses these strings verbatim. They are written here by C27, not inferred.

## The recipe's five steps, and where each stands on this board

| step in `recipe_v1.json` | on this board |
|---|---|
| `ensemble: arithmetic` over seeds 0-2 | applied |
| `cap: ceiling` per assay | applied |
| `height: rho` (shrinkage) | **not applied: undefined here** |
| `cross_cell: {late, 0.625}` (neighbour-cell ridge) | applied in the blend arm only |
| `icc_distribution: calibrated_nb` | applied |

Why the shrinkage step is undefined here, in one sentence a reader can check: the recipe shrinks
the **rendered -log10 p track** toward its mean (`recipe.py:581` applies `shrink` to the output of
`render`, which returns -log10 p at `recipe.py:295-301`), and this board scores a **count**
Negative Binomial, so there is no count-space quantity for that step to act on.

## Labels

**Row 1 -- the seed ensemble alone** (store `ens3`, Fir job 10937665):

> Recipe step 1 of 5 only: the 3-seed arithmetic ensemble (moment-matched) of the train-only
> twin's kept same-view prediction stores. The ceiling, the neighbour-cell ridge and the
> calibrated-NB step are NOT applied. The recipe's shrinkage step is not applied and has no
> definition on this board: it shrinks a rendered -log10 p track, and this board scores a count
> distribution.

**Row 2 -- the frozen recipe as this board can carry it** (not yet run):

> The frozen recipe v1 minus its shrinkage step: 3-seed arithmetic ensemble, per-assay ceiling,
> neighbour-cell ridge blended late at w = 0.625, and the calibrated-NB distribution. 4 of the
> recipe's 5 steps. The shrinkage step is NOT applied and has no definition on this board: it
> shrinks a rendered -log10 p track (`recipe.py:581` on `render`), and this board scores a count
> distribution. No count-space shrinkage was substituted (PI ruling, 2026-12-15); the count-space
> analogue is fork 13's separately measured and rejected arm `shrink_mu_keep_n`.

**Row 3 -- the same without the neighbour-cell ridge** (not yet run):

> As row 2, with the neighbour-cell ridge removed and nothing else changed: 3-seed arithmetic
> ensemble, per-assay ceiling and the calibrated-NB distribution. 3 of the recipe's 5 steps. The
> shrinkage step is NOT applied and has no definition on this board, as in row 2.

## What a row must carry beside its label

`evalset_sha256 4ece1ab354f2aa2ef488a3be16094943158b7ddcc95aafffafe45be4005ab7cb` and
`tables_sha256 8a1b1b32bed6cd00b6713bd9e12222d1abc080813e37d2b05fb732feaf58e068`, the pair the
three C9 base rows carry. Any row without that exact pair is not comparable with them.
`ensemble_store.combine` enforces both across its members, so a store built from the C9 seed
stores carries them by construction; `ens3/STORE.json` was checked and does.

Quote the noise floor with every number, and never quote raw CRPS without its `oracle_scaled` and
`scale_error` split (`AGENTS.md` §7.2).
