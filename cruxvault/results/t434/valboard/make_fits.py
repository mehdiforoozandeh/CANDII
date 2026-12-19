"""t434 C22: ceiling and rho of recipe v1, fitted on the late-fusion renderings (laptop, seconds).

    python cruxvault/results/t434/valboard/make_fits.py        (repo root as cwd, PYTHONPATH=src:.)

Input: the fused grid of fork 8 (`../arms/fork8/grid`, 43 validation targets, chr1, chr8, chr21,
3-seed arithmetic ensemble core blended at w = 0.625, mixed control). Recipe v1 renders the fused
core, so its ceiling and rho are fitted on the fused renderings (C16 decision 9), by the same code
as C15 (`tools.t434.arms.fits_tables`, `tools.t434.recipe.fit_loco`).

Output (fits/):
  fit_cap_late.tsv, fit_rho_late.tsv   all 43 validation libraries (the values in recipe_v1.json;
                                       the blind entry uses these)
  fit_loco_late.tsv                    per held-out cell type, both control families (as C15)
  loco_late.json                       mixed-control LOCO fits in `recipe materialize --loco-fits`
                                       form: {"loco": "cell", "by_cell": {cell: {"cap": {assay:
                                       ceiling or null}, "rho": {group: rho}}}}; null = no cap
"""
import json
import math
import sys
from pathlib import Path

from tools.t434 import arms as A
from tools.t434 import recipe as R

HERE = Path(__file__).resolve().parent
GRID = HERE.parent / "arms" / "fork8" / "grid"
OUT = HERE / "fits"


def main() -> int:
    grid = A.load_grid(GRID)
    tracks = sorted({r["track"] for r in grid if r["source"] == "ens"})
    if len(tracks) != 43:
        sys.exit(f"{GRID}: {len(tracks)} ensemble targets, want 43")
    cap, rho, loco = A.fits_tables(grid, "ens")
    A.write_tsv(OUT / "fit_cap_late.tsv", ("assay", "ceiling", "n", "best_ceiling", "best_mean_r2",
                                           "mean_r2", "reason"), cap)
    A.write_tsv(OUT / "fit_rho_late.tsv", ("group", "rho", "n", "min", "max"), rho)
    A.write_tsv(OUT / "fit_loco_late.tsv", ("cell", "control", "kind", "key", "value"), loco)
    by = {}
    for cell, f in R.fit_loco(A.fit_input(grid, "ens", "mixed")).items():
        by[cell] = {"cap": {k: (None if math.isinf(v) else v) for k, v in sorted(f["cap"].items())},
                    "rho": dict(sorted(f["rho"].items())), "n_rows": f["n_rows"]}
    (OUT / "loco_late.json").write_text(json.dumps({"loco": "cell", "control": "mixed",
                                                    "source": str(GRID.relative_to(HERE.parents[3])),
                                                    "by_cell": by}, indent=1) + "\n")
    print(f"wrote {OUT}: {len(cap)} assays, {len(rho)} groups, {len(by)} LOCO cells")
    return 0


if __name__ == "__main__":
    sys.exit(main())
