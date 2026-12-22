"""t434 lead shrink-train: the training-side fit uses the recipe's own rule."""
import json
import math
from pathlib import Path

from tools.t434 import arms as A
from tools.t434 import shrink_train as ST

ROOT = Path(__file__).resolve().parents[1]
R = ROOT / "cruxvault/results/t434"


def test_fit_grid_reproduces_the_frozen_recipe_factors():
    grid = A.load_grid(R / "arms/fork8/grid")
    fit = ST.fit_grid(A.fit_input(grid, "ens", "mixed"), n_boot=200)
    want = json.loads((R / "recipe/recipe_v1.json").read_text())["height"]["rho"]
    assert set(fit["rho"]) == set(want)
    for g, v in want.items():
        assert math.isclose(fit["rho"][g]["rho"], v, rel_tol=0, abs_tol=1e-12)
        d = fit["rho"][g]
        assert d["n"] == len(d["libraries"]) and d["boot_lo"] <= d["rho"] <= d["boot_hi"]


def test_fit_grid_refuses_a_blind_row():
    row = {"split": "blind", "track": "X", "cell": "C01", "assay": "H3K4me3",
           "assay_class": "narrow_histone", "rendering": "recorded", "ceiling": "inf", "r": 0.5}
    try:
        ST.fit_grid([row], n_boot=10)
    except ValueError:
        return
    raise AssertionError("a blind row was fitted")


def test_fits_json_gives_every_cell_the_same_factors(tmp_path):
    fit = tmp_path / "fit.json"
    fit.write_text(json.dumps({"rho": {"sharp active": {"rho": 0.6}, "repressive": {"rho": 0.3}}}))
    out = tmp_path / "arm.json"
    cells = R / "valboard/fits/loco_late.json"
    assert ST.main(["fits-json", "--rho", str(fit), "--cells", str(cells), "--out", str(out)]) == 0
    by = json.loads(out.read_text())["by_cell"]
    assert set(by) == set(json.loads(cells.read_text())["by_cell"])
    assert all(v["rho"] == {"sharp active": 0.6, "repressive": 0.3} and v["cap"] == {} for v in by.values())
    assert ST.main(["fits-json", "--rho", "none", "--cells", str(cells), "--out", str(out)]) == 0
    assert all(set(v["rho"].values()) == {1.0} for v in json.loads(out.read_text())["by_cell"].values())
