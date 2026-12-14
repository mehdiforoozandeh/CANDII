"""t434 C22: VALBOARD.md and the eic.challenge row of recipe v1 on the validation board (laptop).

    python cruxvault/results/t434/valboard/valboard.py --published <MOESM6 csv>
        (repo root as cwd, PYTHONPATH=src:.; runall.sh calls it after the board files are pulled)

Reads board/board_validation.tsv (45 experiments: 43 recipe v1 tracks plus the round-1 Average
for C34M02 and C50M02) and board/board_validation_43.tsv (the 43 recipe tracks alone, the 2 others
unscored and counted as the worst, the organizers' rule), both written by score_entry
collect_validation on Fir; and the earlier 1-of-11 entry, t390 `rcp_s0_depthcap`
(cruxvault/results/t390/val_boards_final45/rcp_s0_depthcap/board_validation.tsv, leaderboard row
minicandi-seed0-chip-depthcap-20m), as published and rescored with the same 2 Average fills
(board/board_validation_earlier_avgfill.tsv: its 43 own score files plus this board's Average
scores of C34M02 and C50M02; the headline matched pair). Writes row_validation.json (tools.t434.board_rows.build_eic)
and VALBOARD.md. Paired differences per experiment: 95 % bootstrap over experiments (10,000).
"""
import argparse
import csv
import json
import statistics
import subprocess
import sys
from pathlib import Path

import numpy as np

from tools.t434 import board_rows as BR

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[3]
EARLIER = REPO / "cruxvault/results/t390/val_boards_final45/rcp_s0_depthcap/board_validation.tsv"
EARLIER_ROW = (REPO / "leaderboard/schema_rows/eic.challenge/challenge.V_.genome-wide/"
               "minicandi-seed0-chip-depthcap-20m@t390.json")
METHOD = "minicandi-recipe-v1-trainonly"
FILLS = ("C34M02", "C50M02")
FORK8_SEED_SD = HERE.parent / "arms/fork8/FORK8.md"


def rows(path):
    with open(path, newline="") as fh:
        return [r for r in csv.DictReader(fh, delimiter="\t") if r["board"] == "validation"]


def summary(path):
    rs = rows(path)
    pos = [r for r in rs if r["measure"] == "leaderboard_position"][0]
    note = pos["note"]
    per = lambda m: {r["experiment"]: float(r["value"]) for r in rs if r["measure"] == m}
    cr, nm, gw = per("combined_rank"), per("nmse"), per("gwcorr")
    return {"position": int(pos["value"]), "n": int(pos["n_entrants"]),
            "rank_stat": BR._rank_stat_from_note(note),
            "score_mean": float(note.split("score_mean ")[1].split(";")[0]),
            "n_scored": len(cr), "combined": cr, "nmse": nm, "gwcorr": gw,
            "mean_combined": statistics.mean(cr.values()),
            "median_nmse": statistics.median(nm.values()),
            "median_gwcorr": statistics.median(gw.values())}


def paired(a: dict, b: dict, n_boot=10_000, seed=0):
    keys = sorted(set(a) & set(b))
    d = np.array([a[k] - b[k] for k in keys])
    rng = np.random.default_rng(seed)
    bs = d[rng.integers(0, len(d), (n_boot, len(d)))].mean(1)
    return float(d.mean()), float(np.quantile(bs, 0.025)), float(np.quantile(bs, 0.975)), len(d)


def look_line():
    try:
        out = subprocess.run([sys.executable, "-m", "tools.t434.prereg", "count"], cwd=REPO,
                             capture_output=True, text=True, check=True).stdout.strip()
    except subprocess.CalledProcessError:
        out = "unknown (prereg count failed)"
    return f"Blind looks so far: {out}"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--published", required=True)
    a = ap.parse_args()
    b45, b43 = HERE / "board/board_validation.tsv", HERE / "board/board_validation_43.tsv"
    row = BR.build_eic("validation", b45, b45, Path(a.published), METHOD,
                       label="recipe v1 (train-only twin, 3-seed arithmetic ensemble, late fusion "
                             "w 0.625, LOCO ceiling and rho), 43 tracks + Average for C34M02, C50M02",
                       kind="model")
    (HERE / "row_validation.json").write_text(json.dumps(row, indent=1, sort_keys=True) + "\n")
    ea = summary(HERE / "board/board_validation_earlier_avgfill.tsv")
    v, v43, e = summary(b45), summary(b43), summary(EARLIER)
    model = sorted(set(v["combined"]) - set(FILLS))
    vm = {k: v["combined"][k] for k in model}
    d_cr = paired(vm, e["combined"])
    d_nm = paired({k: v["nmse"][k] for k in model}, e["nmse"])
    d_gw = paired({k: v["gwcorr"][k] for k in model}, e["gwcorr"])
    f = lambda x: f"{x:.4g}"
    hdr = ["| entry | position of 11 | rank statistic | mean combined rank | median nMSE | median gwcorr | experiments scored |",
           "|---|---|---|---|---|---|---|"]
    line = lambda name, s, bold=False: (
        f"| {name} | {'**%d**' % s['position'] if bold else s['position']} | {f(s['rank_stat'])} | "
        f"{f(s['mean_combined'])} | {f(s['median_nmse'])} | {f(s['median_gwcorr'])} | {s['n_scored']} of 45 |")
    L = ["# t434 C22: recipe v1 on the genome-wide EIC validation board", "",
         "Written by `valboard.py` (from `runall.sh`). Board: the 45 EIC validation experiments, "
         "the organizers' 2019 truth, the 10 round-1 entries of MOESM6 (field of 11 with ours), "
         "eight ranked measures (msevar is not ranked: its round-1 weights are not reproduced). "
         "Recipe: `../recipe/recipe_v1.json` (see `../recipe/RECIPE.md`) on the train-only twin "
         "`base_mm_nd_trainonly` (D10), ceiling and rho fitted leaving the target's cell type out "
         "(`fits/loco_late.json`). C34M02 and C50M02 have no core; their rows are the round-1 "
         "Average (`DECISIONS.md`).", "",
         "## Headline: matched pair", "",
         "Both rows hold the same 2 Average rows for C34M02 and C50M02 and their own model on the "
         "other 43 experiments, so the two positions differ only by the 43 model tracks.", "",
         *hdr,
         line("recipe v1, 43 tracks + Average for C34M02, C50M02", v, True),
         line("earlier 1-of-11 entry (t390 `rcp_s0_depthcap`), 43 tracks + the same 2 Average rows", ea, True), "",
         "## Secondary boards", "", *hdr,
         line("recipe v1, 43 tracks, 2 unscored (worst rule)", v43),
         line("earlier entry as published on our leaderboard: its own model on all 45", e), "",
         "The earlier entry (leaderboard row `minicandi-seed0-chip-depthcap-20m`, eic.challenge, view "
         "validation, position 1) scored all 45 with its own model, fed each target's own depth "
         "(capped at 20 M for ChIP-seq) and its observed control "
         "(`cruxvault/results/t406/valdepth/REPORT.md`); recipe v1 feeds the recorded processing with "
         "the mixed control.", "",
         f"Paired per experiment (recipe v1 minus earlier, the {d_cr[3]} experiments with a recipe "
         "track; 95 % bootstrap over experiments, 10,000 draws):", "",
         "| measure | mean difference | 95 % interval |", "|---|---|---|",
         f"| combined rank (lower is better) | {f(d_cr[0])} | [{f(d_cr[1])}, {f(d_cr[2])}] |",
         f"| nMSE (lower is better) | {f(d_nm[0])} | [{f(d_nm[1])}, {f(d_nm[2])}] |",
         f"| gwcorr | {f(d_gw[0])} | [{f(d_gw[1])}, {f(d_gw[2])}] |", "",
         "Noise: this board is one 3-seed ensemble; no per-seed genome-wide board was scored. The "
         "seed noise measured on the pilot chromosomes for the same recipe is in "
         "`../arms/fork8/FORK8.md` (late fusion per-seed floored_mean_raw_r2 SD 0.0096).", "",
         f"Leaderboard: `row_validation.json` (method `{METHOD}`) is built by "
         "`tools.t434.board_rows.build_eic`; stamping it (`tools/leaderboard.py add`) is outside this "
         "chunk's files. After the stamp, `P tools/leaderboard.py position --board eic.challenge "
         f"--view validation --method {METHOD}` gives the position; the earlier row gives "
         "1 today.", "", look_line(), ""]
    (HERE / "VALBOARD.md").write_text("\n".join(L))
    print(f"recipe v1: {v['position']} of {v['n']}; earlier: {e['position']} of {e['n']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
