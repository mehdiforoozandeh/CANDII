"""t434 ceiling sweep: choose a ceiling per validation target from the per-ceiling boards.

    python -m tools.t434.capsweep select --boards <dir of cap_<c>.tsv> --targets targets.tsv --out <dir>

Each cap_<c>.tsv is the frozen scorer's board_validation.tsv of the sweep folder of ceiling c.
The selection statistic is the board's per-experiment combined rank (lower is better). Rules
(run_state DECISIONS D90, written before any sweep score was read):
  primary  the ceiling with the lowest mean combined rank over the same assay's targets in OTHER
           cell types; with fewer than MIN_FIT such targets, over the same mark group's targets in
           other cell types; a tie goes to the larger ceiling
  group    the mark group only (sensitivity, reported)
  oracle   each experiment's own best ceiling (upper bound, never shipped)
  all      the all-validation fit of the primary rule (no cell left out): the blind entry's values
Writes choice_<rule>.tsv (track, ceiling) and SWEEP.tsv (ceiling x measure mean rank).
"""
from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path

from tools.t406 import recipe as T6

MIN_FIT = 2
MEASURES = ("mse", "gwcorr", "gwspear", "mseprom", "msegene", "mseenh", "mse1obs", "mse1imp")


def ceil_of(name: str) -> float:
    return math.inf if name == "inf" else float(name)


def read_boards(d: Path, prefix: str = "cap") -> dict:
    """{ceiling name: {experiment: {measure: (value, rank)}}}"""
    out = {}
    for f in sorted(d.glob(f"{prefix}_*.tsv")):
        b = {}
        with open(f) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                if r["experiment"]:
                    rk = r["rank_among_entrants"]
                    b.setdefault(r["experiment"], {})[r["measure"]] = (float(r["value"]), float(rk) if rk else math.nan)
        out[f.stem[len(prefix) + 1:]] = b
    return out


def best(boards: dict, fit: list[str]) -> str:
    """Ceiling with the lowest mean combined rank over `fit`; a tie goes to the larger ceiling."""
    m = {c: sum(b[t]["combined_rank"][0] for t in fit) / len(fit) for c, b in boards.items()}
    lo = min(m.values())
    return max((c for c in m if m[c] <= lo + 1e-12), key=ceil_of)


def choose(boards: dict, targets: list[dict], rule: str, control: str = "inf") -> dict:
    out = {}
    for t in targets:
        if rule == "oracle":
            out[t["track"]] = best(boards, [t["track"]])
            continue
        others = [u for u in targets if rule == "all" or u["cell"] != t["cell"]]
        fit = [u["track"] for u in others if u["assay"] == t["assay"]]
        if rule == "global":
            fit = [u["track"] for u in others]
        elif rule == "group" or len(fit) < MIN_FIT:
            fit = [u["track"] for u in others if u["group"] == t["group"]]
        out[t["track"]] = best(boards, fit) if fit else control
    return out


def cmd_select(a):
    boards = read_boards(Path(a.boards), a.prefix)
    if a.control not in boards:
        raise SystemExit(f"{a.boards}: no {a.prefix}_{a.control}.tsv")
    with open(a.targets) as fh:
        targets = [dict(r, group=T6.mark_group(r["assay"], r["assay_class"]))
                   for r in csv.DictReader(fh, delimiter="\t")]
    targets = [t for t in targets if all(t["track"] in b for b in boards.values())]
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    names = sorted(boards, key=ceil_of)
    with open(out / "SWEEP.tsv", "w") as fh:
        fh.write("ceiling\tn\tcombined_rank\t" + "\t".join(f"rank_{m}" for m in MEASURES) + "\n")
        for c in names:
            b = boards[c]
            tr = [t["track"] for t in targets]
            row = [sum(b[t]["combined_rank"][0] for t in tr) / len(tr)]
            row += [sum(b[t][m][1] for t in tr) / len(tr) for m in MEASURES]
            fh.write(f"{c}\t{len(tr)}\t" + "\t".join(f"{v:.4f}" for v in row) + "\n")
    for rule in ("primary", "group", "global", "oracle", "all"):
        ch = choose(boards, targets, "assay" if rule == "primary" else rule, a.control)
        with open(out / f"choice_{rule}.tsv", "w") as fh:
            fh.write("track\tceiling\tassay\tgroup\tcombined_rank\tcombined_rank_no_ceiling\n")
            for t in targets:
                c = ch[t["track"]]
                fh.write(f"{t['track']}\t{c}\t{t['assay']}\t{t['group']}\t"
                         f"{boards[c][t['track']]['combined_rank'][0]:g}\t"
                         f"{boards[a.control][t['track']]['combined_rank'][0]:g}\n")
        m = sum(boards[ch[t["track"]]][t["track"]]["combined_rank"][0] for t in targets) / len(targets)
        print(f"{rule}: mean combined rank {m:.4f} over {len(targets)} model experiments")
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="tools.t434.capsweep", description=__doc__.split("\n")[0])
    sp = ap.add_subparsers(dest="cmd", required=True)
    p = sp.add_parser("select")
    p.add_argument("--boards", required=True)
    p.add_argument("--targets", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--prefix", default="cap", help="board file prefix: cap (ceiling) or rho (shrinkage factor)")
    p.add_argument("--control", default="inf", help="the swept value that is the matched control")
    p.set_defaults(fn=cmd_select)
    a = ap.parse_args(argv)
    return a.fn(a)


if __name__ == "__main__":
    raise SystemExit(main())
