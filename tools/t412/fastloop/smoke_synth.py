"""t412 fast loop smoke: a tiny synthetic data root (minicandi/synth.py) laid out like the real one.

    python tools/t412/fastloop/smoke_synth.py --root <dir>
    -> <root>/genome, <root>/measurements, <root>/tables/synth_c3, <root>/eval/sparse_evalset.json
       (onion_eval/evalset.py build), then `prep.py eval` into <root>/eval/fastloop

Changes to the synth.py tables so every fast-loop rule has something to act on: cell s5's
H3K27ac experiment gets the lab "Michael Snyder, Stanford" (a shifted-setup holdout; the lab is
appended to the vocabulary); every other base row becomes single-ended 36 bp; every non-control row of cells s0-s4 cites its cell's control base
row (control_measurement_id), so cell s5's control is uncited and dropped.
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

_HERE = Path(__file__).resolve().parent
_TOOLS = _HERE.parents[1]
for p in (str(_TOOLS), str(_HERE)):
    if p not in sys.path:
        sys.path.insert(0, p)

from minicandi import contract as K  # noqa: E402
from minicandi.dataset import MEASUREMENT_COLUMNS  # noqa: E402
from minicandi.synth import make_synthetic_tables  # noqa: E402

CHROM_BINS = {"chr1": 12288, "chr8": 8192, "chr21": 4096}


def make(root: Path) -> Path:
    t = make_synthetic_tables(root, n_cells=6, blind_tracks=(), chrom_bins=CHROM_BINS,
                              name="synth_c3")
    mp = t / "measurements.tsv"
    rows = list(csv.DictReader(open(mp, encoding="utf-8"), delimiter="\t"))
    ctl = {r["cell"]: r["measurement_id"] for r in rows
           if r["assay"] == K.CONTROL and not r["arm_knob"]}
    for r in rows:
        if r["cell"] == "s5" and r["assay"] == "H3K27ac":
            r["lab"] = "Michael Snyder, Stanford"
        elif not r["arm_knob"]:
            r["run_type"], r["read_length"] = "single-ended", "36"
        if r["assay"] != K.CONTROL and r["cell"] != "s5":
            r["control_measurement_id"] = ctl[r["cell"]]
    with open(mp, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(MEASUREMENT_COLUMNS), delimiter="\t",
                           lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    cj = t / "covariates.json"
    cov = json.loads(cj.read_text())
    cov["vocab"]["lab"] = cov["vocab"]["lab"] + ["Michael Snyder, Stanford"]
    cj.write_text(json.dumps(cov, indent=1))
    return t


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--root", required=True)
    a = ap.parse_args(argv)
    root = Path(a.root)
    t = make(root)
    from onion_eval import evalset as E
    ev_path = root / "eval" / "sparse_evalset.json"
    E.build(t, ev_path, n_regions=6, n_fit_regions=2, region_bins=2048, seed=0)
    import prep
    return prep.main(["eval", "--tables", str(t), "--evalset", str(ev_path),
                      "--out", str(root / "eval" / "fastloop")])


if __name__ == "__main__":
    sys.exit(main())
