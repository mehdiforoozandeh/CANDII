"""t434: the ridge of tools/t434/fusion.py, fitted with nested predictor groups (pilot board).

One target, fitted exactly as `tools.t434.fusion ridge` fits it (same kept inputs, same fit cell
types, same ontology ordering of neighbors, same bins, same ridge), but every predictor set is
kept, and one set is added:

    same_cell           the other assays of the target cell type (each, and its 21-bin mean)
    same_cell_average   plus the mean of the target assay over the other training cell types
    full                plus the target assay in the 5 nearest cell types (the shipped ridge)
    nearest             the 5 nearest cell types and their mean only (no same-cell assay, no
                        separate cross-cell mean column)

    ridge_split.py --targets T --task-id i --tables M --average H5 --ontology O --chroms C --out D
        -> D/pred/<set>/counts/<track>.h5, D/rows/fit_<track>.tsv, and for `fusion blend --ridge`
           D/view_<set>/pred/full/counts/<track>.h5 (a link) with D/view_<set>/rows

Training rows only: the reader (xcell_regress.Store) refuses any other row.
"""
from __future__ import annotations

import argparse
import os
import sys
from pathlib import Path

SETS = ("same_cell", "same_cell_average", "full", "nearest")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--targets", required=True)
    ap.add_argument("--task-id", type=int, required=True)
    ap.add_argument("--tables", required=True)
    ap.add_argument("--average", required=True)
    ap.add_argument("--ontology", required=True)
    ap.add_argument("--chroms", default="chr1,chr8,chr21")
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    from tools.t406 import xcell_regress as XR
    from tools.t409 import late as LT
    from tools.t434 import fusion as F
    XR.MODELS = dict(XR.MODELS, nearest=("nearest",))
    XR.FIT_COLS = list(XR.FIT_COLS) + ["r_fit_nearest"]
    t = F.read_tsv(a.targets)[a.task_id]
    track = t["track"]
    out = Path(a.out)
    done = all((out / "pred" / s / "counts" / f"{track}.h5").is_file() for s in SETS)
    if not done:
        meas = {r["measurement_id"]: r for r in XR.read_tsv(a.tables)}
        tgt = F.target_of(t, meas, a.tables)
        kept = F.kept_inputs(meas, a.average, tgt)
        if not kept:
            raise SystemExit(f"{track}: no kept input")
        inp = out / "inputs" / track
        F.write_tsv(inp / "assignment.tsv", ["track", "measurement_id", "kept_inputs"],
                    [{"track": track, "measurement_id": t["measurement_id"],
                      "kept_inputs": ",".join(kept)}])
        F.write_tsv(inp / "index.tsv", ["board", "track", "cell", "assay_name", "measurement_id",
                                        "depth_reads"],
                    [{"board": "validation", "track": track, "cell": tgt["cell"],
                      "assay_name": tgt["assay"], "measurement_id": t["measurement_id"],
                      "depth_reads": repr(XR.COMMON_DEPTH)}])
        LT.main(["predict", "--pool", "ontology", "--ontology", a.ontology, "--task", "0",
                 "--assignment", str(inp / "assignment.tsv"), "--index", str(inp / "index.tsv"),
                 "--tables", a.tables, "--average", a.average, "--out", str(out),
                 "--chroms", *F.chrom_list(a.chroms)])
    for s in SETS:
        v = out / f"view_{s}" / "pred" / "full" / "counts"
        v.mkdir(parents=True, exist_ok=True)
        (out / f"view_{s}" / "rows").mkdir(exist_ok=True)
        link = v / f"{track}.h5"
        if not link.exists():
            os.symlink(out / "pred" / s / "counts" / f"{track}.h5", link)
    return 0


if __name__ == "__main__":
    sys.exit(main())
