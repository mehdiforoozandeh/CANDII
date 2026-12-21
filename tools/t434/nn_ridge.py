"""t434 next: the recipe's ridge with no neighbor cell types (cruxvault/results/t434/next/noneighbour).

The shipped ridge (`tools.t434.fusion ridge`) uses a ranking of cell types twice: for the 5
"nearest" predictors, and to break ties when it picks the 5 training cell types it is fitted on.
This tool refits one target with a rule that never ranks cell types:

    shipped   the shipped ridge, unchanged (ontology ranking; predictor sets `full` and
              `same_cell_average`), refitted here so that every mode shares chromosomes and bins
    top5      predictors: the same cell type's other assays and the cross-cell mean of the target
              assay. Fit cell types: the 5 with the most assays in common with the target cell
              type, ties by cell id. No nearest-cell predictor, no similarity, no ontology.
    all       the same predictors, fitted on every training cell type that has the target assay
              and at least one assay in common with the target cell type; the prediction is the
              mean of the per-cell-type regressions, as in the shipped ridge.

    nn_ridge.py --mode M --targets T --task-id i --tables measurements.tsv --average H5
                [--ontology O] [--chroms chr8,chr21] [--drop id,...] --out D
        -> D/pred/<set>/counts/<track>.h5 (group mu, at xcell_regress.COMMON_DEPTH), D/rows/fit_<track>.tsv

`--drop` names training libraries that are never read (default: the defective H3K4me3 library of
KMS-11, reads on 4 chromosomes only; the blend-fix lead dropped the same one). Training rows only:
the reader (`xcell_regress.Store`) refuses any other row, and the target cell type is left out of
every Average and every fit.
"""
from __future__ import annotations

import argparse
import contextlib
import sys
from pathlib import Path

MODES = ("shipped", "top5", "all")
DEFECT = "ENCSR539TKY.pooled.uniform.base"
SETS = {"shipped": ("full", "same_cell_average"), "top5": ("same_cell_average",),
        "all": ("same_cell_average",)}


def by_cell_id(store, query, candidates, chrom=None):
    """Drop-in for xcell_regress.rank_cells that reads no track: cell id order, no similarity."""
    return [(c, None) for c in sorted(candidates)]


@contextlib.contextmanager
def patched(mode: str, ontology=None, drop=()):
    """xcell_regress set up for `mode`; every changed name is restored on exit."""
    from tools.t406 import xcell_regress as XR
    from tools.t409 import late as LT
    from tools.t434 import fusion as F
    if mode not in MODES:
        raise SystemExit(f"mode {mode!r} not in {MODES}")
    names = ("rank_cells", "fit_cells", "MODELS", "FIT_COLS", "N_NEAREST")
    keep = {k: getattr(XR, k) for k in names}
    members0, average0, kept0 = XR.Store.members, XR.Store.average, F.kept_inputs
    drop = set(drop)
    try:
        if mode == "shipped":
            if not ontology:
                raise SystemExit("mode shipped needs --ontology")
            XR.rank_cells = LT.ontology_ranker(LT.read_ontology(ontology), keep["rank_cells"])
        else:
            XR.rank_cells = by_cell_id
            XR.N_NEAREST = 0
            if mode == "all":             # fit_cells binds its limit at definition: wrap it
                XR.fit_cells = lambda store, cell, assay, kept, sim: \
                    keep["fit_cells"](store, cell, assay, kept, sim, n=10 ** 6)
        XR.MODELS = {k: keep["MODELS"][k] for k in SETS[mode]}
        XR.FIT_COLS = [c for c in keep["FIT_COLS"]
                       if not c.startswith("r_fit_") or c[len("r_fit_"):] in XR.MODELS]
        if drop:
            XR.Store.members = lambda self, assay: {c: m for c, m in members0(self, assay).items()
                                                    if m not in drop}
            XR.Store.average = leave_out_mean    # the stored n_cells no longer equals the members
            F.kept_inputs = lambda meas, avg, tgt: [m for m in kept0(meas, avg, tgt)
                                                    if m not in drop]
        yield XR
    finally:
        for k, v in keep.items():
            setattr(XR, k, v)
        XR.Store.members, XR.Store.average, F.kept_inputs = members0, average0, kept0


def leave_out_mean(store, assay, chrom, exclude_cells):
    """xcell_regress.Store.average without its n_cells check (a dropped member changes the count):
    the mean rate at COMMON_DEPTH of the members whose cell is not in `exclude_cells`."""
    import numpy as np
    keep = [m for c, m in sorted(store.members(assay).items()) if c not in exclude_cells]
    s = np.zeros(store.length(chrom), np.float64)
    for m in keep:
        s += store.counts(m, chrom)
    return s / len(keep) if keep else s


def fit_target(mode, target_row, tables, average, chroms, out, ontology=None, drop=(DEFECT,)):
    """Fit and predict one target (a row of a targets file); returns the fit rows."""
    from tools.t434 import fusion as F
    track, out = target_row["track"], Path(out)
    with patched(mode, ontology, drop) as XR:
        meas = {r["measurement_id"]: r for r in XR.read_tsv(tables)}
        tgt = F.target_of(target_row, meas, tables)
        kept = F.kept_inputs(meas, average, tgt)
        if not kept:
            raise SystemExit(f"{track}: no kept input")
        store = XR.Store(tables, average, chroms)
        pred, rows = XR.run_target(store, dict(
            track=track, cell=tgt["cell"], assay=tgt["assay"],
            measurement_id=target_row["measurement_id"], depth_reads=XR.COMMON_DEPTH,
            kept_inputs=kept))
        if target_row["measurement_id"] in store.reads or set(drop) & set(store.reads):
            raise SystemExit(f"{track}: the target or a dropped library was read")
        for name, mu in pred.items():
            XR.write_counts(out / "pred" / name / "counts" / f"{track}.h5", mu)
        XR.write_tsv(out / "rows" / f"fit_{track}.tsv", XR.FIT_COLS, rows)
    return rows


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=MODES, required=True)
    ap.add_argument("--targets", required=True)
    ap.add_argument("--task-id", type=int, required=True)
    ap.add_argument("--tables", required=True)
    ap.add_argument("--average", required=True)
    ap.add_argument("--ontology")
    ap.add_argument("--chroms", default="chr8,chr21")
    ap.add_argument("--drop", default=DEFECT)
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    from tools.t434 import fusion as F
    t = F.read_tsv(a.targets)[a.task_id]
    track, out = t["track"], Path(a.out)
    if all((out / "pred" / s / "counts" / f"{track}.h5").is_file() for s in SETS[a.mode]) \
            and (out / "rows" / f"fit_{track}.tsv").is_file():
        print(f"skip: {track} exists", flush=True)
        return 0
    rows = fit_target(a.mode, t, a.tables, a.average, F.chrom_list(a.chroms), out, a.ontology,
                      [m for m in a.drop.split(",") if m])
    print(f"{track}: mode {a.mode}, {sum(r['role'] == 'fit' for r in rows)} fit cell types, "
          f"{rows[-1]['seconds']} s", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
