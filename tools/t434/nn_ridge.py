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

    lowrank   the rule of `all`, with the cross-cell mean replaced by a low-rank cross-cell
              predictor (class LowRank): the mean plus k principal directions of the target assay
              over the other training cell types, mixed by a cell code of k numbers. The code is
              computed from the target cell type's own measured assays (never from the target
              assay): the cell is written as a combination of the other cell types in its measured
              assays, with the combination held in the span of the k directions, and the same
              combination is applied to the target assay. No list of neighbors, no gradient step.
    Modes `all` and `lowrank` also write the set `average_only`: the cross-cell predictor alone
    (the mean, or the low-rank predictor), through a one-predictor regression per fit cell type.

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

MODES = ("shipped", "top5", "all", "lowrank")
DEFECT = "ENCSR539TKY.pooled.uniform.base"
SETS = {"shipped": ("full", "same_cell_average"), "top5": ("same_cell_average",),
        "all": ("same_cell_average", "average_only"),
        "lowrank": ("same_cell_average", "average_only")}
GROUPS = {"average_only": ("average",)}      # predictor groups of the sets xcell_regress lacks


class LowRank:
    """The low-rank cross-cell predictor of one plan (see the module docstring), in the ridge's
    feature space (log1p of counts at COMMON_DEPTH).

    For target assay a and the member cell types J that are not left out: u_j = log1p(track j),
    r_j = u_j - mean_J(u). The top k eigenvectors alpha_1..k of the Gram matrix of r over sampled
    bins span the cell-weight space. The cell code beta (k numbers) solves, over the plan cell's
    measured assays b and the sampled bins,
        u_cell,b - mean_Jb(u_b)  ~  sum_k beta_k sum_{j in Jb} alpha_kj (u_j,b - mean_Jb(u_b)),
    Jb = the cell types of J that have b; each assay is weighted by 1 / var of its left side.
    The predictor is log1p(Average) + sum_j w_j r_j with w = sum_k beta_k alpha_k. With fewer than
    3 member cell types, or no usable assay, w = 0 and the predictor is the mean."""

    def __init__(self, store, k=3, n_sample=200_000, shrink=1e-3):
        from tools.t406 import xcell_regress as XR
        self.XR, self.store, self.k, self.shrink = XR, store, int(k), float(shrink)
        self.bins = XR.sample_bins({c: store.length(c) for c in store.chroms}, n_sample, seed=1)
        self._s, self._w, self.codes = {}, {}, {}

    def sample(self, mid):
        import numpy as np
        if mid not in self._s:
            parts = []
            for c in self.store.chroms:
                held = (mid, c) in self.store._cache
                parts.append(np.log1p(self.store.counts(mid, c))[self.bins[c]].astype(np.float32))
                if not held:                      # keep the full-track cache as the caller left it
                    self.store._cache.pop((mid, c), None)
            self._s[mid] = np.concatenate(parts)
        return self._s[mid]

    def weights(self, plan):
        """([member measurement ids], w) of one plan; cached per (cell, left-out set)."""
        import numpy as np
        key = (plan.cell, frozenset(plan.exclude))
        if key in self._w:
            return self._w[key]
        mem = {c: m for c, m in sorted(self.store.members(plan.assay).items()) if c not in plan.exclude}
        cells, mids = list(mem), list(mem.values())
        w, beta, used = np.zeros(len(cells)), [], []
        k = min(self.k, len(cells) - 2)
        if k >= 1:
            R = np.stack([self.sample(m) for m in mids]).astype(np.float64)
            R -= R.mean(0)
            lam, vec = np.linalg.eigh(R @ R.T / R.shape[1])
            alpha = vec[:, ::-1][:, :k]                                   # [n cells, k]
            A, rhs = np.zeros((k, k)), np.zeros(k)
            for b, m in sorted(plan.same.items()):
                mb = self.store.members(b)
                idx = [i for i, c in enumerate(cells) if c in mb]
                if len(idx) < 2:
                    continue
                Ub = np.stack([self.sample(mb[cells[i]]) for i in idx]).astype(np.float64)
                mu = Ub.mean(0)
                y = self.sample(m).astype(np.float64) - mu
                v = float(y.var())
                if not v > 0:
                    continue
                Dm = alpha[idx].T @ (Ub - mu)                              # [k, bins]
                A += Dm @ Dm.T / v
                rhs += Dm @ y / v
                used.append(b)
            if used:
                A += self.shrink * np.trace(A) / k * np.eye(k)
                beta = np.linalg.solve(A, rhs)
                w = alpha @ beta
        self.codes[plan.cell] = {"k": int(max(k, 0)), "beta": [float(x) for x in beta],
                                 "assays_used": used, "n_member_cells": len(cells),
                                 "weights": {c: float(x) for c, x in zip(cells, w)}}
        self._w[key] = (mids, w)
        return self._w[key]

    def column(self, plan, chrom):
        """The predictor of `plan` on one chromosome, float64 [L]."""
        import numpy as np
        mids, w = self.weights(plan)
        out = np.log1p(self.store.average(plan.assay, chrom, plan.exclude))
        if mids and np.any(w):
            acc, tot = np.zeros_like(out), np.zeros_like(out)
            for m, x in zip(mids, w):
                u = np.log1p(self.store.counts(m, chrom))
                acc += x * u
                tot += u
            out = out + acc - w.sum() * tot / len(mids)
        return out


def by_cell_id(store, query, candidates, chrom=None):
    """Drop-in for xcell_regress.rank_cells that reads no track: cell id order, no similarity."""
    return [(c, None) for c in sorted(candidates)]


@contextlib.contextmanager
def patched(mode: str, ontology=None, drop=(), rank=3):
    """xcell_regress set up for `mode`; every changed name is restored on exit."""
    from tools.t406 import xcell_regress as XR
    from tools.t409 import late as LT
    from tools.t434 import fusion as F
    if mode not in MODES:
        raise SystemExit(f"mode {mode!r} not in {MODES}")
    names = ("rank_cells", "fit_cells", "MODELS", "FIT_COLS", "N_NEAREST", "features")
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
            if mode in ("all", "lowrank"):   # fit_cells binds its limit at definition: wrap it
                XR.fit_cells = lambda store, cell, assay, kept, sim: \
                    keep["fit_cells"](store, cell, assay, kept, sim, n=10 ** 6)
        XR.MODELS = {k: (GROUPS[k] if k in GROUPS else keep["MODELS"][k]) for k in SETS[mode]}
        XR.FIT_COLS = [c for c in keep["FIT_COLS"] if not c.startswith("r_fit_")] \
            + [f"r_fit_{k}" for k in XR.MODELS]
        XR.lowrank = None
        if mode == "lowrank":
            state = {}

            def features(store, plan, chrom):
                if state.get("store") is not store:
                    state["store"], state["lr"] = store, LowRank(store, rank)
                    XR.lowrank = state["lr"]
                X = keep["features"](store, plan, chrom)
                X[:, XR.columns(plan.kept_assays)["average"][0]] = state["lr"].column(plan, chrom)
                return X
            XR.features = features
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
        XR.lowrank = None


def leave_out_mean(store, assay, chrom, exclude_cells):
    """xcell_regress.Store.average without its n_cells check (a dropped member changes the count):
    the mean rate at COMMON_DEPTH of the members whose cell is not in `exclude_cells`."""
    import numpy as np
    keep = [m for c, m in sorted(store.members(assay).items()) if c not in exclude_cells]
    s = np.zeros(store.length(chrom), np.float64)
    for m in keep:
        s += store.counts(m, chrom)
    return s / len(keep) if keep else s


def fit_target(mode, target_row, tables, average, chroms, out, ontology=None, drop=(DEFECT,),
               rank=3):
    """Fit and predict one target (a row of a targets file); returns the fit rows."""
    from tools.t434 import fusion as F
    track, out = target_row["track"], Path(out)
    with patched(mode, ontology, drop, rank) as XR:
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
        if XR.lowrank is not None:
            import json
            (out / "code").mkdir(parents=True, exist_ok=True)
            (out / "code" / f"{track}.json").write_text(json.dumps(
                {"track": track, "rank": rank, "target_cell": tgt["cell"],
                 "cells": XR.lowrank.codes}, indent=1) + "\n")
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
    ap.add_argument("--rank", type=int, default=3, help="mode lowrank: the number of directions")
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
                      [m for m in a.drop.split(",") if m], a.rank)
    print(f"{track}: mode {a.mode}, {sum(r['role'] == 'fit' for r in rows)} fit cell types, "
          f"{rows[-1]['seconds']} s", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
