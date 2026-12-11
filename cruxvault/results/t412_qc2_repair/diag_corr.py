"""Diagnosis of the correlation interval of QC v2 on the training cross-validation folds only
(C13r). Reads no val row. Replays phase 1 of `realism2.calibrate` at the baseline interval
settings and dumps, per held-out training track: its covariates, its Pearson against every
reference cell, the Pearson matrix among those reference cells, their labs, and the raw
interval entry of every gate statistic.

    python diag_corr.py --real <tables> --features <h5> --exclude <txt> --out diag_cv.json
"""
import argparse
import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

from t412 import realism2 as R
from t412.covfx import common as CM


def main():
    ap = argparse.ArgumentParser()
    for k in ("--real", "--features", "--exclude", "--out"):
        ap.add_argument(k, required=True)
    ap.add_argument("--chroms", default="chr21")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--workers", type=int, default=1)
    a = ap.parse_args()
    P = dict(R.DEFAULT_INTERVAL)
    xids = CM._exclude_ids(a.exclude)
    rows = R.read_rows(a.real, xids)
    rows_train = [r for r in rows if r.get("in_eic") == "train"]   # val rows never enter
    by, base, views = R._ref_rows(rows_train, P)
    R._F = R.load_features(a.features, tuple(a.chroms.split(",")))
    cells = sorted({r.get("cell", "") for r in base})
    perm = np.random.default_rng(a.seed).permutation(len(cells))
    fold = {cells[i]: int(k % P["folds"]) for k, i in enumerate(perm)}
    lv = R._levels(base, by, P)
    tasks = R._thin_tasks(base, by, a.real, lv, P)
    tasks.update({r["measurement_id"]: (R.RZ.counts_path(r, a.real), []) for r in views})
    loaded = R.load_all(tasks, a.workers, a.seed)
    B = [R._rec(r, by, loaded) for r in base]
    V = [R._rec(r, by, loaded) for r in views]
    lab = {r["measurement_id"]: r.get("lab", "") for r in rows_train}
    out = []
    for f in range(P["folds"]):
        ref = R.build_reference([r for r in B if fold[r["cell"]] != f],
                                [r for r in V if fold[r["cell"]] != f], P)
        sup = R.support([r for r in rows_train if fold.get(r.get("cell", "")) != f])
        for t in B:
            if fold[t["cell"]] != f:
                continue
            s = R.score_track(t, ref, sup, lv, P)
            ch = R._corr_choice(ref, t["assay"], t["cov"]["log2_depth"], t["cell"],
                                P["corr_tol_log2"])
            cs = sorted(ch)
            tv = [R._pear(ref, "T:" + t["mid"], ch[c], t["l1k"], ref["l1k"][ch[c]]) for c in cs]
            M = [[R._pear(ref, ch[c], ch[d], ref["l1k"][ch[c]], ref["l1k"][ch[d]]) if c != d
                  else 1.0 for d in cs] for c in cs]
            out.append({"mid": t["mid"], "assay": t["assay"], "cls": t["cls"], "cell": t["cell"],
                        "lab": lab.get(t["mid"], ""), "fold": f, "cov": t["cov"],
                        "gated": s["gated"], "reason": s["reason"],
                        "ref_cells": cs, "ref_mids": [ch[c] for c in cs],
                        "ref_labs": [lab.get(ch[c]) or lab.get(
                            by[ch[c]].get("parent_measurement_id", ""), "") for c in cs],
                        "track_vs_ref": tv, "ref_matrix": M,
                        "stats": s["stats"]})
    Path(a.out).write_text(json.dumps(CM._jsonable({"folds": fold, "tracks": out})))
    print("tracks", len(out))


if __name__ == "__main__":
    sys.exit(main())
