"""Round 7 diagnosis (t412 plan v6, chunk C24r7): each failing covariate effect against its real
reference, before any generator change. CPU only; run on Solar by diag_job.sh. Reads the v1
effects reference and the scorer's own functions (tools/t412/qc2_effects.py, unchanged).

  python diag.py --real <real tables> --features <h5> --exclude <pefold list>
      --reference <effects_ref.json> --synthetic <set tables> [<set tables> ...] --out diag.json

Writes one json:
  real_pairs     per effects key, class, split and parent run type: real pair counts; the same
                 for the PE-fold experiments the exclusion list removes (never used further).
  nodedup_meta   real train nodedup pairs: duplicate share r = view reads / parent reads - 1,
                 parent PBC1, PBC2, NRF (per class: median and n).
  bins           per pair (real train mapq0, readlen and nodedup pairs; every synthetic pair of
                 those keys): extra reads per GC decile and per mappability stratum as a share
                 of the pair's extra reads (ratio of sums; no pseudocount, so no depth null is
                 needed), and the share of view reads in bins where the parent is zero.
  runtype_score  per synthetic set: the scorer's `score_values` on all pairs, on pairs with a
                 single-end parent and on pairs with a paired-end parent (number of failing
                 statistics per key and class).
"""
from __future__ import annotations

import argparse
import json
import multiprocessing as mp
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

TOOLS = Path(__file__).resolve().parents[3] / "tools"
sys.path.insert(0, str(TOOLS))
from t412 import qc2_effects as QE  # noqa: E402
from t412 import realism as RZ  # noqa: E402
from t412.covfx import common as CM  # noqa: E402

BIN_KEYS = ("mapq0", "readlen", "nodedup")
_F: dict = {}


def _num(x):
    try:
        v = float(x)
        return v if np.isfinite(v) else None
    except (TypeError, ValueError):
        return None


def real_pair_counts(rows: list) -> dict:
    c = Counter()
    for split in ("train", "val", "test"):
        for cls, key, f, p, r in QE.real_pairs(rows, split):
            c[(key, cls, split, p.get("run_type", ""), p.get("read_length", ""))] += 1
    out = defaultdict(list)
    for (key, cls, split, rt, rl), n in sorted(c.items()):
        out[key].append({"class": cls, "split": split, "run_type": rt, "read_length": rl, "n": n})
    return dict(out)


def nodedup_meta(rows: list) -> dict:
    g = defaultdict(lambda: defaultdict(list))
    for cls, key, f, p, r in QE.real_pairs(rows, "train"):
        if key != "nodedup":
            continue
        dp, dv = _num(p.get("depth_reads")), _num(r.get("depth_reads"))
        if dp and dv:
            g[cls]["r"].append(dv / dp - 1.0)
        for k in ("pbc1", "pbc2", "nrf"):
            x = _num(p.get(k))
            if x is None:
                x = _num(r.get(k))
            if x is not None:
                g[cls][k].append(x)
    return {cls: {k: {"median": float(np.median(v)), "q25": float(np.percentile(v, 25)),
                      "q75": float(np.percentile(v, 75)), "n": len(v)} for k, v in d.items() if v}
            for cls, d in g.items()}


def _bins_work(task):
    src, cls, key, ppath, vpath = task
    F = _F
    v = F["valid"]
    p = RZ.load_counts(ppath, F)
    w = RZ.load_counts(vpath, F)
    sp, sw = float(p[v].sum()), float(w[v].sum())
    if sp <= 0 or sw <= 0:
        return None
    q = sw / sp
    out = {"src": src, "class": cls, "key": key, "q": q}
    for name, lab, n in (("gc", F["gcbin"], CM.N_GC), ("map", F["mapcls"], CM.N_MAP)):
        lb = lab[v]
        P = np.bincount(lb, weights=p[v], minlength=n)[:n]
        W = np.bincount(lb, weights=w[v], minlength=n)[:n]
        # extra reads of bin b over those expected at the pair's depth ratio, as a share of the
        # parent's reads in b: (W_b - P_b) / P_b - (q - 1), i.e. 0 when the extra reads follow
        # the parent; and the raw per-bin excess W_b / P_b - 1
        with np.errstate(invalid="ignore", divide="ignore"):
            ex = np.where(P > 0, W / P - 1.0, np.nan)
        out[f"{name}_excess"] = [None if not np.isfinite(x) else float(x) for x in ex]
    z = p[v] == 0
    out["zero_share_view"] = float(w[v][z].sum() / sw)
    out["zero_frac_parent"] = float(z.mean())
    return out


def bin_measures(real_rows, real_root, syn_sets, xids, workers) -> list:
    tasks = []
    for cls, key, f, p, r in QE.real_pairs(real_rows, "train"):
        if key in BIN_KEYS:
            tasks.append(("real", cls, key, RZ.counts_path(p, real_root),
                          RZ.counts_path(r, real_root)))
    for syn in syn_sets:
        rows = QE._load_rows(syn, xids)
        for cls, key, f, p, r in QE.synthetic_pairs(rows):
            if key in BIN_KEYS:
                tasks.append((syn.parent.parent.name, cls, key, RZ.counts_path(p, syn),
                              RZ.counts_path(r, syn)))
    with mp.get_context("fork").Pool(workers) as pool:
        res = pool.map(_bins_work, tasks, chunksize=1)
    return [x for x in res if x]


def _summ(scored: dict) -> dict:
    out = {}
    for key, kv in scored["covariates"].items():
        for cls, cv in kv["classes"].items():
            st = cv.get("stats", {})
            fails = sorted(s for s, e in st.items() if e.get("status") == "fail")
            out[f"{key}|{cls}"] = {"status": cv["status"], "n_syn": cv["n_syn_pairs"],
                                   "n_fail": len(fails), "n_stats": len(st), "fails": fails}
    return out


def runtype_score(syn, ref, xids, features, chroms, workers) -> dict:
    rows = QE._load_rows(syn, xids)
    pairs = QE.synthetic_pairs(rows)
    vals = QE.compute_values(pairs, syn, features, chroms, workers)
    res = {}
    for name, keep in (("all", lambda rt: True), ("single", lambda rt: rt != "paired-ended"),
                       ("paired", lambda rt: rt == "paired-ended")):
        sub = [v for pr, v in zip(pairs, vals) if keep(pr[3].get("run_type", ""))]
        res[name] = _summ(QE.score_values(ref, sub))
    return res


def main(argv=None) -> int:
    global _F
    ap = argparse.ArgumentParser()
    ap.add_argument("--real", required=True)
    ap.add_argument("--features", required=True)
    ap.add_argument("--exclude", required=True)
    ap.add_argument("--reference", required=True)
    ap.add_argument("--synthetic", nargs="+", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--chroms", default="chr21")
    ap.add_argument("--workers", type=int, default=8)
    a = ap.parse_args(argv)
    chroms = tuple(a.chroms.split(","))
    real = Path(a.real)
    xids = QE._xids(a.exclude)
    all_rows = RZ.read_tsv(real / "measurements.tsv")
    ff_rows = [r for r in all_rows if not RZ.excluded(r, xids)]
    x_rows = [r for r in all_rows if RZ.excluded(r, xids)]
    doc = {"real_pairs": real_pair_counts(ff_rows),
           "real_pairs_pefold_excluded": real_pair_counts(x_rows),
           "nodedup_meta": nodedup_meta(ff_rows)}
    print("metadata done", flush=True)
    _F = RZ.load_features(a.features, chroms)
    syn = [Path(s) for s in a.synthetic]
    doc["bins"] = bin_measures(ff_rows, real, syn, xids, a.workers)
    print("bins done", len(doc["bins"]), flush=True)
    ref = json.loads(Path(a.reference).read_text())
    doc["runtype_score"] = {}
    for s in syn:
        doc["runtype_score"][s.parent.parent.name] = runtype_score(s, ref, xids, a.features,
                                                                    chroms, a.workers)
        print("runtype score done", s, flush=True)
    Path(a.out).write_text(json.dumps(doc, indent=1, sort_keys=True) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
