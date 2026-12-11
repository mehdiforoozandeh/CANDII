"""t409 late fusion: the ChromImpute-like regression (tools/t406/xcell_regress.py) blended with
miniCANDI's prediction after both are made.

    python -m tools.t409.late predict <xcell_regress predict args> [--pool empirical|ontology|random
        --ontology ontology.tsv]
        -> xcell_regress's outputs. `ontology` reorders every nearest-cell list (the target's
           and each fit cell's): the cells close to the query cell in ontology.tsv first, by score,
           ties by xcell_regress's own similarity order; then the rest in that order. `empirical`
           is xcell_regress unchanged. `random` orders every list at random (fixed seed), a
           control with the same feature count and no similarity. --n-nearest sets xcell_regress's N_NEAREST (default 5).
    python -m tools.t409.late blend --a DIR --b DIR --out DIR [--weight-a 0.5]
        [--rescale-b DEPTH --index tracks.tsv]
        -> DIR/counts/<track>.h5, group mu: expm1(w log1p(mu_a) + (1 - w) log1p(mu_b)) per bin,
           for every track in both DIR/counts. Both must be at one depth on one grid.
           --rescale-b multiplies b by DEPTH / the track's validation depth_reads in tracks.tsv:
           xcell_regress writes the target's observed depth, the fair protocol 50 M reads.

Why a fixed blend and not a ridge fit with miniCANDI as a feature (decision 2026-12-08,
DECISIONS.md): xcell_regress fits on training cells standing in for the target, and miniCANDI's
prediction of a training cell's own track is in-sample (it trained on that track); a fit on the
validation targets would read validation truth. A fixed equal-weight blend reads neither.
"""
from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

import numpy as np

_ROOT = Path(__file__).resolve().parents[2]
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))

from tools.t406 import xcell_regress as XR  # noqa: E402


def read_ontology(path) -> dict:
    out: dict[str, dict[str, float]] = {}
    with open(path, newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            out.setdefault(r["cell"], {})[r["other"]] = float(r["score"])
    return out


def ontology_ranker(close: dict, base=XR.rank_cells):
    """A drop-in for XR.rank_cells that puts the query cell's close cells first."""
    def rank(store, query: dict, candidates, chrom=XR.SIM_CHROM):
        ranked = base(store, query, candidates, chrom)
        if not query:
            return ranked
        cells = {store.cell(m) for m in query.values()}
        if len(cells) != 1:
            raise SystemExit(f"ontology pool: query tracks of {sorted(cells)}, want one cell")
        near = close.get(cells.pop(), {})
        pos = {c: i for i, (c, _) in enumerate(ranked)}
        return sorted(ranked, key=lambda cs: (0 if cs[0] in near else 1,
                                              -near.get(cs[0], 0.0), pos[cs[0]]))
    return rank


def random_ranker(seed: int = 0, base=XR.rank_cells):
    """A drop-in for XR.rank_cells that orders the candidates at random: a control for the
    neighbour pools, with the same number of nearest-cell features but no similarity. The order
    is fixed by the seed, the query cell and the candidate set, so a rerun is identical."""
    import zlib

    def rank(store, query: dict, candidates, chrom=XR.SIM_CHROM):
        ranked = sorted(base(store, query, candidates, chrom), key=lambda cs: cs[0])
        cells = sorted({store.cell(m) for m in query.values()})
        key = zlib.crc32("|".join([str(seed), *cells, *(c for c, _ in ranked)]).encode())
        order = np.random.default_rng(key).permutation(len(ranked))
        return [ranked[i] for i in order]
    return rank


def cmd_predict(argv) -> int:
    ap = argparse.ArgumentParser(add_help=False)
    ap.add_argument("--pool", choices=["empirical", "ontology", "random"], default="empirical")
    ap.add_argument("--ontology")
    ap.add_argument("--n-nearest", type=int)
    a, rest = ap.parse_known_args(argv)
    if a.n_nearest:
        XR.N_NEAREST = a.n_nearest   # read at run time by every xcell_regress plan and feature
    if a.pool == "ontology":
        if not a.ontology:
            raise SystemExit("--pool ontology needs --ontology")
        XR.rank_cells = ontology_ranker(read_ontology(a.ontology))
    elif a.pool == "random":
        XR.rank_cells = random_ranker()
    return XR.main(["predict", *rest])


def blend(mu_a: dict, mu_b: dict, w: float) -> dict:
    if sorted(mu_a) != sorted(mu_b):
        raise SystemExit(f"blend: chromosomes differ {sorted(set(mu_a) ^ set(mu_b))}")
    out = {}
    for ch in mu_a:
        x, y = np.asarray(mu_a[ch], np.float64), np.asarray(mu_b[ch], np.float64)
        if x.shape != y.shape:
            raise SystemExit(f"blend: {ch} has {x.shape} and {y.shape} bins")
        z = w * np.log1p(np.maximum(x, 0)) + (1 - w) * np.log1p(np.maximum(y, 0))
        out[ch] = np.expm1(z).astype(np.float32)
    return out


def depth_scales(index, depth: float) -> dict:
    """track -> depth / its validation depth_reads (tracks.tsv, board == validation)."""
    with open(index, newline="", encoding="utf-8") as f:
        return {r["track"]: depth / float(r["depth_reads"])
                for r in csv.DictReader(f, delimiter="\t") if r["board"] == "validation"}


def _read_mu(path) -> dict:
    import h5py
    with h5py.File(path, "r") as f:
        return {ch: f["mu"][ch][:] for ch in f["mu"]}


def cmd_blend(argv) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--a", required=True)
    ap.add_argument("--b", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--weight-a", type=float, default=0.5)
    ap.add_argument("--rescale-b", type=float)
    ap.add_argument("--index")
    a = ap.parse_args(argv)
    if a.rescale_b and not a.index:
        raise SystemExit("--rescale-b needs --index")
    scale = depth_scales(a.index, a.rescale_b) if a.rescale_b else {}
    ta = {p.stem for p in (Path(a.a) / "counts").glob("*.h5")}
    tb = {p.stem for p in (Path(a.b) / "counts").glob("*.h5")}
    both = sorted(ta & tb)
    if not both:
        raise SystemExit("blend: no track in both directories")
    for t in both:
        mu_b = _read_mu(Path(a.b) / "counts" / f"{t}.h5")
        if a.rescale_b:
            mu_b = {ch: np.asarray(v, np.float64) * scale[t] for ch, v in mu_b.items()}
        mu = blend(_read_mu(Path(a.a) / "counts" / f"{t}.h5"), mu_b, a.weight_a)
        XR.write_counts(Path(a.out) / "counts" / f"{t}.h5", mu)
    print(f"blended {len(both)} tracks -> {a.out}; only in a: {sorted(ta - tb)}; "
          f"only in b: {sorted(tb - ta)}")
    return 0


def main(argv=None) -> int:
    argv = list(sys.argv[1:] if argv is None else argv)
    if not argv or argv[0] not in ("predict", "blend"):
        raise SystemExit("usage: late.py predict|blend ...")
    return {"predict": cmd_predict, "blend": cmd_blend}[argv[0]](argv[1:])


if __name__ == "__main__":
    sys.exit(main())
