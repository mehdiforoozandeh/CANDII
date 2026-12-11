"""t406 X1: ChromImpute-like cross-cell regression on the sparse set (plan chunk X1, h101).

Per sparse-set target (cell c, assay a), predict c's counts of a at each 25 bp bin from
  same_cell  each kept input of c (sparse/assignment.tsv) at the bin, and its 21-bin mean;
  average    the count-space Average of a, every member of cell c left out;
  nearest    assay a in the 5 training cells most similar to c, ordered, and their mean.
All features are log1p of counts scaled to COMMON_DEPTH reads. Similarity of two cells = the mean,
over the kept input assays both have, of the Pearson r of log1p counts on chr21 (ChromImpute's
rule, simplified); cells with no shared kept assay rank last, by cell id.

Fit, training cells only (ChromImpute's ensemble): up to 5 training cells c' that have assay a and
at least one kept assay of c; for each, the same features with c' in the place of c (c' and c left
out of the Average and of the nearest pool), regressed on c''s own counts of a over N_SAMPLE bins
drawn with default_rng(0). The prediction for c is the mean over the c' regressors. Three nested
models share one fit pass: same_cell; same_cell_average (the control set X2's gate compares
against); full. Every plan (fit cells and target) uses the same number of nearest cells,
k_eff = min(N_NEAREST, the shortest nearest list over the fit plans); the slots past k_eff take
the nearest mean, so fit and prediction fill them the same way. The fit rows record k_eff.

Bias, not corrected: the regression target is log1p(counts) and the prediction is expm1 of the
fitted value, so the predicted count is a geometric-type mean and is biased low against the
arithmetic mean. No smearing or variance correction is applied.

Fairness, enforced by `Store`: only rows with in_eic == train are ever read, so the target's own
track and every validation or blind truth are unreadable here. The kept inputs of c are training
tracks (S1 rule step 4). The cell-by-assay table of training tracks is the Average's member list
(one member per cell, all `train`; Fir eic_v1_3_average.h5, verified 2026-12-07).

Backends: `ridge` (default; numpy, alpha 1.0, standardized features, unpenalized intercept) and
`tree` (sklearn HistGradientBoostingRegressor with its defaults and random_state 0; imported only
when chosen; plan Decisions needed (v)).

    python -m tools.t406.xcell_regress predict --task K --assignment A --index I --tables M \
        --average H5 --out D [--backend ridge|tree] [--chroms chr21 ...] [--n-sample N]
        -> D/pred/<model>/counts/<track>.h5 (group mu, the target's depth), D/rows/fit_<track>.tsv
    python -m tools.t406.xcell_regress summarize --assignment A --sparse-board B \
        --average-route TSV --board same_cell=B1 --board same_cell_average=B2 --board full=B3 --out D
        -> D/xcell_summary.tsv, D/feature_gain.tsv, D/gate_x2.txt (one line: pass or fail)
"""
from __future__ import annotations

import argparse
import csv
import os
import sys
import time
from pathlib import Path

import numpy as np

COMMON_DEPTH = 1e7          # reads; every feature and the fit target are scaled to this depth
WIN = 21                    # bins of the same_cell window mean (centered)
N_NEAREST = 5
N_FIT = 5
N_SAMPLE = 400_000
ALPHA = 1.0
SEED = 0
SIM_CHROM = "chr21"
CHROMS23 = [f"chr{i}" for i in range(1, 23)] + ["chrX"]
GROUPS = ("same_cell", "average", "nearest")
MODELS = {"same_cell": ("same_cell",),
          "same_cell_average": ("same_cell", "average"),
          "full": ("same_cell", "average", "nearest")}
FIT_COLS = ["track", "role", "cell", "n_kept_available", "similarity", "k_eff", "nearest_cells",
            "r_fit_same_cell", "r_fit_same_cell_average", "r_fit_full", "n_bins", "sim_seconds",
            "seconds"]
SUMMARY_COLS = ["fix", "seed", "track", "gwcorr", "baseline_gwcorr"]
GAIN_COLS = ["contrast", "median_delta", "boot_lo", "boot_hi", "n_better", "n"]


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


# ---------------------------------------------------------------------------- io
def read_tsv(path) -> list[dict]:
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_tsv(path, cols, rows):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(cols)
        for r in rows:
            w.writerow([fmt(r.get(c, "")) for c in cols])


def fmt(v):
    if isinstance(v, float):
        return "" if np.isnan(v) else f"{v:.6g}"
    return v


# ---------------------------------------------------------------------------- the training store
class Store:
    """Reads training tracks only. Any other row (the target, a validation or blind track) raises."""

    def __init__(self, tables, average_h5, chroms):
        self.meas = {r["measurement_id"]: r for r in read_tsv(tables)}
        self.average_h5 = str(average_h5)
        self.chroms = list(chroms)
        self.reads = []                    # every measurement id read, in order (the tests audit it)
        self._cache = {}
        self._members = {}
        self._len = {}

    def is_train(self, mid) -> bool:
        return mid in self.meas and self.meas[mid]["in_eic"] == "train"

    def cell(self, mid) -> str:
        return self.meas[mid]["cell"]

    def assay(self, mid) -> str:
        return self.meas[mid]["assay"]

    def members(self, assay) -> dict:
        """{cell: measurement id} of the Average group of `assay` ({} when there is no group)."""
        if assay not in self._members:
            import h5py
            with h5py.File(self.average_h5, "r") as f:
                ids = ([str(x.decode() if isinstance(x, bytes) else x)
                        for x in np.atleast_1d(f[assay].attrs["measurement_ids"])]
                       if assay in f else [])
            out = {}
            for m in ids:
                if not self.is_train(m):
                    raise SystemExit(f"Average member {m} of {assay} is not a training row")
                c = self.cell(m)
                if c in out:
                    raise SystemExit(f"Average group {assay}: two members of cell {c}")
                out[c] = m
            self._members[assay] = out
        return self._members[assay]

    def length(self, chrom) -> int:
        """The grid of `chrom`: the Average's (the store's floor(len / 25) grid)."""
        if chrom not in self._len:
            import h5py
            with h5py.File(self.average_h5, "r") as f:
                g = next(iter(f.values()))
                self._len[chrom] = int(g[chrom].shape[0])
        return self._len[chrom]

    def clear(self):
        self._cache = {}

    def counts(self, mid, chrom) -> np.ndarray:
        """Counts of a training track at COMMON_DEPTH, float64, on the Average's grid."""
        if not self.is_train(mid):
            raise PermissionError(f"{mid}: not a training row (in_eic "
                                  f"{self.meas.get(mid, {}).get('in_eic')!r}); refused")
        key = (mid, chrom)
        if key not in self._cache:
            import h5py
            r = self.meas[mid]
            p = r["counts_path"]
            if not p.startswith("h5:"):
                raise SystemExit(f"{mid}: counts_path {p!r} is not an h5: path")
            with h5py.File(p[3:], "r") as f:
                x = f[chrom][:].astype(np.float64)
            self.reads.append(mid)
            self._cache[key] = fit_len(x, self.length(chrom)) * (COMMON_DEPTH / float(r["depth_reads"]))
        return self._cache[key]

    def average(self, assay, chrom, exclude_cells) -> np.ndarray:
        """The leave-out Average of `assay` at COMMON_DEPTH: the mean rate of the members whose
        cell is not in `exclude_cells`, rebuilt from their counts. Equal to D3's stored-sum
        arithmetic (sum minus the excluded members' rates, over n - k), but an excluded member,
        e.g. a training replicate of the target cell, is never read."""
        import h5py
        mem = self.members(assay)
        with h5py.File(self.average_h5, "r") as f:
            n = int(f[assay].attrs["n_cells"])
        if n != len(mem):
            raise SystemExit(f"Average group {assay}: n_cells {n} != {len(mem)} members")
        keep = [m for c, m in sorted(mem.items()) if c not in exclude_cells]
        if not keep:
            return np.zeros(self.length(chrom), np.float64)
        s = np.zeros(self.length(chrom), np.float64)
        for m in keep:
            s += self.counts(m, chrom)
        return s / len(keep)


def fit_len(x, L) -> np.ndarray:
    y = np.zeros(L, np.float64)
    m = min(L, x.shape[0])
    y[:m] = x[:m]
    return y


def window_mean(x, w=WIN) -> np.ndarray:
    """Centered w-bin mean; the window shrinks at the chromosome ends."""
    h = w // 2
    c = np.concatenate([[0.0], np.cumsum(x, dtype=np.float64)])
    i = np.arange(x.shape[0])
    lo = np.maximum(i - h, 0)
    hi = np.minimum(i + h + 1, x.shape[0])
    return (c[hi] - c[lo]) / (hi - lo)


def pearson(x, y) -> float:
    x = np.asarray(x, np.float64) - np.mean(x)
    y = np.asarray(y, np.float64) - np.mean(y)
    d = np.sqrt(np.dot(x, x) * np.dot(y, y))
    return float(np.dot(x, y) / d) if d > 0 else float("nan")


# ---------------------------------------------------------------------------- cells
def cell_tracks(store, cell, kept_assays) -> dict:
    """{kept assay: training measurement id of `cell`} from the Average member lists."""
    out = {}
    for x in kept_assays:
        m = store.members(x).get(cell)
        if m is not None:
            out[x] = m
    return out


def similarity(store, query: dict, other: str, chrom=SIM_CHROM):
    """Mean over shared kept assays of r(log1p query track, log1p other cell's track) on `chrom`;
    None when they share no kept assay."""
    rs = []
    for x, m in sorted(query.items()):
        o = store.members(x).get(other)
        if o is None:
            continue
        r = pearson(np.log1p(store.counts(m, chrom)), np.log1p(store.counts(o, chrom)))
        if not np.isnan(r):
            rs.append(r)
    return float(np.mean(rs)) if rs else None


def rank_cells(store, query: dict, candidates, chrom=SIM_CHROM) -> list[tuple]:
    """[(cell, similarity or None)], most similar first; no shared assay last, by cell id."""
    sims = {c: similarity(store, query, c, chrom) for c in candidates}
    have = sorted((c for c in sims if sims[c] is not None), key=lambda c: (-sims[c], c))
    rest = sorted(c for c in sims if sims[c] is None)
    return [(c, sims[c]) for c in have + rest]


def fit_cells(store, target_cell, assay, kept_assays, sim, n=N_FIT) -> list[str]:
    """Up to n training cells with assay a and >= 1 kept assay of the target cell, the target cell
    excluded; ordered by the number of kept assays they have, then similarity to the target cell,
    then cell id."""
    elig = []
    for c in store.members(assay):
        if c == target_cell:
            continue
        k = len(cell_tracks(store, c, kept_assays))
        if k:
            s = sim.get(c)
            elig.append((-k, -(s if s is not None else -np.inf), c))
    return [c for _, _, c in sorted(elig)[:n]]


# ---------------------------------------------------------------------------- features
class Plan:
    """What one feature matrix reads: the cell in the target's place, its same-cell tracks, the
    cells left out of the Average, and the ordered nearest cells."""

    def __init__(self, cell, assay, kept_assays, same: dict, exclude: set, nearest: list):
        self.cell, self.assay, self.kept_assays = cell, assay, list(kept_assays)
        self.same, self.exclude, self.nearest = same, set(exclude), list(nearest)
        if cell in self.nearest:
            raise AssertionError(f"{cell} is in its own nearest list")
        if not self.exclude >= {cell}:
            raise AssertionError(f"{cell} is not left out of its own Average")


def columns(kept_assays) -> dict:
    """{group: [column indices]} of the feature matrix."""
    ns = 2 * len(kept_assays)
    return {"same_cell": list(range(ns)), "average": [ns],
            "nearest": list(range(ns + 1, ns + 2 + N_NEAREST))}


def column_names(kept_assays) -> list[str]:
    out = []
    for x in kept_assays:
        out += [f"same:{x}", f"same:{x}:mean{WIN}"]
    return out + ["average"] + [f"nearest:{i}" for i in range(N_NEAREST)] + ["nearest:mean"]


def features(store, plan: Plan, chrom) -> np.ndarray:
    """float32 [L, 2 * len(kept) + 1 + N_NEAREST + 1]. A kept assay the cell lacks (fit cells only)
    takes the Average of that assay, plan.exclude left out. Fewer than N_NEAREST cells: the
    missing slots take the nearest mean."""
    L = store.length(chrom)
    cols = []
    for x in plan.kept_assays:
        m = plan.same.get(x)
        v = store.counts(m, chrom) if m is not None else store.average(x, chrom, plan.exclude)
        cols += [np.log1p(v), np.log1p(window_mean(v))]
    cols.append(np.log1p(store.average(plan.assay, chrom, plan.exclude)))
    mem = store.members(plan.assay)
    near = [store.counts(mem[c], chrom) for c in plan.nearest]
    mean = np.mean(near, axis=0) if near else store.average(plan.assay, chrom, plan.exclude)
    lm = np.log1p(mean)
    cols += [np.log1p(v) for v in near] + [lm] * (N_NEAREST - len(near)) + [lm]
    X = np.empty((L, len(cols)), np.float32)
    for j, v in enumerate(cols):
        X[:, j] = v
    return X


def sample_bins(lengths: dict, n=N_SAMPLE, seed=SEED) -> dict:
    """{chrom: sorted bin ids}: n bins drawn without replacement over the concatenated chromosomes
    with default_rng(seed); all bins when there are n or fewer."""
    chroms = list(lengths)
    off = np.concatenate([[0], np.cumsum([lengths[c] for c in chroms])])
    N = int(off[-1])
    idx = np.arange(N) if N <= n else np.sort(np.random.default_rng(seed).choice(N, n, replace=False))
    return {c: idx[(idx >= off[i]) & (idx < off[i + 1])] - off[i] for i, c in enumerate(chroms)}


# ---------------------------------------------------------------------------- backends
class Ridge:
    """Ridge regression in numpy: standardized features, unpenalized intercept."""

    def __init__(self, alpha=ALPHA):
        self.alpha = alpha

    def fit(self, X, y):
        X = np.asarray(X, np.float64)
        y = np.asarray(y, np.float64)
        self.mu = X.mean(0)
        sd = X.std(0)
        self.sd = np.where(sd > 0, sd, 1.0)
        Z = (X - self.mu) / self.sd
        self.b0 = y.mean()
        A = Z.T @ Z + self.alpha * np.eye(Z.shape[1])
        self.w = np.linalg.solve(A, Z.T @ (y - self.b0))
        return self

    def predict(self, X):
        return ((np.asarray(X, np.float64) - self.mu) / self.sd) @ self.w + self.b0


def make_backend(name):
    if name == "ridge":
        return Ridge(ALPHA)
    if name == "tree":
        try:
            from sklearn.ensemble import HistGradientBoostingRegressor
        except ImportError as e:
            raise SystemExit("backend tree needs scikit-learn in the job venv (plan Decisions "
                             "needed (v)); it is not installed") from e
        return HistGradientBoostingRegressor(random_state=SEED)
    raise SystemExit(f"unknown backend {name!r}")


# ---------------------------------------------------------------------------- one target
def target_plan(store, target, sim_chrom=SIM_CHROM):
    """(Plan of the target cell, [Plan of each fit cell], ranked similarities to the target)."""
    c, a = target["cell"], target["assay"]
    kept = target["kept_inputs"]
    for m in kept:
        if not store.is_train(m):
            raise SystemExit(f"{target['track']}: kept input {m} is not a training row")
        if store.cell(m) != c:
            raise SystemExit(f"{target['track']}: kept input {m} is of cell {store.cell(m)}, not {c}")
    same = {store.assay(m): m for m in kept}
    kept_assays = sorted(same)
    pool = [x for x in store.members(a) if x != c]
    ranked = rank_cells(store, same, pool, sim_chrom)
    tplan = Plan(c, a, kept_assays, same, {c}, [x for x, _ in ranked[:N_NEAREST]])
    sim = dict(ranked)
    fplans = []
    for cp in fit_cells(store, c, a, kept_assays, sim):
        q = cell_tracks(store, cp, kept_assays)
        pool_p = [x for x in store.members(a) if x not in (cp, c)]
        rp = rank_cells(store, q, pool_p, sim_chrom)
        fplans.append(Plan(cp, a, kept_assays, q, {cp, c}, [x for x, _ in rp[:N_NEAREST]]))
    return tplan, fplans, ranked


def run_target(store, target, backend="ridge", n_sample=N_SAMPLE, sim_chrom=SIM_CHROM):
    """Fit the three nested models on the fit cells and predict the target cell.
    Returns ({model: {chrom: mu at the target's depth}}, fit rows)."""
    t0 = time.time()
    tplan, fplans, ranked = target_plan(store, target, sim_chrom)
    t_sim = time.time() - t0                         # the similarity ranking: fixed, not per bin
    if not fplans:
        raise SystemExit(f"{target['track']}: no training cell has {target['assay']} and a kept assay")
    k_eff = min([N_NEAREST] + [len(p.nearest) for p in fplans])
    for p in fplans + [tplan]:
        p.nearest = p.nearest[:k_eff]
    cols = columns(tplan.kept_assays)
    store.clear()
    bins = sample_bins({ch: store.length(ch) for ch in store.chroms}, n_sample)
    Xs = {p.cell: [] for p in fplans}
    ys = {p.cell: [] for p in fplans}
    mem = store.members(target["assay"])
    for ch in store.chroms:                          # pass 1: training rows, chromosome-outer
        ids = bins[ch]
        for p in fplans:
            Xs[p.cell].append(features(store, p, ch)[ids])
            ys[p.cell].append(np.log1p(store.counts(mem[p.cell], ch))[ids])
        store.clear()
    fits, rows = {}, []
    sim = dict(ranked)
    for p in fplans:
        X, y = np.concatenate(Xs[p.cell]), np.concatenate(ys[p.cell])
        fits[p.cell] = {}
        row = dict(track=target["track"], role="fit", cell=p.cell,
                   n_kept_available=len(p.same), similarity=sim.get(p.cell), k_eff=k_eff,
                   nearest_cells=",".join(p.nearest), n_bins=int(X.shape[0]))
        for name, groups in MODELS.items():
            j = sum((cols[g] for g in groups), [])
            fits[p.cell][name] = make_backend(backend).fit(X[:, j], y)
            row[f"r_fit_{name}"] = pearson(fits[p.cell][name].predict(X[:, j]), y)
        rows.append(row)
    del Xs, ys
    scale = float(target["depth_reads"]) / COMMON_DEPTH
    out = {name: {} for name in MODELS}
    for ch in store.chroms:                          # pass 2: the target cell's prediction
        X = features(store, tplan, ch)
        for name, groups in MODELS.items():
            j = sum((cols[g] for g in groups), [])
            yh = np.mean([fits[p.cell][name].predict(X[:, j]) for p in fplans], axis=0)
            out[name][ch] = (np.maximum(np.expm1(yh), 0.0) * scale).astype(np.float32)
        store.clear()
    rows.append(dict(track=target["track"], role="target", cell=tplan.cell,
                     n_kept_available=len(tplan.same), similarity="", k_eff=k_eff,
                     nearest_cells=",".join(tplan.nearest), n_bins="", sim_seconds=round(t_sim, 1),
                     seconds=round(time.time() - t0, 1)))
    return out, rows


def write_counts(path, mu: dict):
    """predict.py's counts layout: group mu, one dataset per chromosome (score_ext.convert_ext)."""
    import h5py
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    with h5py.File(path, "w") as f:
        g = f.create_group("mu")
        for ch, v in mu.items():
            g.create_dataset(ch, data=v)


def load_target(assignment, index, k) -> dict:
    """Task k: row k of assignment.tsv joined with its tracks.tsv validation row (metadata only)."""
    rows = read_tsv(assignment)
    if k >= len(rows):
        raise SystemExit(f"task {k}: only {len(rows)} sparse targets")
    a = rows[k]
    ix = [r for r in read_tsv(index) if r["board"] == "validation" and r["track"] == a["track"]]
    if len(ix) != 1:
        raise SystemExit(f"{a['track']}: {len(ix)} validation rows in {index}")
    r = ix[0]
    if r["measurement_id"] != a["measurement_id"]:
        raise SystemExit(f"{a['track']}: index {r['measurement_id']} != assignment {a['measurement_id']}")
    return dict(track=a["track"], cell=r["cell"], assay=r["assay_name"],
                measurement_id=a["measurement_id"], depth_reads=float(r["depth_reads"]),
                kept_inputs=[m for m in a["kept_inputs"].split(",") if m])


def cmd_predict(a):
    t = load_target(a.assignment, a.index, a.task)
    store = Store(a.tables, a.average, a.chroms)
    if store.is_train(t["measurement_id"]):
        raise SystemExit(f"{t['track']}: target {t['measurement_id']} is a training row")
    log(f"{t['track']} ({t['cell']}, {t['assay']}): kept {len(t['kept_inputs'])} inputs, "
        f"backend {a.backend}, {len(store.chroms)} chromosomes")
    out, rows = run_target(store, t, a.backend, a.n_sample, a.sim_chrom)
    if t["measurement_id"] in store.reads:           # unreachable by Store; kept as an audit
        raise SystemExit(f"{t['track']}: the target track was read")
    for name, mu in out.items():
        write_counts(Path(a.out) / "pred" / name / "counts" / f"{t['track']}.h5", mu)
    write_tsv(Path(a.out) / "rows" / f"fit_{t['track']}.tsv", FIT_COLS, rows)
    log(f"{t['track']}: done, {rows[-1]['seconds']} s; fit cells "
        + ", ".join(r["cell"] for r in rows if r["role"] == "fit"))
    return 0


# ---------------------------------------------------------------------------- summary (laptop)
def board_measure(path, measure) -> dict:
    return {r["experiment"]: float(r["value"]) for r in read_tsv(path)
            if r["measure"] == measure and r["experiment"] != "all"}


def board_position(path):
    for r in read_tsv(path):
        if r["measure"] == "leaderboard_position":
            return int(float(r["value"]))
    return ""


def summarize(tracks, boards: dict, base: dict, route: dict, ranks: dict, n_boot=10_000):
    """(xcell_summary rows, feature_gain rows). boards: {model: {track: gwcorr}}; base: the sparse
    entry; route: the count-space Average route; ranks: {name: (mean_combined, position)}."""
    from tools.t406.common import paired_bootstrap

    def need(d, what):
        miss = [t for t in tracks if t not in d]
        if miss:
            raise SystemExit(f"{what}: {len(miss)} tracks missing ({', '.join(miss[:5])})")
        return [d[t] for t in tracks]

    b = np.asarray(need(base, "sparse entry"))
    S = []
    for name in MODELS:
        g = np.asarray(need(boards[name], name))
        S += [dict(fix=name, seed=SEED, track=t, gwcorr=x, baseline_gwcorr=y)
              for t, x, y in zip(tracks, g, b)]
        md, lo, hi = paired_bootstrap(g - b, n_boot=n_boot, seed=0)
        mc, pos = ranks.get(name, ("", ""))
        bmc, bpos = ranks.get("baseline", ("", ""))
        S += [dict(fix=name, seed=SEED, track="median_gwcorr", gwcorr=float(np.median(g)),
                   baseline_gwcorr=float(np.median(b))),
              dict(fix=name, seed=SEED, track="median_delta", gwcorr=md),
              dict(fix=name, seed=SEED, track="boot_lo", gwcorr=lo),
              dict(fix=name, seed=SEED, track="boot_hi", gwcorr=hi),
              dict(fix=name, seed=SEED, track="mean_combined", gwcorr=mc, baseline_gwcorr=bmc),
              dict(fix=name, seed=SEED, track="position", gwcorr=pos, baseline_gwcorr=bpos)]
    full = np.asarray(need(boards["full"], "full"))
    sca = np.asarray(need(boards["same_cell_average"], "same_cell_average"))
    sc = np.asarray(need(boards["same_cell"], "same_cell"))
    rt = np.asarray(need(route, "Average route"))
    G = []
    for name, d in (("full_minus_sparse_entry", full - b),
                    ("full_minus_same_cell_average", full - sca),
                    ("same_cell_average_minus_same_cell", sca - sc),
                    ("full_minus_average_route", full - rt)):
        md, lo, hi = paired_bootstrap(d, n_boot=n_boot, seed=0)
        G.append(dict(contrast=name, median_delta=md, boot_lo=lo, boot_hi=hi,
                      n_better=int(np.sum(d > 0)), n=len(d)))
    gate = "pass" if G[1]["boot_lo"] > 0 else "fail"    # plan X1: the X2 gate, fixed
    return S, G, gate


def cmd_summarize(a):
    tracks = [r["track"] for r in read_tsv(a.assignment)]
    boards = dict(kv.split("=", 1) for kv in a.board)
    if set(boards) != set(MODELS):
        raise SystemExit(f"--board needs exactly {sorted(MODELS)}")
    ranks = {}
    for name, p in list(boards.items()) + [("baseline", a.sparse_board)]:
        comb = board_measure(p, "combined_rank")
        ranks[name] = (sum(comb.values()) / len(comb) if comb else "", board_position(p))
    gw = {k: board_measure(p, "gwcorr") for k, p in boards.items()}
    base = board_measure(a.sparse_board, "gwcorr")
    route = {r["track"]: float(r["r_avg_truth"]) for r in read_tsv(a.average_route)}
    S, G, gate = summarize(tracks, gw, base, route, ranks)
    write_tsv(Path(a.out) / "xcell_summary.tsv", SUMMARY_COLS, S)
    write_tsv(Path(a.out) / "feature_gain.tsv", GAIN_COLS, G)
    g = G[1]
    (Path(a.out) / "gate_x2.txt").write_text(
        f"gate_x2\t{gate}\tfull_minus_same_cell_average median {fmt(g['median_delta'])} "
        f"interval [{fmt(g['boot_lo'])}, {fmt(g['boot_hi'])}] n {g['n']}\n")
    print(f"gate_x2 {gate}; " + "; ".join(f"{g['contrast']} {fmt(g['median_delta'])}" for g in G))
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(description="t406 X1 cross-cell regression")
    sp = ap.add_subparsers(dest="cmd", required=True)
    p = sp.add_parser("predict")
    p.add_argument("--task", type=int, required=True)
    p.add_argument("--assignment", required=True)
    p.add_argument("--index", required=True)
    p.add_argument("--tables", required=True, help="measurements.tsv")
    p.add_argument("--average", required=True, help="the count-space Average h5")
    p.add_argument("--out", required=True)
    p.add_argument("--backend", choices=["ridge", "tree"], default="ridge")
    p.add_argument("--chroms", nargs="+", default=CHROMS23)
    p.add_argument("--sim-chrom", default=SIM_CHROM)
    p.add_argument("--n-sample", type=int, default=N_SAMPLE)
    p.set_defaults(fn=cmd_predict)
    p = sp.add_parser("summarize")
    p.add_argument("--assignment", required=True)
    p.add_argument("--sparse-board", required=True)
    p.add_argument("--average-route", required=True)
    p.add_argument("--board", action="append", required=True, help="model=board_validation.tsv")
    p.add_argument("--out", required=True)
    p.set_defaults(fn=cmd_summarize)
    a = ap.parse_args(argv)
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
