"""Input-thinning check (lead: training mask against the scored task). No training.

For one validation target (leave-one-assay-out), predict it on a fixed random sample of windows of
the pilot chromosomes (chr1, chr8, chr21) with all other assays of the cell visible, then with
random subsets of them visible, and with the Roadmap core marks only. Every configuration uses the
same windows, the same checkpoint, and the target's own request (as minicandi/predict.py does).
The control input and the cross-cell mean input are always kept. Thinning is by assay: a kept
assay keeps every input measurement of that assay.

    python thin.py --kit KIT --run RUN_DIR --tables T --evalset E --targets targets.tsv \
        --task-id i --out OUT [--n-windows 1000] [--subsets 4] [--window-seed 20261218] [--levels all]

Writes OUT/<track>_s<seed>.npz (per configuration: pooled 1 kb sums of predicted mean and observed
counts, per-window NB negative log-likelihood sums and bin counts) and OUT/<track>_s<seed>.tsv
(one row per configuration: level, subset, n_visible, nll per bin, pearson at 25 bp and at 1 kb).
The target's counts are read only to score; the forward pass runs with the target hidden.
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import sys
import time
import zlib
from pathlib import Path

import numpy as np

CHROMS = ("chr1", "chr8", "chr21")
CORE_MARKS = ("H3K4me3", "H3K4me1", "H3K27ac", "H3K27me3", "H3K9me3", "H3K36me3", "DNase-seq")
FRACS = (0.75, 0.5, 0.25)
KEEP = 512          # centre bins kept per window
POOL = 32           # 32 x 25 bp = 800 bp pooled bins (512 / 32 = 16 per window)


def log(m):
    print(f"[thin {time.strftime('%H:%M:%S')}] {m}", flush=True)


def nb_nll(y, mu, n):
    from scipy.special import gammaln
    mu = np.maximum(mu, 1e-8)
    n = np.maximum(n, 1e-8)
    return -(gammaln(y + n) - gammaln(n) - gammaln(y + 1) + n * np.log(n / (n + mu))
             + y * np.log(mu / (n + mu)))


def pearson(a, b):
    a = a - a.mean()
    b = b - b.mean()
    d = np.sqrt((a * a).sum() * (b * b).sum())
    return float((a * b).sum() / d) if d > 0 else float("nan")


def main(argv=None):
    ap = argparse.ArgumentParser()
    for k in ("kit", "run", "tables", "evalset", "targets", "out"):
        ap.add_argument(f"--{k}", required=True)
    ap.add_argument("--task-id", type=int, required=True)
    ap.add_argument("--n-windows", type=int, default=1000)
    ap.add_argument("--subsets", type=int, default=4)
    ap.add_argument("--window-seed", type=int, default=20261218)
    ap.add_argument("--from-train", action="store_true",
                    help="the targets are TRAINING experiments: columns track (a label), cell, "
                         "assay; the target is the cell's training base view of the assay and the "
                         "inputs are the training base views of its other tracks")
    ap.add_argument("--levels", default="", help="comma list of levels to keep, e.g. all (default: every level)")
    a = ap.parse_args(argv)
    sys.path.insert(0, str(Path(a.kit) / "tools"))
    sys.path.insert(0, str(Path(a.kit)))
    import torch
    from minicandi import contract as C
    from minicandi.predict import Predictor

    rows = list(csv.DictReader(open(a.targets), delimiter="\t"))
    if a.task_id >= len(rows):
        log("task past the last target; nothing to do")
        return 0
    track = rows[a.task_id]["track"]
    seed = int(Path(a.run.rstrip("/")).name.replace("seed", ""))
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    stem = out / f"{track}_s{seed}"
    if Path(str(stem) + ".tsv").is_file():
        log(f"skip: {stem}.tsv exists")
        return 0
    torch.set_num_threads(max(1, int(os.environ.get("OMP_NUM_THREADS", "1"))))
    p = Predictor(a.run, a.tables, a.evalset, split="val", out=str(out / "_unused"),
                  device="cpu", chroms=list(CHROMS), log=log)
    ds = p.ds
    if a.from_train:
        cell, assay = rows[a.task_id]["cell"], rows[a.task_id]["assay"]
        job = {"target": ds.train_base[(cell, assay)], "track": track, "cell": cell, "assay": assay,
               "inputs": sorted(m for (c, x), m in ds.train_base.items() if c == cell and x != assay)}
    else:
        job = next(j for j in p.jobs if j["track"] == track)
    row = ds.rows[job["target"]]
    t = C.TRACK_INDEX[row["assay"]]

    # inputs grouped by assay; the control is always kept
    by_assay: dict[str, list] = {}
    ctl = []
    for m in job["inputs"]:
        asy = ds.rows[m]["assay"]
        (ctl if asy == C.CONTROL else by_assay.setdefault(asy, [])).append(m)
    assays = sorted(by_assay)
    A = len(assays)
    rng = np.random.default_rng(zlib.crc32(track.encode()))   # subset draw, per target
    configs = [("all", 0, assays)]
    for f in FRACS:
        k = int(round(f * A))
        for s in range(a.subsets):
            configs.append((f"{int(f * 100)}pct", s, sorted(rng.choice(assays, k, replace=False))))
    configs.append(("core", 0, [x for x in assays if x in CORE_MARKS]))
    configs.append(("none", 0, []))
    if a.levels:      # the subsets are drawn before this filter, so a kept level is unchanged
        configs = [c for c in configs if c[0] in a.levels.split(",")]
    log(f"{track} {row['assay']} cell {row['cell']}: {A} input assays, {len(ctl)} control inputs, "
        f"{len(configs)} configurations")

    # fixed windows, spread over the pilot chromosomes (never a prefix)
    wr = np.random.default_rng(a.window_seed)
    L = ds.L
    lens = np.array([ds.n_bins[c] - L + 1 for c in CHROMS], float)
    wins = []
    while len(wins) < a.n_windows:
        c = CHROMS[int(wr.choice(3, p=lens / lens.sum()))]
        s0 = int(wr.integers(0, ds.n_bins[c] - L + 1))
        if ds.genome.has_mask and float(ds.genome.mask(c, s0, s0 + L).mean()) < 0.5:
            continue
        wins.append((c, s0))
    m0 = (L - KEEP) // 2

    # memoize reads within one window: every configuration reads the same tracks
    orig_read = ds.read
    cache: dict = {}

    def read(mid, chrom, start, L_=None, which="counts"):
        k = (mid, chrom, start, L_, which)
        if k not in cache:
            cache[k] = orig_read(mid, chrom, start, L_, which)
        return cache[k]

    nC = len(configs)
    nP = KEEP // POOL
    mu_pool = np.zeros((nC, len(wins), nP), np.float32)
    y_pool = np.zeros((len(wins), nP), np.float32)
    nll_sum = np.zeros((nC, len(wins)), np.float64)
    n_bins = np.zeros(len(wins), np.int64)
    s25 = np.zeros((nC, 5))   # sums for pearson at 25 bp: x, y, xx, yy, xy
    t0 = time.time()
    for wi, (c, s0) in enumerate(wins):
        cache.clear()
        ds.read = read
        y = orig_read(job["target"], c, s0)[m0:m0 + KEEP].astype(np.float64)
        valid = (ds.genome.mask(c, s0 + m0, s0 + m0 + KEEP).astype(bool)
                 if ds.genome.has_mask else np.ones(KEEP, bool))
        windows = []
        with p._hidden_target(job):
            for _, _, keep in configs:
                ins = [m for asy in keep for m in by_assay[asy]] + ctl
                windows.append(ds.window(c, s0, ins, [job["target"]]))
        ds.read = orig_read
        cache.clear()
        o = p._forward(C.collate(windows))
        mu = o["mu"][:, m0:m0 + KEEP, t]
        nn = o["n"][:, m0:m0 + KEEP, t]
        y_pool[wi] = (y * valid).reshape(nP, POOL).sum(1)
        n_bins[wi] = int(valid.sum())
        for ci in range(nC):
            mv = mu[ci] * valid
            mu_pool[ci, wi] = mv.reshape(nP, POOL).sum(1)
            nll_sum[ci, wi] = float(nb_nll(y[valid], mu[ci][valid], nn[ci][valid]).sum())
            x, yy = mu[ci][valid], y[valid]
            s25[ci] += (x.sum(), yy.sum(), (x * x).sum(), (yy * yy).sum(), (x * yy).sum())
        if wi % 100 == 0:
            log(f"window {wi}/{len(wins)} {time.time() - t0:.0f} s")

    def r_from(s, n):
        sx, sy, sxx, syy, sxy = s
        cov = sxy - sx * sy / n
        d = np.sqrt((sxx - sx * sx / n) * (syy - sy * sy / n))
        return float(cov / d) if d > 0 else float("nan")

    N = int(n_bins.sum())
    with open(str(stem) + ".tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["track", "assay", "cell", "seed", "n_input_assays", "level", "subset",
                    "n_visible", "visible", "nll_per_bin", "pearson_25bp", "pearson_800bp",
                    "pearson_log_800bp", "n_bins", "n_windows"])
        for ci, (lev, s, keep) in enumerate(configs):
            w.writerow([track, row["assay"], row["cell"], seed, A, lev, s, len(keep),
                        ",".join(keep), f"{nll_sum[ci].sum() / N:.6f}", f"{r_from(s25[ci], N):.6f}",
                        f"{pearson(mu_pool[ci].ravel(), y_pool.ravel()):.6f}",
                        f"{pearson(np.log1p(mu_pool[ci].ravel()), np.log1p(y_pool.ravel())):.6f}",
                        N, len(wins)])
    np.savez_compressed(str(stem) + ".npz", mu_pool=mu_pool, y_pool=y_pool, nll_sum=nll_sum,
                        n_bins=n_bins, configs=json.dumps(configs), wins=json.dumps(wins))
    log(f"done {track}: {time.time() - t0:.0f} s")
    return 0


if __name__ == "__main__":
    sys.exit(main())
