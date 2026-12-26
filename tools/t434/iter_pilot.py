"""t434 iter: the pilot comparison of iteration counts and arms on sampled windows (proxy eval).

    python -m tools.t434.iter_pilot --runs RUN[,RUN...] --tables T --evalset E --out OUT.json \
        --specs "k=1;k=2;k=4,order=conf" [--chroms chr1,chr8,chr21] [--windows 96] \
        [--remap /scratch/mforooz=/somewhere/scratch/mforooz] [--device auto] [--targets-step 1]

For every run and every validation leave-one-assay-out target: the same random windows (never a
prefix) of each chromosome are predicted once per spec (`minicandi.iterative` spec strings; a
self-conditioning run reads only `k`), at the target's own C', the target hidden as predict.py
hides it. Truth is read only to score. Per (run, spec, target): mean NB negative log-likelihood,
Pearson and Spearman correlation of mu with the counts, and the same Pearson on log1p.
OUT.json: {"rows": [...], "summary": [...]} (summary: mean over targets per run and spec, and
the difference to that run's k=1). PROXY numbers: sampled windows, count space, not the board.
"""
from __future__ import annotations

import argparse
import json
import sys
import tempfile
import time
from pathlib import Path

import numpy as np
import torch

ROOT = Path(__file__).resolve().parents[2]
for _p in (ROOT / "tools", ROOT):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

from minicandi import contract as C  # noqa: E402
from minicandi import iterative as IT  # noqa: E402
from minicandi.predict import Predictor, tiles  # noqa: E402
from minicandi.registry import build_model  # noqa: E402
from minicandi.dataset import tables_sha256  # noqa: E402


def remap_cfg(cfg: dict, old: str, new: str) -> dict:
    return {k: (v.replace(old, new) if isinstance(v, str) else v) for k, v in cfg.items()}


def load(run, remap, device):
    ck = torch.load(Path(run) / "ckpt.pt", map_location="cpu", weights_only=False)
    cfg = dict(ck["config"])
    if remap:
        cfg = remap_cfg(cfg, *remap.split("=", 1))
    with torch.random.fork_rng(devices=[]):
        model = build_model(cfg)
    model.load_state_dict(ck["state_dict"])
    return model.to(device).eval(), cfg


def thin_inputs(ds, job, k: int) -> list:
    """The thinned input set of a target (--max-inputs): fixed by the track name alone."""
    import zlib
    rng = np.random.default_rng([20261225, zlib.crc32(job["track"].encode())])
    by = {}
    for m in job["inputs"]:
        by.setdefault(ds.rows[m]["assay"], []).append(m)
    assays = sorted(a for a in by if a != C.CONTROL)
    n = int(rng.integers(1, k + 1))
    keep = set(rng.permutation(assays)[:n].tolist()) | {C.CONTROL}
    return [m for m in job["inputs"] if ds.rows[m]["assay"] in keep]


def nb_nll(n, mu, y):
    n, mu, y = (torch.as_tensor(a, dtype=torch.float64) for a in (n, mu, y))
    return float(C.nb_nll(n, mu, y))


def coverage(n, mu, y, cap=200000):
    """Calibration of the predicted negative binomial on at most `cap` bins (fixed draw): the
    share of observed counts inside the central 90% and 50% predictive intervals, and the mean
    randomised probability integral transform (0.5 when calibrated) with its variance (1/12)."""
    from scipy.stats import nbinom
    if y.size > cap:
        i = np.random.default_rng(0).choice(y.size, cap, replace=False)
        n, mu, y = n[i], mu[i], y[i]
    n = np.clip(n, 1e-3, 1e4); mu = np.clip(mu, 1e-4, 1e6); p = n / (n + mu)
    out = {}
    for name, lo, hi in (("cov90", 0.05, 0.95), ("cov50", 0.25, 0.75)):
        out[name] = float(((y >= nbinom.ppf(lo, n, p)) & (y <= nbinom.ppf(hi, n, p))).mean())
    # t434 latent_loss round 2 (mechanism): the predicted size, and the error by class of the
    # observed count (rank of y among the drawn bins: lowest 80%, 80-95%, 95-99%, top 1%)
    out["n_median"] = float(np.median(n)); out["n_logmean"] = float(np.exp(np.log(n).mean()))
    out["mu_over_y"] = float(mu.sum() / max(y.sum(), 1e-9))
    lp = -nbinom.logpmf(y, n, p)
    order = np.argsort(y, kind="stable"); k = y.size
    for name, a, b in (("q00_80", 0.0, 0.8), ("q80_95", 0.8, 0.95), ("q95_99", 0.95, 0.99), ("q99_100", 0.99, 1.0)):
        i = order[int(a * k):int(b * k)]
        out[f"y_{name}"] = float(y[i].mean()); out[f"mu_{name}"] = float(mu[i].mean())
        out[f"mae_{name}"] = float(np.abs(mu[i] - y[i]).mean()); out[f"nll_{name}"] = float(lp[i].mean())
        out[f"n_{name}"] = float(np.exp(np.log(n[i]).mean()))
    u = np.random.default_rng(1).random(y.size)
    pit = nbinom.cdf(y - 1, n, p) + u * nbinom.pmf(y, n, p)
    out["pit_mean"] = float(pit.mean()); out["pit_var"] = float(pit.var())
    return out


def crps_split(n, mu, y, device, cap=50000):
    """CRPS of the predicted negative binomial on at most `cap` bins (fixed draw), and its split
    (EVAL.md): `crps_oracle_scaled` = the lowest CRPS over one multiplier c of the mean of this
    target (grid 2**-2 .. 2**2 in steps of 0.25 in log2; in-sample, a diagnostic and never a
    calibration that is applied), `scale_error` = crps - crps_oracle_scaled. `crps_rel` = crps
    over the mean count of the drawn bins."""
    from minicandi.losses import nb_crps
    if y.size > cap:
        i = np.random.default_rng(0).choice(y.size, cap, replace=False)
        n, mu, y = n[i], mu[i], y[i]
    tn, tm, ty = (torch.as_tensor(v, dtype=torch.float64, device=device) for v in (n, mu, y))
    with torch.no_grad():
        grid = [2.0 ** (k / 4.0) for k in range(-8, 9)]
        vals = [float(nb_crps(tn, tm * c, ty).mean()) for c in grid]
    crps = vals[8]
    j = int(np.argmin(vals))
    return {"crps": crps, "crps_oracle_scaled": vals[j], "scale_error": crps - vals[j],
            "c_star_log2": float(np.log2(grid[j])), "crps_rel": crps / max(float(y.mean()), 1e-9)}


def corr(a, b):
    a, b = a - a.mean(), b - b.mean()
    d = float(np.sqrt((a * a).sum() * (b * b).sum()))
    return float((a * b).sum() / d) if d > 0 else float("nan")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--runs", required=True)
    ap.add_argument("--tables", required=True)
    ap.add_argument("--evalset", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--specs", required=True)
    ap.add_argument("--chroms", default="chr1,chr8,chr21")
    ap.add_argument("--windows", type=int, default=96)
    ap.add_argument("--remap", default="")
    ap.add_argument("--device", default="auto")
    ap.add_argument("--targets-step", type=int, default=1)
    ap.add_argument("--batch", type=int, default=16)
    ap.add_argument("--from-frac", type=float, default=0.0,
                    help="only windows that start at or after this fraction of the chromosome")
    ap.add_argument("--coarse", default="",
                    help="block sizes in bins (e.g. 40,200 = 1 kb, 5 kb): also score block sums")
    ap.add_argument("--task", default="impute", choices=("impute", "denoise"),
                    help="denoise: the target enters as a binomially thinned half (p = 0.5) at half "
                         "its depth, and the complement half is scored at half depth")
    ap.add_argument("--region-bins", type=int, default=0,
                    help="draw --windows regions of this many bins on their own grid; a model with "
                         "a shorter window predicts each region in consecutive windows (so models "
                         "of different context are scored on the same bins); 0 = the model's window")
    ap.add_argument("--max-inputs", type=int, default=0,
                    help="thinned inputs: keep the control and n other input assays of the cell, "
                         "n uniform in 1..max-inputs and the assays uniform, both from a generator "
                         "seeded by the target's track name (the same set for every run); 0 = all")
    a = ap.parse_args(argv)
    coarse = [int(x) for x in a.coarse.split(",") if x.strip()]
    from scipy.stats import spearmanr
    device = a.device if a.device != "auto" else ("cuda" if torch.cuda.is_available() else "cpu")
    specs = [s.strip() for s in a.specs.split(";") if s.strip()]
    ev = json.loads(Path(a.evalset).read_text())
    ev["tables_sha256"] = tables_sha256(a.tables)         # the pilot tables are a path-rewritten copy
    tmp = Path(tempfile.mkdtemp())
    evp = tmp / "evalset.json"
    evp.write_text(json.dumps(ev))
    typical = IT.typical_cout(a.tables)
    rows, out = [], Path(a.out)
    for run in a.runs.split(","):
        model, cfg = load(run, a.remap, device)
        selfcond = hasattr(model, "sc_in")
        p = Predictor(run, a.tables, evp, split="val", out=tmp / "o", model=model, config=cfg,
                      device=device, log=lambda *m: None)
        L = p.L
        rng = np.random.default_rng(20261222)
        wins = {}
        for c in a.chroms.split(","):
            G = a.region_bins or L
            if G % L:
                raise ValueError(f"--region-bins {G} is not a multiple of the window of {L} bins")
            starts = [w for w, _, _ in tiles(p.ds.n_bins[c], G, G)
                      if w >= a.from_frac * p.ds.n_bins[c]]
            wins[c] = sorted(rng.choice(starts, size=min(a.windows, len(starts)), replace=False))
        jobs = p.jobs[:: a.targets_step]
        if a.max_inputs:
            jobs = [dict(j, inputs=thin_inputs(p.ds, j, a.max_inputs)) for j in jobs]
        t0 = time.time()
        for ji, job in enumerate(jobs):
            row = p.ds.rows[job["target"]]
            t = C.TRACK_INDEX[row["assay"]]
            acc = {s: {"n": [], "mu": []} for s in specs}
            ys = []
            todo = [(c, int(w) + i * L) for c in wins for w in wins[c] for i in range(G // L)]
            for b0 in range(0, len(todo), a.batch):
                part = todo[b0:b0 + a.batch]
                with p._hidden_target(job):
                    batch = C.collate([p.ds.window(c, w, job["inputs"], [job["target"]])
                                       for c, w in part])
                yb = np.stack([p.ds.read(job["target"], c, w, L) for c, w in part])
                b = {k: (v.to(device) if torch.is_tensor(v) else v) for k, v in batch.items()}
                if a.task == "denoise":
                    half = np.random.default_rng([20261225, ji, b0]).binomial(yb, 0.5)
                    b["x_counts"][:, :, t] = torch.as_tensor(half, dtype=b["x_counts"].dtype,
                                                            device=device)
                    b["x_avail"][:, t] = True
                    b["c_in"][:, t] = b["c_out"][:, t].to(b["c_in"].dtype)
                    b["c_in"][:, t, C.LOG2_DEPTH_COL] -= 1.0
                    b["c_out"][:, t, C.LOG2_DEPTH_COL] -= 1.0
                    b["y_kind"][:, t] = C.KIND_CORRECT
                    yb = yb - half
                ys.append(yb)
                for s in specs:
                    spec = IT.parse_spec(s)
                    with torch.no_grad():
                        if selfcond:
                            model.sc_eval_iters = int(spec["k"])
                            model.sc_wide = typical if spec["wide"] else None
                            model.sc_wide_narrow = (spec["wide"] == 2
                                                    or bool(cfg.get("sc_wide_narrow", False)))
                            model.sc_stop_tol = float(spec["stop"]); model.sc_rounds = [0.0, 0]
                            o = model(b)
                            acc[s].setdefault("rounds", []).append(model.sc_rounds)
                        else:
                            o = IT.FillIterator(model, spec, typical).to(device)(b)
                    for k in ("n", "mu"):
                        acc[s][k].append(o[k][:, :, t].double().cpu().numpy())
            y2 = np.concatenate(ys).astype(np.float64)
            y = y2.ravel()
            for s in specs:
                n2, mu2 = np.concatenate(acc[s]["n"]), np.concatenate(acc[s]["mu"])
                n, mu = n2.ravel(), mu2.ravel()
                extra = {}
                for P in coarse:      # block sums; the NB of a sum: sizes and means add (approximation)
                    blk = lambda v: v[:, :(L // P) * P].reshape(len(v), L // P, P).sum(2).ravel()  # noqa: E731
                    nb_, mb_, yb_ = blk(n2), blk(mu2), blk(y2)
                    extra[f"nll_b{P}"] = nb_nll(nb_, mb_, yb_)
                    extra[f"mse_log1p_b{P}"] = float(((np.log1p(mb_) - np.log1p(yb_)) ** 2).mean())
                    extra[f"pearson_log1p_b{P}"] = corr(np.log1p(mb_), np.log1p(yb_))
                rows.append({"run": run, "spec": s, "track": job["track"], "assay": row["assay"],
                             "n_inputs": len({p.ds.rows[m]["assay"] for m in job["inputs"]}
                                             - {C.CONTROL}),
                             "cell": row["cell"], "bins": int(y.size), "nll": nb_nll(n, mu, y),
                             "pearson": corr(mu, y), "pearson_log1p": corr(np.log1p(mu), np.log1p(y)),
                             "spearman": float(spearmanr(mu, y).statistic),
                             "mse_log1p": float(((np.log1p(mu) - np.log1p(y)) ** 2).mean()),
                             **coverage(n, mu, y), **crps_split(n, mu, y, device), **extra,
                             **({"rounds": float(sum(r[0] for r in acc[s]["rounds"])
                                                 / max(sum(r[1] for r in acc[s]["rounds"]), 1))}
                                if acc[s].get("rounds") else {})})
            print(f"{run} {job['track']} {ji + 1}/{len(jobs)} {time.time() - t0:.0f} s", flush=True)
            summary = summarize(rows, specs)
            tmpf = out.with_suffix(".tmp")
            tmpf.write_text(json.dumps({"args": vars(a), "rows": rows, "summary": summary}, indent=1))
            tmpf.replace(out)
    for r in summarize(rows, specs):
        print(json.dumps(r))
    return 0


METRICS = ("nll", "pearson", "pearson_log1p", "spearman", "mse_log1p", "crps", "crps_oracle_scaled",
           "scale_error", "crps_rel", "cov90", "cov50", "pit_mean", "pit_var")


def summarize(rows, specs) -> list:
    out = []
    for run in sorted({r["run"] for r in rows}):
        base = {r["track"]: r for r in rows if r["run"] == run and r["spec"] == specs[0]}
        for s in specs:
            mine = [r for r in rows if r["run"] == run and r["spec"] == s and r["track"] in base]
            if not mine:
                continue
            d = {"run": run, "spec": s, "tracks": len(mine)}
            for m in METRICS:
                v = np.array([r[m] for r in mine])
                b = np.array([base[r["track"]][m] for r in mine])
                d[m] = float(np.nanmean(v))
                d["d_" + m] = float(np.nanmean(v - b))
                d["better_" + m] = int(np.nansum((v < b) if m in ("nll", "mse_log1p", "crps") else (v > b)))
            out.append(d)
    return out


if __name__ == "__main__":
    sys.exit(main())
