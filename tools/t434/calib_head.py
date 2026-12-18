"""Calibration lead (t434): forward-pass condition check, and new output heads on the frozen trunk.

No model, training or scorer code is changed. The frozen run is loaded with `registry.load_run`;
a forward hook on `head_mlp` reads the per-track head features (32 per bin and track) that the
unchanged NB head (`NBHead`) maps to (mu, n). A new head reads those features and the unchanged
(mu, n), and emits a new count distribution. Nothing here reads a validation experiment to fit.

    python calib_head.py step1   --run R --evalset EV --libs LIBS.tsv --task i --n-regions 32 --out D
        library i of LIBS: on the first n evaluation regions, the target's pr2 half is predicted in
        two conditions with the same C' (half depth): imputation (the library is not an input) and
        denoising (its pr1 half is an input, kind 3, with the training bin mask at bin_mask_frac).
        Writes D/step1_<i>.npz: per stratum of the imputed mean x bin group (masked / visible)
        sums of log n and log mu in both conditions, and PIT sums, coverage and NLL against the pr2
        counts in both conditions.
    python calib_head.py extract --run R --evalset EV --libs LIBS.tsv --task i --out D
        [--train-windows 48 --chroms chr1,chr8,chr21]
        library i, imputation condition at full depth (target `counts`, the board's condition):
        a validation library on every evaluation region (bins in the prediction store's order), a
        training library on random windows of the given chromosomes that overlap no evaluation
        region. Writes D/<target>/{h.npy (float16 [N, 32]), mu.npy, n.npy (float32), y.npy}.
    python calib_head.py fit     --feat D --libs LIBS.tsv --out F [--epochs 3]
        fits every head in HEADS on the training libraries not held out, reports held-out NLL,
        PIT deviation, coverage and CRPS on the held-out training libraries (every 5th training
        library by (assay, cell)), writes F/<head>.pt and F/fit.json.
    python calib_head.py score   --feat D --heads F --evalset EV --libs LIBS.tsv --task i --out S
        validation library i: the board's measures for the unchanged head and each new head ->
        S/score_<i>.json (per-target PIT sums per stratum, CRPS and oracle-scaled CRPS, coverage).
    python calib_head.py board   --scores S --evalset EV --out S/board.json   (macro over assays)
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

MU_EDGES = np.array([0.05, 0.1, 0.2, 0.4, 0.8, 1.6, 3.2, 6.4, 12.8, 25.6])
S_MU = len(MU_EDGES) + 1
PIT_GRID = np.linspace(0.0, 1.0, 21)
P_EPS = 1e-9
REGIME = "leave_one_assay_out"
HEADS = ("nb_size", "nb_background", "mix3", "mix3_mean")
GROUPS = {"repressive": ("H3K27me3", "H3K9me3"),
          "broad_active": ("H3K36me3", "H3K79me2", "H3K79me1", "H4K20me1", "H3K4me1"),
          "accessibility": ("DNase-seq", "ATAC-seq")}


def mark_group(assay: str) -> str:
    for g, a in GROUPS.items():
        if assay in a:
            return g
    return "sharp_active"


def read_libs(path) -> list:
    with open(path, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


# ------------------------------------------------------------------------------- model and data

class Frozen:
    """The frozen run, its dataset in val mode (reads training and validation rows), and a hook
    that keeps the head features of the last forward."""

    def __init__(self, run, evalset, threads=None, tables=None):
        import torch
        from minicandi.registry import load_run
        from minicandi.dataset import OnionDataset
        from minicandi import contract as C
        if threads:
            torch.set_num_threads(int(threads))
        self.torch, self.C = torch, C
        self.model, cfg = load_run(run)
        self.ev = json.loads(Path(evalset).read_text())
        rb = int(self.ev["region_bins"])
        cfg = dict(cfg)
        L = int(cfg.get("context_bins") or 1024)
        cfg.update({"context_bins": L, "evalset": str(evalset), "region_bins": rb,
                    "allow_blind": False})
        cfg.setdefault("batch_size", 8)
        self.cfg, self.L, self.rb = cfg, L, rb
        # `tables`: the fold's tables for a trunk trained with libraries left out (the left-out
        # tracks are `val` rows there, so they are in no training set and not in the average)
        self.ds = OnionDataset(tables or self.ev["tables_dir"], "val", cfg, seed=0)
        self._h = {}
        self.model.head_mlp.register_forward_hook(lambda m, i, o: self._h.__setitem__("h", o))

    def forward(self, wins, t):
        """(h [B, L, 32] float32, mu, n [B, L] float64) of track index t."""
        batch = self.C.collate(wins)
        with self.torch.no_grad():
            o = self.model(batch)
        h = self._h["h"][:, :, t, :].float().numpy()
        return h, o["mu"][:, :, t].double().numpy(), o["n"][:, :, t].double().numpy()

    def inputs_of(self, lib) -> list:
        """The imputation inputs: the evalset's for a validation target, else the cell's other
        training base views (the rule the evalset applies; checked by `probe`)."""
        return lib["inputs"].split(",")

    def eval_base(self) -> dict:
        """(cell, assay) -> the base view of each training track by the evalset's rule: the
        `base` view first, then the dataset's base rank. It differs from `train_base` of this run,
        which prefers the no-deduplication view; `libs` checks it against the evalset's inputs."""
        from minicandi.dataset import view_of, _base_rank
        ds = self.ds
        out = {}
        for k, v in ds.train_tracks.items():
            v = [m for m in v if m not in ds.defective]
            v = [m for m in v if view_of(ds.rows[m])[0] == "base"]
            if v:                       # a track with no `base` view is not an evalset input
                out[k] = min(v, key=lambda m: _base_rank(ds.rows[m]))
        return out


def eval_regions(ev):
    return [(str(c), int(s)) for c, s in ev["regions"]]


def overlaps(chrom, s, e, regs, rb):
    return any(c == chrom and s < s0 + rb and s0 < e for c, s0 in regs)


# ------------------------------------------------------------------------------- NB primitives

def nb_logpmf(y, n, mu):
    from scipy.special import gammaln
    p = np.clip(n / (n + mu), P_EPS, 1 - P_EPS)
    return gammaln(y + n) - gammaln(n) - gammaln(y + 1.0) + n * np.log(p) + y * np.log1p(-p)


def nb_cdf(k, n, mu):
    from scipy.special import betainc
    p = np.clip(n / (n + mu), P_EPS, 1 - P_EPS)
    return np.where(k >= 0, betainc(n, np.maximum(k, 0.0) + 1.0, p), 0.0)


def mix_cdf(k, w, n, mu):
    """CDF at k [N] of the mixture with weights w, sizes n, means mu [N, K]."""
    return (w * nb_cdf(k[:, None], n, mu)).sum(1)


def mix_sample(w, n, mu, rng):
    u = rng.random(w.shape[0])
    k = (np.cumsum(w, 1) < u[:, None]).sum(1).clip(max=w.shape[1] - 1)
    i = np.arange(w.shape[0])
    nn, mm = n[i, k], mu[i, k]
    return rng.poisson(rng.gamma(shape=nn, scale=mm / nn)).astype(np.float64)


def mix_crps(y, w, n, mu, tmax=8192):
    """Exact CRPS sum_t (F(t) - 1[t >= y])^2 of a NB mixture, truncated at a per-bin T well past
    y and the bulk of every component (bucketed by powers of two, T <= tmax)."""
    N, K = w.shape
    var = mu + mu * mu / n
    # a component with a weight under 1e-6 does not set T: its part of the sum is under 1e-12 T
    bulk = np.where(w >= 1e-6, mu + 10.0 * np.sqrt(var) + 16.0, 0.0).max(1)
    need = np.maximum(y + 2.0, bulk)
    T = np.minimum(2.0 ** np.ceil(np.log2(np.maximum(need, 16.0))), tmax).astype(np.int64)
    out = np.empty(N)
    p = np.clip(n / (n + mu), P_EPS, 1 - P_EPS)
    for tb in np.unique(T):
        idx = np.flatnonzero(T == tb)
        step = max(1, int(2e7 // (tb * K)))
        t = np.arange(tb, dtype=np.float64)
        for c0 in range(0, idx.size, step):
            ii = idx[c0:c0 + step]
            nn, pp, ww = n[ii][:, :, None], p[ii][:, :, None], w[ii][:, :, None]
            # log pmf(t) = n log p + sum_{j<t} log((j + n) / (j + 1) (1 - p))
            lr = np.log((t[None, None, :-1] + nn) / (t[None, None, :-1] + 1.0)) + np.log1p(-pp)
            lp = np.concatenate([nn * np.log(pp), nn * np.log(pp) + np.cumsum(lr, 2)], 2)
            F = np.minimum((ww * np.exp(lp)).sum(1).cumsum(1), 1.0)            # [b, T]
            H = (t[None, :] >= y[ii][:, None])
            out[ii] = ((F - H) ** 2).sum(1)
    return out


# ------------------------------------------------------------------------------- heads

def head_params(name, out, mu0, n0):
    """Torch: head output `out` [N, P] and the unchanged (mu0, n0) [N] -> (log w, mu, n) [N, K]."""
    import torch
    lm0, ln0 = torch.log(mu0), torch.log(n0)
    if name == "nb_size":
        ln = (ln0 + out[:, 0]).clamp(math.log(1e-3), math.log(1e4))
        return torch.zeros_like(mu0)[:, None], mu0[:, None], ln.exp()[:, None]
    if name == "nb_background":
        # mean mu0 + b, variance of the sum of NB(mu0, n_s) and an independent NB(b, n_b)
        b = torch.exp((out[:, 0] - 4.0).clamp(max=12.0))
        nb_ = torch.exp(out[:, 1].clamp(-7.0, 9.0))
        ns = torch.exp((ln0 + out[:, 2]).clamp(math.log(1e-3), math.log(1e4)))
        m = mu0 + b
        exc = mu0 * mu0 / ns + b * b / nb_
        n = (m * m / exc.clamp_min(1e-12)).clamp(1e-3, 1e4)
        return torch.zeros_like(mu0)[:, None], m[:, None], n[:, None]
    if name in ("mix3", "mix3_mean"):
        logw = torch.log_softmax(out[:, 0:3], 1)
        off = torch.tensor([-0.7, 0.0, 0.7], dtype=out.dtype)
        a = out[:, 3:6] + off - torch.log(torch.exp(off).mean())     # init: mean exactly mu0
        lmu = lm0[:, None] + a
        if name == "mix3_mean":           # the mixture's mean is exactly mu0
            lmu = lmu - torch.logsumexp(logw + a, 1, keepdim=True)
        ln = (ln0[:, None] + out[:, 6:9]).clamp(math.log(1e-3), math.log(1e4))
        return logw, lmu.exp().clamp(1e-6, 1e6), ln.exp()
    raise ValueError(name)


N_OUT = {"nb_size": 1, "nb_background": 3, "mix3": 9, "mix3_mean": 9}


def make_net(name, d_in, width=64):
    import torch
    net = torch.nn.Sequential(torch.nn.Linear(d_in, width), torch.nn.GELU(),
                              torch.nn.Linear(width, width), torch.nn.GELU(),
                              torch.nn.Linear(width, N_OUT[name]))
    torch.nn.init.zeros_(net[-1].weight)
    torch.nn.init.zeros_(net[-1].bias)
    return net


def head_inputs(h, mu0, n0):
    """Per-bin head input: the 32 features, log mu0, log n0 (float32)."""
    return np.concatenate([h.astype(np.float32), np.log(mu0)[:, None].astype(np.float32),
                           np.log(n0)[:, None].astype(np.float32)], 1)


def torch_nll(logw, mu, n, y):
    import torch
    p_log = torch.log(n / (n + mu))
    q_log = torch.log(mu / (n + mu))
    yy = y[:, None]
    lp = (torch.lgamma(yy + n) - torch.lgamma(n) - torch.lgamma(yy + 1.0) + n * p_log
          + yy * q_log)
    return -torch.logsumexp(logw + lp, 1)


def apply_head(name, state, h, mu0, n0, chunk=1 << 20):
    """numpy (w, mu, n) [N, K] of a fitted head."""
    import torch
    net = make_net(name, state["d_in"])
    net.load_state_dict(state["net"])
    net.eval()
    xm, xs = state["x_mean"], state["x_sd"]
    W, M, Nn = [], [], []
    with torch.no_grad():
        for c0 in range(0, mu0.size, chunk):
            sl = slice(c0, c0 + chunk)
            x = torch.from_numpy((head_inputs(h[sl], mu0[sl], n0[sl]) - xm) / xs)
            lw, m, n = head_params(name, net(x).double(), torch.from_numpy(mu0[sl]),
                                   torch.from_numpy(n0[sl]))
            W.append(lw.exp().numpy()); M.append(m.numpy()); Nn.append(n.numpy())
    return np.concatenate(W), np.concatenate(M), np.concatenate(Nn)


# ------------------------------------------------------------------------------- distribution stats

def dist_stats(y, w, n, mu, rng, strata=None, crps=True):
    """PIT sums (pooled and per stratum), coverage, tail share, CRPS of one distribution."""
    Fy, Fm = mix_cdf(y, w, n, mu), mix_cdf(y - 1.0, w, n, mu)
    ys = mix_sample(w, n, mu, rng)
    Sy, Sm = mix_cdf(ys, w, n, mu), mix_cdf(ys - 1.0, w, n, mu)
    den = np.maximum(Fy - Fm, 1e-12)
    curve = lambda m: [float(np.clip((u - Fm[m]) / den[m], 0, 1).sum()) for u in PIT_GRID]  # noqa
    out = {"N": int(y.size), "pit": {"__pooled__": [curve(slice(None)), int(y.size)]}}
    for k, m in (strata or {}).items():
        if m.any():
            out["pit"][k] = [curve(m), int(m.sum())]
    for L in (50, 90, 98):
        lo = (1 - L / 100) / 2
        out[f"cov{L}"] = float(((Fy >= lo) & (Fm < 1 - lo)).mean())
        out[f"cov{L}_cal"] = float(((Sy >= lo) & (Sm < 1 - lo)).mean())
    out["above_p99"] = float((Fm >= 0.99).mean())
    out["above_p99_cal"] = float((Sm >= 0.99).mean())
    m = (w * mu).sum(1)
    out["sum_mean"], out["sum_y"] = float(m.sum()), float(y.sum())
    out["nll"] = float(-np.log(np.maximum((w * np.exp(nb_logpmf(y[:, None], n, mu))).sum(1),
                                          1e-300)).mean())
    if crps:
        out["crps"] = float(mix_crps(y, w, n, mu).mean())
    return out


def oracle_crps(y, w, n, mu, fit_budget=5000):
    """The oracle rescale (all component means x 2^c): c by a nested grid search on the first
    `fit_budget` bins (steps 0.5, 0.1, 0.02 from [-2, 2]; the scorer's
    `candi.bench.distributional.oracle_scale` uses steps 0.25 and 0.01 on [-6, 6]), then the
    CRPS of the rescaled distribution on every given bin."""
    sel = slice(0, fit_budget)

    def fit(c):
        return float(mix_crps(y[sel], w[sel], n[sel], mu[sel] * 2.0 ** c).mean())
    c = 0.0
    for lo, hi, step in ((-2.0, 2.0, 0.5), (-0.4, 0.4, 0.1), (-0.08, 0.08, 0.02)):
        c = float(min(np.arange(c + lo, c + hi + 1e-9, step), key=fit))
    return c, float(mix_crps(y, w, n, mu * 2.0 ** c).mean())


# ------------------------------------------------------------------------------- step 1

_FZ = {}


def frozen(a):
    """One model and dataset per process (several libraries per array task)."""
    if "fz" not in _FZ:
        _FZ["fz"] = Frozen(a.run, a.evalset, a.threads, getattr(a, "tables", "") or None)
    return _FZ["fz"]


def cmd_step1(a) -> int:
    fz = frozen(a)
    sub = [l for l in read_libs(a.libs) if l["step1"] == "1"
           and (not a.role or l["role"] in a.role.split(","))]
    if a.task >= len(sub):
        print(f"[step1] no library {a.task}")
        return 0
    lib = sub[a.task]
    tgt, assay = lib["target"], lib["assay"]
    t = fz.C.TRACK_INDEX[assay]
    inputs = fz.inputs_of(lib)
    regs = eval_regions(fz.ev)
    regs = regs[:: max(1, len(regs) // a.n_regions)][: a.n_regions]   # spread, never a prefix
    frac = float(fz.cfg.get("bin_mask_frac", 0.25))
    acc = {k: np.zeros((2, S_MU)) for k in
           ("N", "logn_imp", "logn_den", "logmu_imp", "logmu_den", "dlogn2", "dlogmu2",
            "y", "mu_imp", "mu_den", "nll_imp", "nll_den", "cov90_imp", "cov90_den",
            "cov90_cal_imp", "cov90_cal_den",
            # mean accuracy of the imputation condition: sums for the correlation and the squared
            # error of predicted mean against observed count, raw and log(1 + x)
            "y2", "mu2_imp", "ymu_imp", "l_y", "l_y2", "l_mu_imp", "l_mu2_imp", "l_ymu_imp")}
    pit = {k: np.zeros((2, S_MU, len(PIT_GRID))) for k in ("imp", "den")}
    rng = np.random.default_rng([434, a.task])
    t0 = time.time()
    B = a.batch
    tiles = [(c, s + k * fz.L) for c, s in regs for k in range(fz.rb // fz.L)
             if s + (k + 1) * fz.L <= fz.ds.n_bins.get(c, 0)]
    for b0 in range(0, len(tiles), B):
        tl = tiles[b0:b0 + B]
        w_imp, w_den, masks = [], [], []
        for c, s in tl:
            bm = np.zeros((fz.L, fz.C.A), bool)
            col = rng.random(fz.L) < frac
            bm[:, t] = col
            masks.append(col)
            w_imp.append(fz.ds.window(c, s, inputs, [tgt], target_file="pr2"))
            if not a.imp_only:
                w_den.append(fz.ds.window(c, s, inputs + [tgt], [tgt], x_bin_mask=bm,
                                          halves_tracks=[assay]))
        for wi, wd in zip(w_imp, w_den):
            assert int(wi["y_kind"][t]) == fz.C.KIND_IMPUTE and int(wd["y_kind"][t]) == fz.C.KIND_SAME
            assert np.array_equal(wi["y_counts"][:, t].numpy(), wd["y_counts"][:, t].numpy())
            assert np.allclose(wi["c_out"][t].numpy(), wd["c_out"][t].numpy())
        _, mu_i, n_i = fz.forward(w_imp, t)
        if a.imp_only:                      # the denoising columns then repeat the imputation
            mu_d, n_d = mu_i, n_i
        else:
            _, mu_d, n_d = fz.forward(w_den, t)
        y = np.stack([w["y_counts"][:, t].numpy() for w in w_imp]).astype(np.float64)
        mk = np.stack(masks)
        y, mu_i, n_i, mu_d, n_d, mk = (x.reshape(-1) for x in (y, mu_i, n_i, mu_d, n_d, mk))
        g = np.searchsorted(MU_EDGES, mu_i, side="right")
        grp = (~mk).astype(np.int64)            # 0 = masked bin (input blank), 1 = visible
        for gi in (0, 1):
            sel = grp == gi
            gg = g[sel]
            bc = lambda v: np.bincount(gg, weights=v[sel], minlength=S_MU)  # noqa
            acc["N"][gi] += np.bincount(gg, minlength=S_MU)
            acc["logn_imp"][gi] += bc(np.log(n_i)); acc["logn_den"][gi] += bc(np.log(n_d))
            acc["logmu_imp"][gi] += bc(np.log(mu_i)); acc["logmu_den"][gi] += bc(np.log(mu_d))
            acc["dlogn2"][gi] += bc(np.log(n_d / n_i) ** 2)
            acc["dlogmu2"][gi] += bc(np.log(mu_d / mu_i) ** 2)
            acc["y"][gi] += bc(y); acc["mu_imp"][gi] += bc(mu_i); acc["mu_den"][gi] += bc(mu_d)
            ly, lm = np.log1p(y), np.log1p(mu_i)
            acc["y2"][gi] += bc(y * y); acc["mu2_imp"][gi] += bc(mu_i * mu_i)
            acc["ymu_imp"][gi] += bc(y * mu_i)
            acc["l_y"][gi] += bc(ly); acc["l_y2"][gi] += bc(ly * ly)
            acc["l_mu_imp"][gi] += bc(lm); acc["l_mu2_imp"][gi] += bc(lm * lm)
            acc["l_ymu_imp"][gi] += bc(ly * lm)
            for cond, mu_, n_ in ((("imp", mu_i, n_i),) if a.imp_only
                                  else (("imp", mu_i, n_i), ("den", mu_d, n_d))):
                st = dist_stats_bins(y, mu_, n_, rng)
                acc[f"nll_{cond}"][gi] += bc(st["nll"])
                acc[f"cov90_{cond}"][gi] += bc(st["cov90"])
                acc[f"cov90_cal_{cond}"][gi] += bc(st["cov90_cal"])
                for j in range(len(PIT_GRID)):
                    pit[cond][gi, :, j] += bc(st["pit"][j])
    np.savez(Path(a.out) / f"step1_{a.task}.npz", **acc, pit_imp=pit["imp"], pit_den=pit["den"])
    meta = {"target": tgt, "assay": assay, "cell": lib["cell"], "role": lib["role"],
            "group": mark_group(assay), "windows": len(tiles), "inputs": inputs,
            "seconds": time.time() - t0, "bin_mask_frac": frac}
    (Path(a.out) / f"step1_{a.task}.json").write_text(json.dumps(meta, indent=1))
    print(f"[step1] {a.task} {tgt} {assay} {len(tiles)} windows {time.time() - t0:.0f} s", flush=True)
    return 0


def dist_stats_bins(y, mu, n, rng):
    """Per-bin NB indicators: NLL, 90% coverage (observed and one draw), non-randomized PIT terms."""
    Fy, Fm = nb_cdf(y, n, mu), nb_cdf(y - 1.0, n, mu)
    ys = rng.poisson(rng.gamma(shape=n, scale=mu / n)).astype(np.float64)
    Sy, Sm = nb_cdf(ys, n, mu), nb_cdf(ys - 1.0, n, mu)
    den = np.maximum(Fy - Fm, 1e-12)
    return {"nll": -nb_logpmf(y, n, mu), "cov90": ((Fy >= 0.05) & (Fm < 0.95)).astype(float),
            "cov90_cal": ((Sy >= 0.05) & (Sm < 0.95)).astype(float),
            "pit": [np.clip((u - Fm) / den, 0, 1) for u in PIT_GRID]}


# ------------------------------------------------------------------------------- libraries

def cmd_libs(a) -> int:
    """LIBS.tsv: every validation imputation target of the regime (with the evalset's inputs) and
    every training track's base view (`train_base`); `step1` = 1 on all validation targets and on
    one training library per assay (cells in turn), the subset of the forward-pass check."""
    fz = Frozen(a.run, a.evalset, 1, a.tables or None)
    rows = []
    eb = fz.eval_base()
    n_diff = 0
    for t in fz.ev["imputation_targets"]:
        if t["regime"] == REGIME and t["split"] == "val":
            r = fz.ds.rows[t["target"]]
            rows.append({"target": t["target"], "assay": r["assay"], "cell": r["cell"],
                         "role": "val", "inputs": ",".join(t["inputs"]), "step1": 1})
            mine = sorted(m for (c, a_), m in eb.items() if c == r["cell"] and a_ != r["assay"])
            if sorted(t["inputs"]) != mine:
                n_diff += 1
                print(f"[libs] inputs rule differs for {t['target']}: evalset only "
                      f"{sorted(set(t['inputs']) - set(mine))} rule only "
                      f"{sorted(set(mine) - set(t['inputs']))}", flush=True)
    print(f"[libs] the rule differs from the evalset's inputs on {n_diff} validation targets",
          flush=True)
    for (c, a_), m in sorted(eb.items(), key=lambda kv: (kv[0][1], kv[0][0])):
        if a_ == fz.C.CONTROL:
            continue
        ins = sorted(m2 for (c2, a2), m2 in eb.items() if c2 == c and a2 != a_)
        if not [m2 for m2 in ins if fz.ds.rows[m2]["assay"] != fz.C.CONTROL]:
            continue                                  # no other assay in the cell: no imputation
        rows.append({"target": m, "assay": a_, "cell": c, "role": "train",
                     "inputs": ",".join(ins), "step1": 0})
    if a.fold:                  # the left-out libraries: role `fold`, inputs by the same rule
        for l in read_libs(a.fold):
            assert (l["cell"], l["assay"]) not in eb, f"{l['target']} is still a training track"
            ins = sorted(m2 for (c2, a2), m2 in eb.items() if c2 == l["cell"])
            rows.append({"target": l["target"], "assay": l["assay"], "cell": l["cell"],
                         "role": "fold", "inputs": ",".join(ins), "step1": 1})
    tr = [r for r in rows if r["role"] == "train"]
    # one training library per assay, rotating over cells so that cells differ
    by = {}
    for r in tr:
        by.setdefault(r["assay"], []).append(r)
    for j, (a_, rs) in enumerate(sorted(by.items())):
        rs = sorted(rs, key=lambda r: r["cell"])
        rs[j % len(rs)]["step1"] = 1
        if len(rs) >= 6:                              # a second one for the frequent assays
            rs[(j + len(rs) // 2) % len(rs)]["step1"] = 1
    with open(a.out, "w", encoding="utf-8") as fh:
        cols = ["target", "assay", "cell", "role", "step1", "inputs"]
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")
    print(f"[libs] {len(rows)} libraries: {sum(r['role'] == 'val' for r in rows)} validation, "
          f"{len(tr)} training; step1 subset {sum(int(r['step1']) for r in rows)}", flush=True)
    return 0


# ------------------------------------------------------------------------------- extract

def cmd_extract(a) -> int:
    fz = frozen(a)
    libs = [l for l in read_libs(a.libs) if not a.role or l["role"] == a.role]
    if a.task >= len(libs):
        print(f"[extract] no library {a.task}")
        return 0
    lib = libs[a.task]
    tgt, assay = lib["target"], lib["assay"]
    t = fz.C.TRACK_INDEX[assay]
    inputs = fz.inputs_of(lib)
    od = Path(a.out) / tgt
    if (od / "DONE").is_file():
        print(f"[extract] skip {tgt}")
        return 0
    od.mkdir(parents=True, exist_ok=True)
    regs = eval_regions(fz.ev)
    if lib["role"] == "val":
        tiles = [(c, s + k * fz.L) for c, s in regs for k in range(fz.rb // fz.L)]
    else:
        rng = np.random.default_rng([434, 7, a.task])
        avoid = regs + [(str(c), int(s)) for c, s in fz.ev.get("fit_regions", [])]
        chroms = a.chroms.split(",")
        tiles = []
        while len(tiles) < a.train_windows:
            c = chroms[int(rng.integers(len(chroms)))]
            s = int(rng.integers(0, fz.ds.n_bins[c] - fz.L))
            if overlaps(c, s, s + fz.L, avoid, fz.rb) or any(c == c2 and abs(s - s2) < fz.L
                                                              for c2, s2 in tiles):
                continue
            if fz.ds.genome.has_mask and \
                    float(fz.ds.genome.mask(c, s, s + fz.L).mean()) < fz.ds.config["min_valid_frac"]:
                continue
            tiles.append((c, s))
    if a.limit_tiles:
        tiles = tiles[: a.limit_tiles]
    H, MU, NN, Y = [], [], [], []
    t0 = time.time()
    for b0 in range(0, len(tiles), a.batch):
        wins = [fz.ds.window(c, s, inputs, [tgt]) for c, s in tiles[b0:b0 + a.batch]]
        h, mu, n = fz.forward(wins, t)
        H.append(h.reshape(-1, h.shape[-1]).astype(np.float16))
        MU.append(mu.reshape(-1).astype(np.float32)); NN.append(n.reshape(-1).astype(np.float32))
        Y.append(np.stack([w["y_counts"][:, t].numpy() for w in wins]).reshape(-1).astype(np.int32))
    for k, v in (("h", H), ("mu", MU), ("n", NN), ("y", Y)):
        np.save(od / f"{k}.npy", np.concatenate(v))
    meta = {"target": tgt, "assay": assay, "cell": lib["cell"], "role": lib["role"],
            "tiles": tiles if lib["role"] != "val" else len(tiles), "inputs": inputs,
            "seconds": time.time() - t0}
    if lib["role"] == "val" and a.store:            # the store's own floats for this target
        import hashlib
        key = f"item/{tgt}/{REGIME}"
        z = np.load(Path(a.store) / (hashlib.sha1(key.encode()).hexdigest() + ".npz"))
        mu_s, n_s = z["mu"].reshape(-1), z["n"].reshape(-1)
        mu_s, n_s = mu_s[: sum(m.size for m in MU)], n_s[: sum(m.size for m in MU)]
        mu_m, n_m = np.concatenate(MU), np.concatenate(NN)
        meta["store_max_rel_mu"] = float(np.max(np.abs(mu_m - mu_s) / mu_s))
        meta["store_max_rel_n"] = float(np.max(np.abs(n_m - n_s) / n_s))
    (od / "meta.json").write_text(json.dumps(meta))
    (od / "DONE").write_text("1\n")
    print(f"[extract] {a.task} {tgt} {len(tiles)} windows {time.time() - t0:.0f} s "
          f"{ {k: v for k, v in meta.items() if k.startswith('store')} }", flush=True)
    return 0


# ------------------------------------------------------------------------------- fit

def load_feat(d, sub=1):
    z = {k: np.load(Path(d) / f"{k}.npy", mmap_mode="r") for k in ("h", "mu", "n", "y")}
    sl = slice(None, None, sub)
    return (np.asarray(z["h"][sl]), np.asarray(z["mu"][sl], np.float64),
            np.asarray(z["n"][sl], np.float64), np.asarray(z["y"][sl], np.float64))


def split_train(libs, role="train", every=5):
    tr = sorted([l for l in libs if l["role"] == role], key=lambda l: (l["assay"], l["cell"]))
    held = {l["target"] for i, l in enumerate(tr) if i % every == 2}
    return [l for l in tr if l["target"] not in held], [l for l in tr if l["target"] in held]


def cmd_fit(a) -> int:
    import torch
    torch.manual_seed(a.seed)
    torch.set_num_threads(int(a.threads or 1))
    libs = read_libs(a.libs)
    fit_libs, held_libs = split_train(libs, a.fit_role, a.held_every)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)

    def stack(ls):
        X, M, Nn, Y, A = [], [], [], [], []
        for l in ls:
            d = Path(a.feat) / l["target"]
            if not (d / "DONE").is_file():
                raise SystemExit(f"missing features {d}")
            h, mu, n, y = load_feat(d)
            ok = np.isfinite(mu) & np.isfinite(n) & (mu > 0) & (n > 0)
            X.append(head_inputs(h[ok], mu[ok], n[ok])); M.append(mu[ok]); Nn.append(n[ok])
            Y.append(y[ok]); A.append(np.full(ok.sum(), l["assay"], object))
        return (np.concatenate(X), np.concatenate(M), np.concatenate(Nn), np.concatenate(Y),
                np.concatenate(A))
    X, M, Nn, Y, _ = stack(fit_libs)
    Xh, Mh, Nh, Yh, Ah = stack(held_libs)
    xm, xs = X.mean(0), X.std(0) + 1e-6
    X, Xh = (X - xm) / xs, (Xh - xm) / xs
    print(f"[fit] {len(fit_libs)} fit libraries ({X.shape[0]} bins), {len(held_libs)} held out "
          f"({Xh.shape[0]} bins)", flush=True)
    res = {"fit_libraries": [l["target"] for l in fit_libs],
           "held_libraries": [l["target"] for l in held_libs], "heads": {}}
    rng = np.random.default_rng(a.seed)
    # held-out evaluation subsample (CRPS is the slow part)
    hs = rng.choice(Yh.size, min(Yh.size, a.eval_bins), replace=False)
    base = dist_stats(Yh[hs], np.ones((hs.size, 1)), Nh[hs, None], Mh[hs, None],
                      np.random.default_rng(1), crps=True)
    res["base_held"] = held_summary(base, Yh[hs], np.ones((hs.size, 1)), Nh[hs, None],
                                    Mh[hs, None], Ah[hs])
    print(f"[fit] base held-out {res['base_held']}", flush=True)
    Xt, Mt, Nt, Yt = (torch.from_numpy(v) for v in (X, M, Nn, Y))
    for name in (a.heads.split(",") if a.heads else HEADS):
        torch.manual_seed(a.seed)
        net = make_net(name, X.shape[1])
        opt = torch.optim.Adam(net.parameters(), lr=a.lr)
        steps = int(a.epochs * X.shape[0] / a.batch)
        t0 = time.time()
        for st in range(steps):
            lr = a.lr * (0.1 + 0.9 * 0.5 * (1 + math.cos(math.pi * st / steps)))
            for g in opt.param_groups:
                g["lr"] = lr
            idx = torch.randint(0, X.shape[0], (a.batch,))
            lw, mu, n = head_params(name, net(Xt[idx]).double(), Mt[idx], Nt[idx])
            base_nll = torch_nll(torch.zeros_like(Mt[idx])[:, None], Mt[idx][:, None],
                                 Nt[idx][:, None], Yt[idx])
            loss = (torch_nll(lw, mu, n, Yt[idx]) - base_nll).mean()
            opt.zero_grad()
            loss.backward()
            torch.nn.utils.clip_grad_norm_(net.parameters(), 1.0)
            opt.step()
            if st % 500 == 0 or st == steps - 1:
                print(f"[fit] {name} step {st}/{steps} loss-gain {loss.item():+.5f} "
                      f"{time.time() - t0:.0f} s", flush=True)
        state = {"name": name, "net": net.state_dict(), "d_in": X.shape[1],
                 "x_mean": xm.astype(np.float32), "x_sd": xs.astype(np.float32)}
        torch.save(state, out / f"{name}.pt")
        # held-out: the inputs are already standardized
        with torch.no_grad():
            lw, mu_t, n_t = head_params(name, net(torch.from_numpy(Xh[hs])).double(),
                                        torch.from_numpy(Mh[hs]), torch.from_numpy(Nh[hs]))
        w, mu, n = lw.exp().numpy(), mu_t.numpy(), n_t.numpy()
        st_ = dist_stats(Yh[hs], w, n, mu, np.random.default_rng(1), crps=True)
        res["heads"][name] = held_summary(st_, Yh[hs], w, n, mu, Ah[hs])
        res["heads"][name]["mean_ratio_to_base"] = float((w * mu).sum() / Mh[hs].sum())
        res["heads"][name]["seconds"] = time.time() - t0
        print(f"[fit] {name} held-out {res['heads'][name]}", flush=True)
    (out / "fit.json").write_text(json.dumps(res, indent=1))
    return 0


def held_summary(st, y, w, n, mu, assays):
    """Held-out training libraries: NLL, CRPS, coverage, and PIT deviation (pooled per assay, then
    the mean over assays, as the board aggregates)."""
    out = {k: st[k] for k in ("nll", "crps", "cov50", "cov50_cal", "cov90", "cov90_cal",
                              "cov98", "cov98_cal", "above_p99", "above_p99_cal")}
    devs = []
    for a_ in sorted(set(assays)):
        m = assays == a_
        Fy, Fm = mix_cdf(y[m], w[m], n[m], mu[m]), mix_cdf(y[m] - 1.0, w[m], n[m], mu[m])
        den = np.maximum(Fy - Fm, 1e-12)
        fb = np.array([np.clip((u - Fm) / den, 0, 1).mean() for u in PIT_GRID])
        devs.append(float(np.mean(np.abs(fb - PIT_GRID))))
    out["pit_dev_macro"] = float(np.mean(devs))
    return out


# ------------------------------------------------------------------------------- score

def cmd_score(a) -> int:
    import torch
    torch.set_num_threads(int(a.threads or 1))
    sys.path.insert(0, str(Path(a.kit) / "tools")) if a.kit else None
    from onion_eval.layers import load_strata_regions
    ev = json.loads(Path(a.evalset).read_text())
    sub = [l for l in read_libs(a.libs) if l["role"] == "val"]
    if a.task >= len(sub):
        print(f"[score] no library {a.task}")
        return 0
    lib = sub[a.task]
    rb = int(ev["region_bins"])
    regs = eval_regions(ev)
    sm = load_strata_regions(ev["strata_path"], ev["strata"], regs, rb)
    strata = {k: v.reshape(-1) for k, v in sm.items()}
    h, mu0, n0, y = load_feat(Path(a.feat) / lib["target"])
    ok = np.isfinite(mu0) & np.isfinite(n0) & (mu0 > 0) & (n0 > 0)
    assert ok.all(), f"{lib['target']}: {int((~ok).sum())} undefined bins"
    res = {"target": lib["target"], "assay": lib["assay"], "cell": lib["cell"],
           "group": mark_group(lib["assay"]), "arms": {}}
    order = ("mix3_mean", "mix3", "nb_background", "nb_size")
    arms = [("base", None)] + [(nm, Path(a.heads) / f"{nm}.pt")
                               for nm in (a.arms.split(",") if a.arms else order)
                               if (Path(a.heads) / f"{nm}.pt").is_file()]
    Path(a.out).mkdir(parents=True, exist_ok=True)
    dst = Path(a.out) / f"score_{a.task}.json"
    if dst.is_file():                                  # resume: keep the finished arms
        res["arms"] = json.loads(dst.read_text())["arms"]
    # the CRPS (an exact sum over counts, slow for a wide mixture) is taken on a fixed random
    # subsample of the bins, the same for every arm; PIT, coverage and the tail use every bin
    sub = np.random.default_rng([434, 99, a.task]).permutation(y.size)[: a.crps_bins]
    res["crps_bins"] = int(sub.size)
    for nm, path in arms:
        if nm in res["arms"]:
            continue
        t0 = time.time()
        if path is None:
            w, mu, n = np.ones((y.size, 1)), mu0[:, None], n0[:, None]
        else:
            w, mu, n = apply_head(nm, torch.load(path, weights_only=False), h, mu0, n0)
        st = dist_stats(y, w, n, mu, np.random.default_rng([434, a.task]), strata, crps=False)
        t1 = time.time()
        st["crps"] = float(mix_crps(y[sub], w[sub], n[sub], mu[sub]).mean())
        t2 = time.time()
        c, orc = oracle_crps(y[sub], w[sub], n[sub], mu[sub])
        st.update(oracle_c=c, crps_oracle_scaled=orc, scale_error=st["crps"] - orc)
        m = (w * mu).sum(1)
        st["mean_abs_log_ratio_to_base"] = float(np.mean(np.abs(np.log(m / mu0))))
        st["log1p_corr_to_base"] = float(np.corrcoef(np.log1p(m), np.log1p(mu0))[0, 1])
        st["by_mu"] = by_mu_stratum(y, w, n, mu, mu0)
        Tn = np.where(w >= 1e-6, mu + 10.0 * np.sqrt(mu + mu * mu / n) + 16.0, 0.0).max(1)
        st["share_bins_T_over_1024"] = float((Tn > 1024).mean())
        st["seconds"] = [t1 - t0, t2 - t1, time.time() - t2]
        if path is None and a.check_closed_form:
            from candi.metrics import nb_crps
            from candi.bench.distributional import p_from_mu
            cf = np.asarray(nb_crps(n0, p_from_mu(n0, mu0), y))
            st["closed_form_crps_all_bins"] = float(cf.mean())
            st["closed_form_crps_subsample"] = float(cf[sub].mean())
        res["arms"][nm] = st
        dst.write_text(json.dumps(res))
        print(f"[score] {lib['target']} {nm} crps {st['crps']:.4f} orc {orc:.4f} "
              f"cov90 {st['cov90']:.4f} wide {st['share_bins_T_over_1024']:.3f} "
              f"{' '.join(f'{x:.0f}' for x in st['seconds'])} s", flush=True)
    return 0


def by_mu_stratum(y, w, n, mu, mu0):
    """Per stratum of the unchanged predicted mean: observed / predicted mean, 90% coverage,
    above-p99 share and PIT deviation of this arm."""
    g = np.searchsorted(MU_EDGES, mu0, side="right")
    out = []
    for k in range(S_MU):
        m = g == k
        if m.sum() < 50:
            out.append(None)
            continue
        Fy, Fm = mix_cdf(y[m], w[m], n[m], mu[m]), mix_cdf(y[m] - 1.0, w[m], n[m], mu[m])
        den = np.maximum(Fy - Fm, 1e-12)
        fb = np.array([np.clip((u - Fm) / den, 0, 1).sum() for u in PIT_GRID])
        out.append({"N": int(m.sum()), "sum_y": float(y[m].sum()),
                    "sum_mean": float((w[m] * mu[m]).sum()),
                    "cov90": float(((Fy >= 0.05) & (Fm < 0.95)).sum()),
                    "above_p99": float((Fm >= 0.99).sum()), "pit": fb.tolist()})
    return out


def cmd_board(a) -> int:
    ev = json.loads(Path(a.evalset).read_text())
    sc = ev.get("scorable") or {}
    scorable = set(sc.get("imputation", []) if isinstance(sc, dict) else sc)
    recs = [json.loads(p.read_text()) for p in sorted(Path(a.scores).glob("score_*.json"))]
    arms = sorted({k for r in recs for k in r["arms"]})
    strata = sorted({k for r in recs for k in r["arms"]["base"]["pit"]} - {"__pooled__"})

    def pooled_dev(rs, arm, key):
        cs = [(np.array(r["arms"][arm]["pit"][key][0]), r["arms"][arm]["pit"][key][1])
              for r in rs if key in r["arms"][arm]["pit"]]
        tot = sum(c for _, c in cs)
        return float(np.mean(np.abs(sum(f for f, _ in cs) / tot - PIT_GRID))) if tot else None

    by = {}
    for r in recs:
        by.setdefault(r["assay"], []).append(r)
    use = sorted(a_ for a_ in by if a_ in scorable) if scorable else sorted(by)
    out = {"scorable": use, "n_targets": sum(len(by[x]) for x in use), "arms": {}}
    for arm in arms:
        pa = {}
        for x in use:
            rs = by[x]
            pa[x] = {"pit_deviation_pooled": pooled_dev(rs, arm, "__pooled__"),
                     **{k: float(np.mean([r["arms"][arm][k] for r in rs]))
                        for k in ("crps", "crps_oracle_scaled", "scale_error", "cov50", "cov50_cal",
                                  "cov90", "cov90_cal", "cov98", "cov98_cal", "above_p99",
                                  "above_p99_cal", "nll", "mean_abs_log_ratio_to_base",
                                  "log1p_corr_to_base")},
                     "strata": {s: pooled_dev(rs, arm, s) for s in strata}}
        mac = {k: float(np.mean([pa[x][k] for x in use])) for k in pa[use[0]] if k != "strata"}
        # as the scorer: the worst stratum of each assay, then the mean over assays
        mac["pit_deviation_worst_stratum"] = float(np.mean(
            [max(v for v in pa[x]["strata"].values() if v is not None) for x in use]))
        out["arms"][arm] = {"macro": mac, "per_assay": pa}
    Path(a.out).write_text(json.dumps(out, indent=1))
    for arm in arms:
        m = out["arms"][arm]["macro"]
        print(arm, {k: round(v, 4) for k, v in m.items()})
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    for nm in ("step1", "extract"):
        p = sub.add_parser(nm)
        p.add_argument("--run", required=True)
        p.add_argument("--evalset", required=True)
        p.add_argument("--libs", required=True)
        p.add_argument("--task", type=int, required=True)
        p.add_argument("--n-tasks", type=int, default=1)
        p.add_argument("--out", required=True)
        p.add_argument("--batch", type=int, default=8)
        p.add_argument("--threads", type=int, default=0)
        p.add_argument("--n-regions", type=int, default=32)
        p.add_argument("--train-windows", type=int, default=48)
        p.add_argument("--chroms", default="chr1,chr8,chr21")
        p.add_argument("--store", default="")
        p.add_argument("--limit-tiles", type=int, default=0)
        p.add_argument("--imp-only", action="store_true")
        p.add_argument("--tables", default="")
        p.add_argument("--role", default="")
    p = sub.add_parser("libs")
    p.add_argument("--run", required=True)
    p.add_argument("--evalset", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--tables", default="")
    p.add_argument("--fold", default="")
    p = sub.add_parser("fit")
    p.add_argument("--feat", required=True)
    p.add_argument("--libs", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--heads", default="")
    p.add_argument("--epochs", type=float, default=3.0)
    p.add_argument("--batch", type=int, default=16384)
    p.add_argument("--lr", type=float, default=3e-3)
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--threads", type=int, default=0)
    p.add_argument("--eval-bins", type=int, default=400000)
    p.add_argument("--fit-role", default="train")
    p.add_argument("--held-every", type=int, default=5)
    p = sub.add_parser("score")
    p.add_argument("--feat", required=True)
    p.add_argument("--heads", required=True)
    p.add_argument("--evalset", required=True)
    p.add_argument("--libs", required=True)
    p.add_argument("--task", type=int, required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--arms", default="")
    p.add_argument("--kit", default="")
    p.add_argument("--threads", type=int, default=0)
    p.add_argument("--check-closed-form", action="store_true")
    p.add_argument("--crps-bins", type=int, default=100000)
    p = sub.add_parser("board")
    p.add_argument("--scores", required=True)
    p.add_argument("--evalset", required=True)
    p.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    if a.cmd in ("step1", "extract"):
        first = a.task
        for i in range(first, first + a.n_tasks):
            a.task = i
            {"step1": cmd_step1, "extract": cmd_extract}[a.cmd](a)
        return 0
    return {"libs": cmd_libs, "step1": cmd_step1, "extract": cmd_extract, "fit": cmd_fit, "score": cmd_score,
            "board": cmd_board}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
