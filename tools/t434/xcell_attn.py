"""t434 cross-cell attention in place of the ridge of neighbor cell types (PI order 2026-12-18).

For a target (cell c, assay a) and a 25 bp bin, the module predicts log1p(counts of a in c at
COMMON_DEPTH reads) from the observed training tracks only:

    values   assay a in EVERY training cell r that has it (c left out): log1p counts at the bin,
             and log1p of the 21-bin mean
    query    the other assays of c at the bin (log1p of the 21-bin mean)
    keys     the same assays of r at the bin
    logit_h(r) = - tau_h[a] * sum_s w_h[a,s] (q_s - k_rs)^2 / sum_s w_h[a,s]     (s: shared assays)
                 + beta_h . [global similarity of c and r, shared-assay count, ontology score,
                             no-shared-assay flag]  (+ e_c . e_r in the learned-identity variant)
    attention = softmax over r, H heads; each head returns the attended raw value, the attended
    smoothed value and the attended signed difference of c and r on the shared assays.
    output   a linear skip plus a small MLP over the head outputs, the reference mean and spread,
             the attention entropy and a linear read of the same-cell assays, with an embedding
             of the target ASSAY (never of the cell, except in the learned-identity variant).

No parameter is indexed by a cell type in the default variants, so a cell type outside the
training set can be served from its own measured assays. The `emb` variant adds a learned
embedding per cell type (eDICE-like) and cannot serve an unseen cell type.

Fit: training tracks only, read through tools.t406.xcell_regress.Store (it refuses any row that
is not `train`). Each training track of an assay with >= 2 training cells is a pseudo-target
(leave one track out); a fixed random share of them is held out and used only for early stopping
and for the choice between variants. No validation or blind track is read by prep, train or
predict. The output is in the ridge's own layout and units (counts at COMMON_DEPTH reads), so
`tools.t434.fusion blend --ridge <out>` and the render and score steps are unchanged.

    xcell_attn.py prep    --tables M --average H5 --chroms chr1,chr8,chr21 --n-sample N --out S.npz
    xcell_attn.py train   --sample S.npz --variant measured|onto|emb [--ontology O] --out DIR
    xcell_attn.py predict --model DIR/model.pt --tables M --average H5 --targets T --chroms C --out OUT
                          -> OUT/parts/<track>.<chrom>.npy, OUT/rows/fail_<track>.txt
    xcell_attn.py merge   --targets T --chroms C --out OUT   -> OUT/pred/full/counts/<track>.h5
    xcell_attn.py score   --npy rendered.npy --track C02M22 --chroms chr1,chr8,chr21 --out F.tsv
                          the frozen scorer's nine measures (score_reference) on those chromosomes
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import os
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
if (ROOT / "tools" / "t406").is_dir() and str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

HEADS = 4
HIDDEN = 64
EMB = 16
HOLDOUT = 0.12
VARIANTS = ("measured", "onto", "emb")
MEASURES = ("mse", "gwcorr", "gwspear", "mseprom", "msegene", "mseenh", "msevar", "mse1obs",
            "mse1imp")


def log(msg):
    print(f"[xcell_attn {time.strftime('%H:%M:%S')}] {msg}", file=sys.stderr, flush=True)


def chrom_list(s: str) -> list[str]:
    if s == "all":
        return [f"chr{i}" for i in range(1, 23)] + ["chrX"]
    return [c for c in s.split(",") if c]


def read_tsv(path) -> list[dict]:
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


# ---------------------------------------------------------------------------- the track table
def track_table(store, assays) -> list[tuple]:
    """[(measurement id, cell, assay)] of every Average member, sorted by assay then cell."""
    out = []
    for a in sorted(assays):
        for c, m in sorted(store.members(a).items()):
            out.append((m, c, a))
    return out


def average_assays(average_h5) -> list[str]:
    import h5py
    with h5py.File(average_h5, "r") as f:
        return sorted(f.keys())


class Table:
    """The cell-by-assay table of training tracks, with integer ids for assays and cells."""

    def __init__(self, cells, assays, track_cell, track_assay):
        self.cells, self.assays = list(cells), list(assays)
        self.ci = {c: i for i, c in enumerate(self.cells)}
        self.ai = {a: i for i, a in enumerate(self.assays)}
        self.track_cell = [str(c) for c in track_cell]
        self.track_assay = [str(a) for a in track_assay]
        self.by = {}                                   # (cell, assay) -> track row
        for t, (c, a) in enumerate(zip(self.track_cell, self.track_assay)):
            self.by[(c, a)] = t
        self.of_cell = {}
        self.of_assay = {}
        for (c, a), t in self.by.items():
            self.of_cell.setdefault(c, {})[a] = t
            self.of_assay.setdefault(a, {})[c] = t


def plan(tb: Table, cell: str, assay: str, refs=None) -> dict | None:
    """Index arrays of one (cell, assay) target. `refs`: the reference cells (default: every
    cell that has the assay, the target cell left out). None when there is no reference."""
    pool = sorted(c for c in tb.of_assay.get(assay, {}) if c != cell)
    refs = pool if refs is None else [c for c in refs if c in pool]
    if not refs:
        return None
    q = sorted((a, t) for a, t in tb.of_cell.get(cell, {}).items() if a != assay)
    q_assay = [a for a, _ in q]
    qpos = {a: i for i, a in enumerate(q_assay)}
    k_track, k_qpos, k_ref, k_assay = [], [], [], []
    n_shared = np.zeros(len(refs), np.float32)
    for j, r in enumerate(refs):
        for a, t in sorted(tb.of_cell[r].items()):
            if a != assay and a in qpos:
                k_track.append(t); k_qpos.append(qpos[a]); k_ref.append(j)
                k_assay.append(tb.ai[a])
                n_shared[j] += 1
    return {"cell": cell, "assay": assay, "a": tb.ai[assay], "refs": refs,
            "q_track": np.array([t for _, t in q], np.int64),
            "q_assay": np.array([tb.ai[a] for a in q_assay], np.int64),
            "v_track": np.array([tb.of_assay[assay][r] for r in refs], np.int64),
            "k_track": np.array(k_track, np.int64), "k_qpos": np.array(k_qpos, np.int64),
            "k_ref": np.array(k_ref, np.int64), "k_assay": np.array(k_assay, np.int64),
            "n_shared": n_shared}


def pair_corr(tb: Table, sm: np.ndarray) -> np.ndarray:
    """P[assay, cell, cell]: Pearson r of the smoothed log1p tracks of one assay in two cells
    over the sampled bins; NaN where either cell lacks the assay."""
    P = np.full((len(tb.assays), len(tb.cells), len(tb.cells)), np.nan, np.float32)
    for a, mem in tb.of_assay.items():
        cs = sorted(mem)
        if len(cs) < 2:
            continue
        x = sm[[mem[c] for c in cs]].astype(np.float64)
        x = x - x.mean(1, keepdims=True)
        n = np.sqrt((x * x).sum(1))
        n[n == 0] = np.nan
        r = (x @ x.T) / np.outer(n, n)
        idx = [tb.ci[c] for c in cs]
        P[tb.ai[a]][np.ix_(idx, idx)] = r
    return P


def global_feats(tb: Table, P, onto: dict, pl: dict) -> np.ndarray:
    """[R, 4]: mean r over the shared assays (the target assay left out), log1p of their count,
    the ontology score, and a flag for no shared assay."""
    c = tb.ci[pl["cell"]]
    keep = np.ones(len(tb.assays), bool)
    keep[pl["a"]] = False
    q = np.zeros(len(tb.assays), bool)
    q[pl["q_assay"]] = True
    keep &= q
    out = np.zeros((len(pl["refs"]), 4), np.float32)
    for j, r in enumerate(pl["refs"]):
        v = P[keep, c, tb.ci[r]]
        v = v[~np.isnan(v)]
        out[j, 0] = v.mean() if v.size else 0.0
        out[j, 1] = math.log1p(pl["n_shared"][j])
        out[j, 2] = onto.get(pl["cell"], {}).get(r, 0.0)
        out[j, 3] = 1.0 if pl["n_shared"][j] == 0 else 0.0
    return out


def read_ontology(path) -> dict:
    out: dict[str, dict[str, float]] = {}
    if not path:
        return out
    for r in read_tsv(path):
        out.setdefault(r["cell"], {})[r["other"]] = float(r["score"])
    return out


# ---------------------------------------------------------------------------- the module
def build_model(n_assay, n_cell, variant, heads=HEADS, hidden=HIDDEN, emb=EMB):
    import torch
    import torch.nn as nn
    import torch.nn.functional as F

    class XAttn(nn.Module):
        def __init__(self):
            super().__init__()
            self.variant, self.H = variant, heads
            self.theta = nn.Parameter(torch.full((heads, n_assay, n_assay), 0.5413))  # softplus = 1
            self.logtau = nn.Parameter(torch.log(torch.tensor([0.5, 1.0, 2.0, 4.0][:heads]))
                                       [:, None].repeat(1, n_assay))
            self.u = nn.Parameter(torch.full((n_assay, n_assay), 0.5413))
            self.beta = nn.Parameter(torch.zeros(heads, 4))
            self.v1 = nn.Parameter(torch.zeros(n_assay, n_assay))
            self.v2 = nn.Parameter(torch.zeros(n_assay, n_assay))
            self.bmiss = nn.Parameter(torch.zeros(n_assay, n_assay))
            self.aemb = nn.Embedding(n_assay, emb)
            self.cemb = nn.Embedding(n_cell, emb) if variant == "emb" else None
            if self.cemb is not None:
                nn.init.normal_(self.cemb.weight, std=0.1)
            self.nf = 3 * heads + 3 + heads + 2
            self.lin = nn.Linear(self.nf, 1)
            self.mlp = nn.Sequential(nn.Linear(self.nf + emb, hidden), nn.GELU(),
                                     nn.Linear(hidden, hidden), nn.GELU(), nn.Linear(hidden, 1))
            with torch.no_grad():
                self.lin.weight.zero_(); self.lin.bias.zero_()
                self.lin.weight[0, 0] = 1.0               # start at head 0's attended raw value
                self.mlp[-1].weight.zero_(); self.mlp[-1].bias.zero_()

        def forward(self, a, q_sm, q_raw, q_assay, k_sm, k_qpos, k_ref, k_assay, v_raw, v_sm, g,
                    c_idx=None, r_idx=None, return_attn=False):
            """q_* [B, Sq]; k_sm [B, Tk]; v_* [B, R]; g [R, 4]. Returns [B]."""
            B, R = v_raw.shape
            H = self.H
            gg = g.clone()
            if self.variant == "measured":
                gg[:, 2] = 0.0
            logit = (gg @ self.beta.T).T[None]                         # [1, H, R]
            if self.cemb is not None:
                logit = logit + (self.cemb(r_idx) @ self.cemb(c_idx))[None, None, :]
            delta = torch.zeros(B, R, dtype=v_raw.dtype)
            if k_sm.shape[1]:
                inc = F.one_hot(k_ref, R).to(v_raw.dtype)              # [Tk, R]
                diff = q_sm[:, k_qpos] - k_sm                          # [B, Tk]
                w = F.softplus(self.theta[:, a, k_assay])              # [H, Tk]
                den = (w @ inc).clamp_min(1e-6)                        # [H, R]
                d2 = diff * diff
                dist = torch.stack([(d2 * w[h]) @ inc for h in range(H)], 1) / den[None]
                logit = logit - torch.exp(self.logtau[:, a])[None, :, None] * dist
                wu = F.softplus(self.u[a, k_assay])
                delta = ((diff * wu) @ inc) / (wu @ inc).clamp_min(1e-6)[None]
            attn = torch.softmax(logit.expand(B, H, R), -1)            # [B, H, R]
            vals = torch.stack([v_raw, v_sm, delta], -1)               # [B, R, 3]
            att = torch.einsum("bhr,brk->bhk", attn, vals)             # [B, H, 3]
            ent = -(attn * torch.log(attn.clamp_min(1e-12))).sum(-1)   # [B, H]
            sd = v_sm.std(1, keepdim=True) if R > 1 else torch.zeros(B, 1, dtype=v_raw.dtype)
            miss = torch.ones(self.bmiss.shape[1], dtype=v_raw.dtype)
            miss[q_assay] = 0.0
            same = (q_sm @ self.v1[a, q_assay] + q_raw @ self.v2[a, q_assay]
                    + (self.bmiss[a] * miss).sum())[:, None]
            # head order h0(raw, sm, delta), h1(...): feature 0 is head 0's attended raw value
            feats = torch.cat([att.reshape(B, 3 * H), v_raw.mean(1, keepdim=True),
                               v_sm.mean(1, keepdim=True), sd, ent, same,
                               torch.full((B, 1), math.log(R), dtype=v_raw.dtype)], 1)
            e = self.aemb(torch.as_tensor(a)).expand(B, -1)
            out = (self.lin(feats) + self.mlp(torch.cat([feats, e], 1)))[:, 0]
            return (out, attn) if return_attn else out

    return XAttn()


def tensors(tb: Table, pl: dict, g: np.ndarray, raw, sm, bins=None) -> dict:
    """Model inputs of one plan. raw, sm: [tracks, bins] arrays (numpy); bins: column ids."""
    import torch

    def take(M, rows):
        if isinstance(bins, slice):
            x = M[rows, bins]
        else:
            x = M[rows] if bins is None else M[np.ix_(rows, bins)]
        return torch.from_numpy(np.ascontiguousarray(x.T.astype(np.float32)))
    return dict(a=pl["a"], q_sm=take(sm, pl["q_track"]), q_raw=take(raw, pl["q_track"]),
                q_assay=torch.from_numpy(pl["q_assay"]), k_sm=take(sm, pl["k_track"]),
                k_qpos=torch.from_numpy(pl["k_qpos"]), k_ref=torch.from_numpy(pl["k_ref"]),
                k_assay=torch.from_numpy(pl["k_assay"]), v_raw=take(raw, pl["v_track"]),
                v_sm=take(sm, pl["v_track"]), g=torch.from_numpy(g),
                c_idx=torch.tensor(tb.ci.get(pl["cell"], 0)),
                r_idx=torch.tensor([tb.ci[r] for r in pl["refs"]]))


# ---------------------------------------------------------------------------- prep
def cmd_prep(a) -> int:
    from tools.t406 import xcell_regress as XR
    chroms = chrom_list(a.chroms)
    store = XR.Store(a.tables, a.average, chroms)
    tracks = track_table(store, average_assays(a.average))
    bins = XR.sample_bins({c: store.length(c) for c in chroms}, a.n_sample, a.seed)
    n = sum(len(v) for v in bins.values())
    raw = np.zeros((len(tracks), n), np.float32)
    sm = np.zeros((len(tracks), n), np.float32)
    log(f"{len(tracks)} training tracks, {n} bins of {chroms}")
    for i, (m, c, s) in enumerate(tracks):
        o = 0
        for ch in chroms:
            x = store.counts(m, ch)
            ids = bins[ch]
            raw[i, o:o + len(ids)] = np.log1p(x[ids])
            sm[i, o:o + len(ids)] = np.log1p(XR.window_mean(x)[ids])
            o += len(ids)
            store.clear()
        if i % 25 == 0:
            log(f"track {i} {m} ({c}, {s})")
    out = Path(a.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = out.with_name(out.name + ".tmp.npz")
    np.savez(tmp, raw=raw, sm=sm, mids=np.array([t[0] for t in tracks]),
             cells=np.array([t[1] for t in tracks]), assays=np.array([t[2] for t in tracks]),
             chroms=np.array(chroms))
    os.replace(tmp, out)
    log(f"wrote {out}")
    return 0


# ---------------------------------------------------------------------------- train
def pearson(x, y) -> float:
    x = np.asarray(x, np.float64) - np.mean(x)
    y = np.asarray(y, np.float64) - np.mean(y)
    d = math.sqrt(float(x @ x) * float(y @ y))
    return float(x @ y / d) if d > 0 else float("nan")


def split_tracks(tb: Table, seed: int, holdout=HOLDOUT):
    """(fit rows, held-out rows) among the tracks whose assay has >= 2 training cells."""
    elig = [t for t, a in enumerate(tb.track_assay) if len(tb.of_assay[a]) >= 2]
    rng = np.random.default_rng(seed)
    perm = rng.permutation(len(elig))
    k = max(1, int(round(holdout * len(elig))))
    held = sorted(elig[i] for i in perm[:k])
    fit = sorted(elig[i] for i in perm[k:])
    return fit, held


def train(raw, sm, tb: Table, onto: dict, variant: str, steps=6000, per_step=4, batch=4096,
          lr=2e-3, seed=0, eval_every=500, eval_bins=20000, logf=log):
    """Returns (model, P, history rows, per-held-out-track rows)."""
    import torch
    torch.manual_seed(seed)
    rng = np.random.default_rng(seed)
    P = pair_corr(tb, sm)
    fit, held = split_tracks(tb, seed)
    model = build_model(len(tb.assays), len(tb.cells), variant)
    opt = torch.optim.AdamW(model.parameters(), lr=lr, weight_decay=1e-4)
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, steps, eta_min=lr / 20)
    N = raw.shape[1]
    ebins = np.sort(rng.choice(N, min(eval_bins, N), replace=False))
    plans = {}

    def get(t):
        if t not in plans:
            pl = plan(tb, tb.track_cell[t], tb.track_assay[t])
            plans[t] = (pl, global_feats(tb, P, onto, pl))
        return plans[t]

    def evaluate():
        model.eval()
        rows = []
        with torch.no_grad():
            for t in held:
                pl, g = get(t)
                y = raw[t, ebins].astype(np.float64)
                yh = model(**tensors(tb, pl, g, raw, sm, ebins)).numpy().astype(np.float64)
                base = raw[np.ix_(pl["v_track"], ebins)].mean(0)
                rows.append({"cell": pl["cell"], "assay": pl["assay"], "n_refs": len(pl["refs"]),
                             "mse": float(np.mean((y - yh) ** 2)), "r": pearson(y, yh),
                             "mse_ref_mean": float(np.mean((y - base) ** 2)),
                             "r_ref_mean": pearson(y, base)})
        model.train()
        return rows

    hist, best, best_state, best_rows = [], math.inf, None, None
    t0 = time.time()
    run = 0.0
    for step in range(1, steps + 1):
        opt.zero_grad()
        loss = 0.0
        for t in rng.choice(fit, per_step):
            pl, g = get(int(t))
            R = len(pl["refs"])
            if R > 1 and rng.random() < 0.5:               # reference dropout
                keep = sorted(rng.choice(R, int(rng.integers(1, R + 1)), replace=False))
                pl = plan(tb, pl["cell"], pl["assay"], [pl["refs"][j] for j in keep])
                g = global_feats(tb, P, onto, pl)
            b = rng.choice(N, min(batch, N), replace=False)
            yh = model(**tensors(tb, pl, g, raw, sm, b))
            y = torch.from_numpy(raw[int(t), b].astype(np.float32))
            loss = loss + torch.mean((yh - y) ** 2) / per_step
        loss.backward()
        torch.nn.utils.clip_grad_norm_(model.parameters(), 5.0)
        opt.step()
        sched.step()
        run = 0.98 * run + 0.02 * float(loss) if step > 1 else float(loss)
        if step % eval_every == 0 or step == steps:
            rows = evaluate()
            m = float(np.mean([r["mse"] for r in rows]))
            mb = float(np.mean([r["mse_ref_mean"] for r in rows]))
            hist.append({"step": step, "train_loss": run, "held_mse": m, "held_mse_ref_mean": mb,
                         "held_r": float(np.nanmean([r["r"] for r in rows])),
                         "held_r_ref_mean": float(np.nanmean([r["r_ref_mean"] for r in rows])),
                         "seconds": round(time.time() - t0, 1)})
            logf(f"{variant} step {step}: train {run:.4f} held-out mse {m:.4f} "
                 f"(reference mean {mb:.4f}) r {hist[-1]['held_r']:.4f}")
            if m < best:
                best, best_rows = m, rows
                best_state = {k: v.clone() for k, v in model.state_dict().items()}
    model.load_state_dict(best_state)
    model.eval()
    return model, P, hist, best_rows


def load_sample(path):
    z = np.load(path, allow_pickle=False)
    cells = [str(x) for x in z["cells"]]
    assays = [str(x) for x in z["assays"]]
    tb = Table(sorted(set(cells)), sorted(set(assays)), cells, assays)
    return z["raw"], z["sm"], tb, [str(x) for x in z["mids"]]


def write_tsv(path, rows):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    cols = list(rows[0])
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def cmd_train(a) -> int:
    import torch
    torch.set_num_threads(int(os.environ.get("SLURM_CPUS_PER_TASK", "4")))
    raw, sm, tb, mids = load_sample(a.sample)
    onto = read_ontology(a.ontology) if a.variant != "measured" else {}
    model, P, hist, rows = train(raw, sm, tb, onto, a.variant, steps=a.steps, seed=a.seed)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    torch.save({"state": model.state_dict(), "variant": a.variant, "cells": tb.cells,
                "assays": tb.assays, "track_cell": tb.track_cell, "track_assay": tb.track_assay,
                "mids": mids, "P": P, "onto": onto}, out / "model.pt")
    write_tsv(out / "history.tsv", hist)
    write_tsv(out / "heldout.tsv", rows)
    n_par = sum(p.numel() for p in model.parameters())
    best = min(hist, key=lambda h: h["held_mse"])
    (out / "train.json").write_text(json.dumps(
        {"variant": a.variant, "parameters": n_par, "tracks": len(mids), "cells": len(tb.cells),
         "assays": len(tb.assays), "bins": int(raw.shape[1]), "steps": a.steps, "seed": a.seed,
         "held_out_tracks": len(rows), "best": best}, indent=1) + "\n")
    log(f"{a.variant}: {n_par} parameters; best held-out mse {best['held_mse']:.4f} "
        f"(reference mean {best['held_mse_ref_mean']:.4f}) at step {best['step']}")
    return 0


# ---------------------------------------------------------------------------- predict
def load_model(path):
    import torch
    ck = torch.load(path, map_location="cpu", weights_only=False)
    tb = Table(ck["cells"], ck["assays"], ck["track_cell"], ck["track_assay"])
    model = build_model(len(tb.assays), len(tb.cells), ck["variant"])
    model.load_state_dict(ck["state"])
    model.eval()
    return model, tb, ck


def predict_chrom(model, tb, ck, raw, sm, targets, chunk=100_000):
    """{track: mu float32 [L]} (counts at COMMON_DEPTH) or a str reason when it cannot be made.
    raw, sm: [tracks, L] log1p arrays (any float dtype) in the checkpoint's track order."""
    import torch
    L = raw.shape[1]
    out = {}
    for t in targets:
        if t["assay"] not in tb.ai:
            out[t["track"]] = f"no training cell has {t['assay']}"
            continue
        if ck["variant"] == "emb" and t["cell"] not in tb.ci:
            out[t["track"]] = f"cell {t['cell']} has no learned embedding"
            continue
        pl = plan(tb, t["cell"], t["assay"])
        if pl is None:
            out[t["track"]] = f"no training cell has {t['assay']}"
            continue
        if t["cell"] not in tb.ci:                         # an unseen cell: no row in P
            g = np.zeros((len(pl["refs"]), 4), np.float32)   # global similarity left at 0
            g[:, 1] = np.log1p(pl["n_shared"])
            g[:, 3] = pl["n_shared"] == 0
        else:
            g = global_feats(tb, ck["P"], ck["onto"], pl)
        mu = np.zeros(L, np.float32)
        with torch.no_grad():
            for s in range(0, L, chunk):
                b = slice(s, min(L, s + chunk))
                yh = model(**tensors(tb, pl, g, raw, sm, b)).numpy()
                mu[b] = np.maximum(np.expm1(yh), 0.0)
        out[t["track"]] = mu
    return out


def load_chrom(store, mids, chrom, dtype=np.float16):
    """(raw, sm) [tracks, L] log1p counts and log1p 21-bin mean, at COMMON_DEPTH."""
    from tools.t406 import xcell_regress as XR
    L = store.length(chrom)
    raw = np.zeros((len(mids), L), dtype)
    sm = np.zeros((len(mids), L), dtype)
    for i, m in enumerate(mids):
        x = store.counts(m, chrom)
        raw[i] = np.log1p(x)
        sm[i] = np.log1p(XR.window_mean(x))
        store.clear()
    return raw, sm


def cmd_predict(a) -> int:
    import torch
    from tools.t406 import xcell_regress as XR
    torch.set_num_threads(int(os.environ.get("SLURM_CPUS_PER_TASK", "4")))
    model, tb, ck = load_model(a.model)
    chroms = chrom_list(a.chroms)
    if a.task_id is not None:
        if a.task_id >= len(chroms):
            return 0
        chroms = [chroms[a.task_id]]
    store = XR.Store(a.tables, a.average, chroms)
    targets = read_tsv(a.targets)
    for t in targets:
        if store.is_train(t["measurement_id"]):
            raise SystemExit(f"{t['track']}: target {t['measurement_id']} is a training row")
    out = Path(a.out)
    (out / "parts").mkdir(parents=True, exist_ok=True)
    (out / "rows").mkdir(parents=True, exist_ok=True)
    for ch in chroms:
        todo = [t for t in targets if not (out / "parts" / f"{t['track']}.{ch}.npy").is_file()
                and not (out / "rows" / f"fail_{t['track']}.txt").is_file()]
        if not todo:
            log(f"skip {ch}: done")
            continue
        t0 = time.time()
        raw, sm = load_chrom(store, ck["mids"], ch)
        log(f"{ch}: loaded {raw.shape} in {time.time() - t0:.0f} s")
        for t in todo:                                     # one at a time: bounded memory
            r = predict_chrom(model, tb, ck, raw, sm, [t])[t["track"]]
            if isinstance(r, str):
                (out / "rows" / f"fail_{t['track']}.txt").write_text(f"{t['track']}: {r}\n")
                log(f"{t['track']}: {r}; no fusion")
                continue
            p = out / "parts" / f"{t['track']}.{ch}.npy"
            tmp = p.with_name(p.name + ".tmp.npy")
            np.save(tmp, r)
            os.replace(tmp, p)
        log(f"{ch}: {len(todo)} targets in {time.time() - t0:.0f} s")
        del raw, sm
    for t in targets:                                      # the audit XR's own predict runs
        if t["measurement_id"] in store.reads:
            raise SystemExit(f"{t['track']}: the target track was read")
    return 0


def cmd_merge(a) -> int:
    import h5py
    out = Path(a.out)
    chroms = chrom_list(a.chroms)
    n = 0
    for t in read_tsv(a.targets):
        tr = t["track"]
        if (out / "rows" / f"fail_{tr}.txt").is_file():
            continue
        parts = [out / "parts" / f"{tr}.{c}.npy" for c in chroms]
        miss = [str(p) for p in parts if not p.is_file()]
        if miss:
            raise SystemExit(f"{tr}: missing {miss[:3]}")
        dst = out / "pred" / "full" / "counts" / f"{tr}.h5"
        dst.parent.mkdir(parents=True, exist_ok=True)
        tmp = dst.with_name(dst.name + ".tmp")
        with h5py.File(tmp, "w") as f:
            g = f.create_group("mu")
            for c, p in zip(chroms, parts):
                g.create_dataset(c, data=np.load(p))
        os.replace(tmp, dst)
        n += 1
    log(f"merged {n} targets -> {out}/pred/full/counts")
    return 0


# ---------------------------------------------------------------------------- score
def cmd_score(a) -> int:
    """The frozen scorer's measures of one rendered track on the given chromosomes: one row for
    the chromosomes pooled and one per chromosome. Truth: the validation board's own cache."""
    from tools.t406 import common as C
    from tools.t406 import conversion as CV
    SE = CV.frozen()[0]
    _, E = C._frozen()
    chroms = sorted(chrom_list(a.chroms))
    cache = SE.BOARDS["validation"]["cache"]
    adir = E.asset_dir()
    ann = E.load_annotations(adir)
    bl = E.load_blacklist_bins(adir)
    truth = {c: np.load(Path(cache) / "truth" / a.track / f"{c}.npy") for c in chroms}
    pred = E.load_prediction(a.npy, chroms, bl)
    P, T = E.align(pred, truth, chroms)
    sets = [("pooled", chroms)] + ([(c, [c]) for c in chroms] if len(chroms) <= 3 else [])
    rows = []
    for name, cs in sets:
        r = E.score_reference(T, P, cs, *ann, None)
        yt = np.concatenate([T[c] for c in cs]).astype(np.float64)
        rows.append({"track": a.track, "arm": a.arm, "chrom_set": name,
                     **{m: repr(float(r[m])) for m in MEASURES}, "var_truth": repr(float(yt.var())),
                     "n_bins": int(yt.shape[0])})
    write_tsv(a.out, rows)
    log(f"{a.track} {a.arm}: wrote {a.out}")
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="xcell_attn", description=__doc__.split("\n")[0])
    sp = ap.add_subparsers(dest="cmd", required=True)
    p = sp.add_parser("prep")
    p.add_argument("--tables", required=True)
    p.add_argument("--average", required=True)
    p.add_argument("--chroms", default="chr1,chr8,chr21")
    p.add_argument("--n-sample", type=int, default=300_000)
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--out", required=True)
    p.set_defaults(fn=cmd_prep)
    p = sp.add_parser("train")
    p.add_argument("--sample", required=True)
    p.add_argument("--variant", choices=VARIANTS, required=True)
    p.add_argument("--ontology", default="")
    p.add_argument("--steps", type=int, default=6000)
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--out", required=True)
    p.set_defaults(fn=cmd_train)
    p = sp.add_parser("predict")
    p.add_argument("--model", required=True)
    p.add_argument("--tables", required=True)
    p.add_argument("--average", required=True)
    p.add_argument("--targets", required=True)
    p.add_argument("--chroms", required=True)
    p.add_argument("--task-id", type=int)
    p.add_argument("--out", required=True)
    p.set_defaults(fn=cmd_predict)
    p = sp.add_parser("merge")
    p.add_argument("--targets", required=True)
    p.add_argument("--chroms", required=True)
    p.add_argument("--out", required=True)
    p.set_defaults(fn=cmd_merge)
    p = sp.add_parser("score")
    p.add_argument("--npy", required=True)
    p.add_argument("--track", required=True)
    p.add_argument("--arm", default="")
    p.add_argument("--chroms", default="chr1,chr8,chr21")
    p.add_argument("--out", required=True)
    p.set_defaults(fn=cmd_score)
    a = ap.parse_args(argv)
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
