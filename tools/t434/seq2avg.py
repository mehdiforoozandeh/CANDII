"""t434 dna-encoder investigation, step 2: can the DNA path learn sequence-to-signal? (exploration only)

    python -m tools.t434.seq2avg --name NAME --out DIR --encoder base|staged|big --width 25 \
        --train-chroms chr1 [--steps 8000] [--rc] [--seed 0] [--avg AVERAGE.h5] [--ridge]

The DNA path of the pilot, ALONE (no count input, no cross-cell average input): the encoder (`dna`),
the DNA tower (`dna_tower`, the U-Net's level stack), the bottleneck transformer, a decoder that
reads the DNA skips, and one linear output per assay. It is trained to predict z = standardized
arcsinh of the cross-cell average track of each assay at 25 bp (mean squared error on valid bins;
AdamW, lr 1e-3, warm-up and cosine decay as tools/minicandi/train.py; 8 windows of 1,024 bins a step).
The modules `dna` and `dna_tower` have the pilot's names and shapes at `--encoder base --width 25`,
so their weights load into a pilot model (config key `dna_init` of tools/minicandi/dna_arms.py).

Encoders:  base    components.DnaTower("own"): Conv1d(4, 32, 15) -> GELU -> AvgPool(25) -> Conv1d(32, w, 1)
           staged  dna_arms.StagedEncoder: convolutions at 1 bp and 5 bp with max pooling 5 x 5
           big     staged with wider stages, plus 6 dilated convolution blocks at 25 bp

Scored on chr21 (never trained): per assay, R2 (1 - SSE / SST about the test mean) and Pearson r of
the prediction with z at 25 bp, at 1 kb (means of 40 bins) and at 10 kb (means of 400 bins); bins
outside mask.h5 are left out and a block needs half of its bins. `--ridge` also fits, on the same
targets and chromosomes: a GC-only regression, and a ridge regression on GC, CpG and 4-mer frequencies
of each block plus the GC and CpG of its +-5 neighbours (the kind of baseline of the third gaze).
"""
from __future__ import annotations

import argparse
import json
import math
import sys
import time
from pathlib import Path

import h5py
import numpy as np
import torch
import torch.nn.functional as F
from torch import nn

ROOT = Path(__file__).resolve().parents[2]
for _p in (ROOT / "tools", ROOT):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

from minicandi.components import ConvBlock, DnaTower, Upsample, sinusoidal_positions  # noqa: E402
from minicandi.rungs import unet as U  # noqa: E402

D = "/project/compbio-lab/mfa76/t434_iter"
GEN = f"{D}/pt_tr/genome"
R, L = 25, 1024


class SeqNet(nn.Module):
    def __init__(self, encoder: str, width: int, n_out: int):
        super().__init__()
        from minicandi.dna_arms import StagedEncoder
        chans = tuple(width * m for m in U.LEVEL_MULT[:U.N_LEVELS + 1])
        if encoder == "base":
            self.dna = DnaTower("own", chans[0])
        elif encoder == "staged":
            self.dna = StagedEncoder(chans[0])
        else:
            self.dna = StagedEncoder(chans[0], c1=64, c2=128, dilated=6)
        self.dna_tower = U._Tower(chans)
        d = chans[-1]
        layer = nn.TransformerEncoderLayer(d, U.N_HEADS, 2 * d, dropout=0.0, activation="gelu",
                                           batch_first=True, norm_first=True)
        self.attn = nn.TransformerEncoder(layer, U.N_ATTN_LAYERS, enable_nested_tensor=False)
        nl = U.N_LEVELS
        self.up = nn.ModuleList(Upsample(chans[i + 1], chans[i]) for i in range(nl))
        self.dec1 = nn.ModuleList(ConvBlock(2 * chans[i], chans[i]) for i in range(nl))
        self.dec2 = nn.ModuleList(ConvBlock(chans[i], chans[i]) for i in range(nl))
        self.head = nn.Conv1d(chans[0], n_out, 1)

    def forward(self, x_dna):
        skips, z = self.dna_tower(self.dna(x_dna).transpose(1, 2))
        s = z.transpose(1, 2)
        z = self.attn(s + sinusoidal_positions(s.shape[1], s.shape[-1], s.device)).transpose(1, 2)
        for i in reversed(range(len(self.up))):
            z = self.dec2[i](self.dec1[i](torch.cat([self.up[i](z), skips[i]], dim=1)))
        return self.head(z).transpose(1, 2)                      # [B, L, A]


def load_data(avg_path, chroms):
    dna, avg, mask = {}, {}, {}
    with h5py.File(f"{GEN}/dna.h5", "r") as g, h5py.File(f"{GEN}/mask.h5", "r") as m, h5py.File(avg_path, "r") as h:
        assays = sorted(k for k in h if all(c in h[k] for c in chroms))
        for c in chroms:
            nb = m[c].shape[0]
            dna[c] = g[c][: nb * R]
            mask[c] = m[c][:].astype(bool)
            avg[c] = np.stack([np.arcsinh(h[k][c][:nb]) for k in assays], axis=1).astype(np.float32)
    return assays, dna, avg, mask


def pooled(a, valid, f):
    """block means over valid bins; a [n, A], valid [n] -> ([m, A], keep [m])"""
    n = len(a) // f * f
    v = valid[:n].reshape(-1, f)
    s = (a[:n] * valid[:n, None]).reshape(-1, f, a.shape[1]).sum(1)
    cnt = v.sum(1)
    return s / np.maximum(cnt, 1)[:, None], cnt >= f / 2


def r2_r(pred, true):
    sse = ((pred - true) ** 2).sum(0); sst = ((true - true.mean(0)) ** 2).sum(0)
    pc, tc = pred - pred.mean(0), true - true.mean(0)
    r = (pc * tc).sum(0) / np.sqrt((pc ** 2).sum(0) * (tc ** 2).sum(0) + 1e-30)
    return 1 - sse / sst, r


def score(pred, true, valid, assays) -> dict:
    out = {}
    for name, f in (("25bp", 1), ("1kb", 40), ("10kb", 400)):
        if f == 1:
            p, t = pred[valid], true[valid]
        else:
            (p, k), (t, _) = pooled(pred, valid, f), pooled(true, valid, f)
            p, t = p[k], t[k]
        r2, r = r2_r(p.astype(np.float64), t.astype(np.float64))
        out[name] = {"r2_median": float(np.median(r2)), "r_median": float(np.median(r)),
                     "r2": dict(zip(assays, map(float, r2))), "r": dict(zip(assays, map(float, r)))}
    return out


def block_features(dna, f_bp=1000):
    """per 1 kb block: GC, CpG per base, CpG observed/expected, N fraction, 256 4-mer frequencies."""
    n = len(dna) // f_bp * f_bp
    x = dna[:n].astype(np.int64)
    isn = x == 4
    gc = np.isin(x, (1, 2)).reshape(-1, f_bp).mean(1)
    cpg = np.concatenate([(x[:-1] == 1) & (x[1:] == 2), [False]]).reshape(-1, f_bp).mean(1)
    c = (x == 1).reshape(-1, f_bp).mean(1); g = (x == 2).reshape(-1, f_bp).mean(1)
    oe = cpg / np.maximum(c * g, 1e-4)
    xc = np.where(isn, 0, x)
    code = xc[:-3] * 64 + xc[1:-2] * 16 + xc[2:-1] * 4 + xc[3:]
    bad = isn[:-3] | isn[1:-2] | isn[2:-1] | isn[3:]
    code = np.concatenate([np.where(bad, 256, code), [256] * 3])
    nblk = n // f_bp
    idx = np.repeat(np.arange(nblk, dtype=np.int64), f_bp) * 257 + code
    km = np.bincount(idx, minlength=nblk * 257).reshape(nblk, 257)[:, :256].astype(np.float32) / f_bp
    base = np.stack([gc, cpg, np.minimum(oe, 3.0), isn.reshape(-1, f_bp).mean(1)], 1)
    ctx = []
    for k in (5,):          # +-5 blocks
        ker = np.ones(2 * k + 1) / (2 * k + 1)
        ctx += [np.convolve(gc, ker, "same"), np.convolve(cpg, ker, "same")]
    return np.concatenate([base, gc[:, None] ** 2, np.stack(ctx, 1), km], 1).astype(np.float64)


def ridge_fit_predict(Xtr, Ytr, Xte, alphas=(1e-2, 1e-1, 1, 10, 100, 1000)):
    mu, sd = Xtr.mean(0), Xtr.std(0) + 1e-9
    Xtr, Xte = (Xtr - mu) / sd, (Xte - mu) / sd
    ym = Ytr.mean(0)
    n = len(Xtr); k = int(0.8 * n)
    best, best_a = None, None
    G = Xtr[:k].T @ Xtr[:k]; b = Xtr[:k].T @ (Ytr[:k] - ym)
    for a in alphas:
        W = np.linalg.solve(G + a * k * np.eye(G.shape[0]) / 100, b)
        e = (((Xtr[k:] @ W + ym) - Ytr[k:]) ** 2).mean()
        if best is None or e < best:
            best, best_a = e, a
    W = np.linalg.solve(Xtr.T @ Xtr + best_a * n * np.eye(Xtr.shape[1]) / 100, Xtr.T @ (Ytr - ym))
    return Xte @ W + ym, best_a


def ridge_baselines(dna, z, mask, train, test, assays) -> dict:
    out = {}
    feats = {c: block_features(dna[c]) for c in train + [test]}
    for name, f in (("1kb", 40), ("10kb", 400)):
        X, Y = {}, {}
        for c in train + [test]:
            y, keep = pooled(z[c], mask[c], f)
            x = feats[c]
            if f == 400:
                m = len(x) // 10 * 10
                x = x[:m].reshape(-1, 10, x.shape[1]).mean(1)
            m = min(len(x), len(y))
            X[c], Y[c] = x[:m][keep[:m]], y[:m][keep[:m]].astype(np.float64)
        Xtr, Ytr = np.concatenate([X[c] for c in train]), np.concatenate([Y[c] for c in train])
        for label, cols in (("gc_only", [0, 4, 5]), ("ridge_kmer", list(range(Xtr.shape[1])))):
            pred, alpha = ridge_fit_predict(Xtr[:, cols], Ytr, X[test][:, cols])
            r2, r = r2_r(pred, Y[test])
            out[f"{label}_{name}"] = {"r2_median": float(np.median(r2)), "r_median": float(np.median(r)), "alpha": alpha,
                                      "n_train": len(Xtr), "n_test": len(pred), "r2": dict(zip(assays, map(float, r2)))}
            print(f"baseline {label} {name}: median R2 {np.median(r2):.4f} median r {np.median(r):.4f} (alpha {alpha})", flush=True)
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--name", required=True); ap.add_argument("--out", required=True)
    ap.add_argument("--encoder", default="base", choices=("base", "staged", "big", "none"))
    ap.add_argument("--width", type=int, default=25)
    ap.add_argument("--train-chroms", default="chr1"); ap.add_argument("--test-chrom", default="chr21")
    ap.add_argument("--avg", default=f"{D}/root_tr/scratch/mforooz/t434/aux/eic_v1_7_acc34of34_nd_average.h5")
    ap.add_argument("--steps", type=int, default=8000); ap.add_argument("--batch", type=int, default=8)
    ap.add_argument("--lr", type=float, default=1e-3); ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--rc", action="store_true"); ap.add_argument("--ridge", action="store_true")
    a = ap.parse_args(argv)
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    train = a.train_chroms.split(","); test = a.test_chrom
    t0 = time.time()
    assays, dna, avg, mask = load_data(a.avg, train + [test])
    cat = np.concatenate([avg[c][mask[c]] for c in train])
    mu, sd = cat.mean(0), cat.std(0) + 1e-6
    z = {c: (avg[c] - mu) / sd for c in avg}
    print(f"loaded {len(assays)} assays, train bins {sum(len(avg[c]) for c in train)}, test bins {len(avg[test])}, {time.time() - t0:.0f} s", flush=True)
    res = {"args": vars(a), "assays": assays}
    if a.ridge:
        res["baselines"] = ridge_baselines(dna, z, mask, train, test, assays)
    if a.encoder != "none":
        dev = "cuda" if torch.cuda.is_available() else "cpu"
        torch.manual_seed(a.seed); rng = np.random.default_rng(a.seed)
        model = SeqNet(a.encoder, a.width, len(assays)).to(dev)
        res["params"] = sum(p.numel() for p in model.parameters())
        res["params_dna_path"] = sum(p.numel() for n, p in model.named_parameters() if n.startswith(("dna.", "dna_tower.")))
        print("parameters", res["params"], "of which encoder and tower", res["params_dna_path"], flush=True)
        opt = torch.optim.AdamW(model.parameters(), lr=a.lr, weight_decay=0.01)
        warm = min(1000, int(0.05 * a.steps))
        sizes = np.array([len(z[c]) - L for c in train], dtype=np.float64)
        comp = torch.tensor([3, 2, 1, 0, 4], dtype=torch.uint8, device=dev)
        t1 = time.time(); model.train(); log = []
        for step in range(a.steps):
            lr = a.lr * (step + 1) / warm if step < warm else a.lr * (0.1 + 0.9 * 0.5 * (1 + math.cos(math.pi * (step - warm) / max(1, a.steps - warm))))
            for g in opt.param_groups:
                g["lr"] = lr
            xs, ys, ms = [], [], []
            while len(xs) < a.batch:
                c = train[rng.choice(len(train), p=sizes / sizes.sum())]
                s = int(rng.integers(0, len(z[c]) - L))
                if mask[c][s:s + L].mean() < 0.5:
                    continue
                xs.append(dna[c][s * R:(s + L) * R]); ys.append(z[c][s:s + L]); ms.append(mask[c][s:s + L])
            x = torch.from_numpy(np.stack(xs)).to(dev); y = torch.from_numpy(np.stack(ys)).to(dev)
            m = torch.from_numpy(np.stack(ms)).to(dev)
            if a.rc and rng.random() < 0.5:
                x = comp[x.flip(1).long()]; y = y.flip(1); m = m.flip(1)
            loss = (((model(x) - y) ** 2) * m[..., None]).sum() / (m.sum() * y.shape[-1])
            opt.zero_grad(); loss.backward()
            torch.nn.utils.clip_grad_norm_(model.parameters(), 1.0); opt.step()
            if step % 500 == 0 or step == a.steps - 1:
                log.append([step, float(loss)]); print(f"step {step} loss {float(loss):.4f} {time.time() - t1:.0f} s", flush=True)
        res["train_seconds"] = time.time() - t1; res["log"] = log
        model.eval(); n = len(z[test]) // L * L; preds = []
        with torch.no_grad():
            for s in range(0, n, L * 16):
                e = min(n, s + L * 16)
                x = torch.from_numpy(dna[test][s * R:e * R].reshape(-1, L * R)).to(dev)
                p = model(x)
                if a.rc:
                    p = 0.5 * (p + model(comp[x.flip(1).long()]).flip(1))
                preds.append(p.reshape(-1, len(assays)).cpu().numpy())
        pred = np.concatenate(preds)
        res["test"] = score(pred, z[test][:n], mask[test][:n], assays)
        # the training chromosome too (first 2,000 windows of chr1), to read the fit against the generalization
        c = train[0]; n2 = min(len(z[c]) // L, 2000) * L; preds = []
        with torch.no_grad():
            for s in range(0, n2, L * 16):
                e = min(n2, s + L * 16)
                preds.append(model(torch.from_numpy(dna[c][s * R:e * R].reshape(-1, L * R)).to(dev)).reshape(-1, len(assays)).cpu().numpy())
        res["train_fit"] = score(np.concatenate(preds), z[c][:n2], mask[c][:n2], assays)
        for k in ("25bp", "1kb", "10kb"):
            print(f"{a.name} test {k}: median R2 {res['test'][k]['r2_median']:.4f} median r {res['test'][k]['r_median']:.4f} | train-chromosome R2 {res['train_fit'][k]['r2_median']:.4f}", flush=True)
        torch.save({"state_dict": model.state_dict(), "args": vars(a), "assays": assays}, out / f"{a.name}.pt")
    (out / f"{a.name}.json").write_text(json.dumps(res, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
