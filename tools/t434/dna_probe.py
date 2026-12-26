"""t434 dna-encoder investigation, step 1b/1c: what a pilot run does with its DNA input (exploration only).

    python -m tools.t434.dna_probe --run RUN --out OUT.json [--windows 96] [--chrom chr21]

For every validation leave-one-assay-out target, the seeded windows of tools/t434/gaze3_arms_score.py
are predicted under three input conditions (full, thin3, none; the rules of that script) and, in each,
with the DNA input perturbed at inference:
  ref       the DNA of the window (first batch of the first target is compared with dna.h5 at
            start_bin * 25: the wiring check 1a-i)
  n         every base N (the encoder reads zeros)
  shift1    the DNA rolled by 1 bin (25 bp) inside the window; shift4 by 4 bins; shift40 by 40 bins
  bp12      the DNA rolled by 12 bases (half a bin)
  other     the DNA of another window of the batch (windows rolled by one)
  shuffle   the 25 bp blocks of the window in a random order (fixed seed)
  rc        the reverse complement of each 25 bp block, in place (bin composition and position kept)
Per (target, condition, perturbation): NB negative log-likelihood; Pearson correlation of mu with the
observed counts at 25 bp and at 1 kb (block means of 40 bins); and against `ref`: the mean absolute
change of ln mu over all bins, over the target's top-1% observed bins ("peaks") and over the rest.
For ref and n also the GC-class sums of the gaze's tilt statistic (1 kb GC below 0.40 / above 0.52).
"""
from __future__ import annotations

import argparse
import json
import sys
import tempfile
import time
from pathlib import Path

import h5py
import numpy as np
import torch

ROOT = Path(__file__).resolve().parents[2]
for _p in (ROOT / "tools", ROOT):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

from minicandi import contract as C  # noqa: E402
from minicandi import iterative as IT  # noqa: E402
from minicandi.dataset import tables_sha256  # noqa: E402
from minicandi.predict import Predictor, tiles  # noqa: E402
from t434.gaze3_arms_score import thin3  # noqa: E402
from t434.iter_pilot import load, nb_nll  # noqa: E402

D = "/project/compbio-lab/mfa76/t434_iter"
CONDS = ("full", "thin3", "none")
PERTS = ("ref", "n", "shift1", "shift4", "shift40", "bp12", "other", "shuffle", "rc")
R = C.RES


def perturb(x: torch.Tensor, kind: str) -> torch.Tensor:
    """x uint8 [B, L*25] codes (0-3 ACGT, 4 N)."""
    if kind == "ref":
        return x
    if kind == "n":
        return torch.full_like(x, 4)
    if kind.startswith("shift"):
        return torch.roll(x, int(kind[5:]) * R, dims=1)
    if kind == "bp12":
        return torch.roll(x, 12, dims=1)
    if kind == "other":
        return torch.roll(x, 1, dims=0)
    B, n = x.shape
    blocks = x.reshape(B, n // R, R)
    if kind == "shuffle":
        perm = torch.randperm(n // R, generator=torch.Generator().manual_seed(0)).to(x.device)
        return blocks[:, perm].reshape(B, n)
    if kind == "rc":
        comp = torch.tensor([3, 2, 1, 0, 4], dtype=x.dtype, device=x.device)
        return comp[blocks.flip(-1).long()].reshape(B, n)
    raise ValueError(kind)


def corr(a, b):
    a, b = a - a.mean(), b - b.mean()
    d = np.sqrt((a * a).sum() * (b * b).sum())
    return float((a * b).sum() / d) if d > 0 else float("nan")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True); ap.add_argument("--out", required=True)
    ap.add_argument("--tables", default=f"{D}/pt_tr/tables/eic")
    ap.add_argument("--evalset", default=f"{D}/root/scratch/mforooz/t434_rebuild_v2/eval/eic_v1_7_acc34of34/evalset.json")
    ap.add_argument("--chrom", default="chr21"); ap.add_argument("--windows", type=int, default=96)
    ap.add_argument("--batch", type=int, default=16)
    a = ap.parse_args(argv)
    device = "cuda" if torch.cuda.is_available() else "cpu"
    ev = json.loads(Path(a.evalset).read_text()); ev["tables_sha256"] = tables_sha256(a.tables)
    tmp = Path(tempfile.mkdtemp()); evp = tmp / "evalset.json"; evp.write_text(json.dumps(ev))
    typical = IT.typical_cout(a.tables); spec = IT.parse_spec("k=1")
    model, cfg = load(a.run, "", device)
    p = Predictor(a.run, a.tables, evp, split="val", out=tmp / "o", model=model, config=cfg,
                  device=device, log=lambda *m: None)
    L, c = p.L, a.chrom
    rng = np.random.default_rng(20261222)
    starts = [w for w, _, _ in tiles(p.ds.n_bins[c], L, L)]
    wins = sorted(int(w) for w in rng.choice(starts, size=min(a.windows, len(starts)), replace=False))
    with h5py.File(Path(a.tables).parents[1] / "genome" / "dna.h5", "r") as g:
        chrom_dna = g[c][:]
    # GC class of each bin from its 1 kb block (the gaze's classes)
    nb = len(chrom_dna) // R
    gc_bin = np.isin(chrom_dna[: nb * R], (1, 2)).reshape(nb, R).mean(1)
    blk = gc_bin[: nb // 40 * 40].reshape(-1, 40).mean(1).repeat(40)
    gcc = np.full(nb, 1); gcc[: len(blk)][blk < 0.40] = 0; gcc[: len(blk)][blk > 0.52] = 2
    pos = np.array(wins)[:, None] + np.arange(L)[None]
    cls = np.where(pos < nb, gcc[np.minimum(pos, nb - 1)], 3)
    rows, t0, out, wiring = [], time.time(), Path(a.out), None
    run = IT.FillIterator(model, spec, typical).to(device)
    for ji, job in enumerate(p.jobs):
        row = p.ds.rows[job["target"]]; t = C.TRACK_INDEX[row["assay"]]
        y = np.stack([p.ds.read(job["target"], c, w, L) for w in wins]).astype(np.float64)
        peak = y >= max(np.quantile(y, 0.99), 1.0)
        y1k = y[:, : L // 40 * 40].reshape(len(wins), -1, 40).mean(2)
        sets = {"full": list(job["inputs"]), "thin3": thin3(job["target"], list(job["inputs"])), "none": []}
        for cond in CONDS:
            res = {k: ([], []) for k in PERTS}
            for b0 in range(0, len(wins), a.batch):
                ww = wins[b0:b0 + a.batch]
                with p._hidden_target(job):
                    batch = C.collate([p.ds.window(c, w, sets[cond], [job["target"]]) for w in ww])
                if wiring is None:      # 1a-i: the model's DNA window against dna.h5 at start_bin * 25
                    xd = batch["x_dna"].numpy()
                    mism = sum(int((xd[i] != chrom_dna[w * R:(w + L) * R]).sum()) for i, w in enumerate(ww))
                    wiring = {"windows": len(ww), "bases": int(xd.size), "mismatches": mism}
                    print("wiring", wiring, flush=True)
                b = {k: (v.to(device) if torch.is_tensor(v) else v) for k, v in batch.items()}
                x0 = b["x_dna"]
                for k in PERTS:
                    b["x_dna"] = perturb(x0, k)
                    with torch.no_grad():
                        o = run(b)
                    res[k][0].append(o["n"][:, :, t].double().cpu().numpy())
                    res[k][1].append(o["mu"][:, :, t].double().cpu().numpy())
            ref_ln = None
            for k in PERTS:
                n, mu = np.concatenate(res[k][0]), np.concatenate(res[k][1])
                ln = np.log(np.maximum(mu, 1e-8))
                if k == "ref":
                    ref_ln = ln
                mu1k = mu[:, : L // 40 * 40].reshape(len(wins), -1, 40).mean(2)
                d = np.abs(ln - ref_ln)
                r = {"cond": cond, "pert": k, "track": job["track"], "assay": row["assay"], "lab": row["lab"],
                     "n_inputs": len(sets[cond]), "nll": nb_nll(n.ravel(), mu.ravel(), y.ravel()),
                     "corr25": corr(mu.ravel(), y.ravel()), "corr1k": corr(mu1k.ravel(), y1k.ravel()),
                     "mse_asinh": float(((np.arcsinh(mu) - np.arcsinh(y)) ** 2).mean()),
                     "mse_asinh_peak": float(((np.arcsinh(mu) - np.arcsinh(y)) ** 2)[peak].mean()),
                     "move_all": float(d.mean()), "move_peak": float(d[peak].mean()), "move_bg": float(d[~peak].mean())}
                if k in ("ref", "n"):
                    r["gc"] = [[int((cls == q).sum()), float(y[cls == q].sum()), float(mu[cls == q].sum())] for q in range(3)]
                rows.append(r)
        print(f"{job['track']} {ji + 1}/{len(p.jobs)} {time.time() - t0:.0f} s", flush=True)
        tmpf = out.with_suffix(".tmp")
        tmpf.write_text(json.dumps({"args": vars(a), "run": a.run, "wiring": wiring, "rows": rows}, indent=1)); tmpf.replace(out)
    for cond in CONDS:
        ref = {r["track"]: r for r in rows if r["cond"] == cond and r["pert"] == "ref"}
        for k in PERTS[1:]:
            dd = np.array([r["nll"] - ref[r["track"]]["nll"] for r in rows if r["cond"] == cond and r["pert"] == k])
            print(f"{cond} {k}: nll {dd.mean():+.4f} (se {dd.std(ddof=1) / np.sqrt(len(dd)):.4f})", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
