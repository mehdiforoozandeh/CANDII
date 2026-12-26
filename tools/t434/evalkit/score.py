"""t434 evalkit: score one pilot run on the 45 EIC validation targets (fixed regions of chr21).

    python score.py --run RUN --out OUT.json [--name NAME] [--adapter module:function]
        [--conds full,thin3] [--whole-chrom] [--mode plug_in|expectation] [--batch 32]
        [--targets-step 1] [--no-crps]

Run it through score.sh, which sets the code tree. Per (condition, target):
  signal space  the predicted mean count -> the repo's count-to-signal route
                (onion_eval.signal_from_counts.signal_from_nb, pileup box_d, mode plug_in, the
                observed control of the target) -> -log10 p, scored against the organizers'
                validation bigWig binned to 25 bp: mse gwcorr gwspear mseprom msegene mseenh
                mse1obs mse1imp (and nmse = mse / var(truth), not ranked).
  count space   nll (NB negative log-likelihood per bin), crps, crps_oracle_scaled, scale_error
                (candi.bench.distributional.oracle_scale), against the target's observed counts.
Conditions: full (the inputs of the evaluation set) and thin3 (at most 3 of them, ek_lib.thin3).
The target's own track reads as zeros while windows are built (Predictor._hidden_target).
Rerun-safe: OUT.json is rewritten after every target and a rerun skips the finished ones.
"""
from __future__ import annotations

import argparse
import importlib
import json
import re
import sys
import tempfile
import time
from pathlib import Path

import numpy as np
import torch

sys.path.insert(0, str(Path(__file__).resolve().parent))
import ek_lib as K  # noqa: E402

from minicandi import contract as C  # noqa: E402
from minicandi.dataset import tables_sha256  # noqa: E402
from minicandi.predict import Predictor  # noqa: E402
from onion_eval import signal_from_counts as SIG  # noqa: E402


def remap_cfg(cfg: dict) -> dict:
    """Every path under some .../scratch/mforooz/ is read from the dataset mirror on Solar."""
    out = {k: (re.sub(r"^.*?/scratch/mforooz/", K.MIRROR + "/", v) if isinstance(v, str) else v)
           for k, v in cfg.items()}
    out["genome_dir"] = K.GENOME                       # the dataset's own genome (dna.h5, mask.h5)
    return out


def load_default(run, device):
    """The pilot's own checkpoint format: ckpt.pt with `config` and `state_dict`."""
    from minicandi.registry import build_model
    ck = torch.load(Path(run) / "ckpt.pt", map_location="cpu", weights_only=False)
    cfg = remap_cfg(dict(ck["config"]))
    with torch.random.fork_rng(devices=[]):
        model = build_model(cfg)
    model.load_state_dict(ck["state_dict"])
    model = model.to(device).eval()
    return (lambda batch: model(batch)), cfg


def sample_crps(x: np.ndarray, y: np.ndarray) -> np.ndarray:
    """Per-bin CRPS of an empirical distribution: x [S, N] samples, y [N]."""
    S = x.shape[0]
    xs = np.sort(x, axis=0)
    w = (2 * np.arange(S) - S + 1)[:, None]
    return np.abs(xs - y[None]).mean(0) - (w * xs).sum(0) / (S * S)


def count_metrics(mu, n, samples, y, crps: bool) -> dict:
    out = {m: None for m in K.COUNT_METRICS}
    y = y.astype(np.float64)
    if n is not None:
        nc, mc = np.clip(n, 1e-3, 1e4), np.clip(mu, 1e-4, 1e6)
        out["nll"] = float(C.nb_nll(torch.as_tensor(nc), torch.as_tensor(mc), torch.as_tensor(y)))
        if crps:
            from candi.bench import distributional as D
            o = D.oracle_scale(mc, nc, y)
            out["crps"] = D.nb_crps_mean(nc, mc, y)
            out["crps_oracle_scaled"] = o["crps_oracle_scaled"]
            out["c_star"] = o["c_star"]
    elif samples is not None and crps:
        out["crps"] = float(sample_crps(samples, y).mean())
        sel = (np.arange(len(y)) if len(y) <= 20000
               else np.random.default_rng(0).choice(len(y), 20000, replace=False))
        fit = lambda c: float(sample_crps(samples[:, sel] * 2.0 ** c, y[sel]).mean())  # noqa: E731
        c = float(min(np.arange(-6.0, 6.001, 0.25), key=fit))
        c = float(min(np.arange(c - 0.25, c + 0.2501, 0.01), key=fit))
        out["crps_oracle_scaled"] = float(sample_crps(samples * 2.0 ** c, y).mean())
        out["c_star"] = c
    if out["crps"] is not None:
        out["scale_error"] = out["crps"] - out["crps_oracle_scaled"]
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--name", default="")
    ap.add_argument("--adapter", default="", help="module:function(run, device) -> (predict, config)")
    ap.add_argument("--conds", default=",".join(K.CONDS))
    ap.add_argument("--whole-chrom", action="store_true")
    ap.add_argument("--mode", default="plug_in", choices=SIG.SIGNAL_MODES)
    ap.add_argument("--batch", type=int, default=32)
    ap.add_argument("--targets-step", type=int, default=1)
    ap.add_argument("--no-crps", action="store_true")
    ap.add_argument("--tables", default=K.TABLES)
    ap.add_argument("--evalset", default=K.EVALSET)
    a = ap.parse_args(argv)
    T0 = time.time()
    device = "cuda" if torch.cuda.is_available() else "cpu"
    conds = [c for c in a.conds.split(",") if c]
    if a.adapter:
        mod, fn = a.adapter.split(":")
        predict, cfg = getattr(importlib.import_module(mod), fn)(a.run, device)
        cfg = remap_cfg(dict(cfg))
    else:
        predict, cfg = load_default(a.run, device)
    ev = json.loads(Path(a.evalset).read_text())
    ev["tables_sha256"] = tables_sha256(a.tables)      # tables_solar is a path-rewritten copy
    tmp = Path(tempfile.mkdtemp())
    (tmp / "evalset.json").write_text(json.dumps(ev))
    p = Predictor(a.run, a.tables, tmp / "evalset.json", split="val", out=tmp / "o",
                  model=torch.nn.Identity(), config=cfg, device=device, log=lambda *m: None)
    ds, L, G = p.ds, p.L, K.REGION_BINS
    if G % L:
        raise ValueError(f"the model window of {L} bins does not divide the region of {G} bins")
    reg = K.load_regions(a.whole_chrom)
    if reg["n_bins"] != ds.n_bins[K.CHROM]:
        raise RuntimeError("regions.json was made for another genome")
    starts = reg["starts"]
    masks = K.load_masks(starts)
    truth = np.load(K.CACHE / "truth_chr21.npz")
    wins = [s + i * L for s in starts for i in range(G // L)]
    here = Path(__file__).resolve().parent
    ruler = {f.name: K.sha256_file(f) for f in (here / "ek_lib.py", here / "score.py",
                                                Path(SIG.__file__))}
    meta = {"name": a.name or Path(a.out).stem, "run": str(a.run), "args": vars(a), "ruler": ruler,
            "chrom": K.CHROM, "regions": len(starts), "region_bins": G, "edge": K.EDGE,
            "kept_bins": int(masks["keep"].sum()), "signal_mode": a.mode,
            "tables_sha256": ev["tables_sha256"], "ranked": True}
    out = Path(a.out)
    rows, tm = [], {"build": 0.0, "forward": 0.0, "convert": 0.0, "signal_metrics": 0.0,
                    "count_metrics": 0.0}
    if out.is_file():
        old = json.loads(out.read_text())
        if old.get("ruler") == ruler and old.get("regions") == len(starts) \
                and old.get("signal_mode") == a.mode:
            rows = old["rows"]
            tm = old.get("seconds", tm)
    done = {(r["cond"], r["track"]) for r in rows}
    jobs = p.jobs[:: a.targets_step]
    for ji, job in enumerate(jobs):
        row = ds.rows[job["target"]]
        t = C.TRACK_INDEX[row["assay"]]
        if all((c, job["track"]) in done for c in conds):
            continue
        y = np.concatenate([ds.read(job["target"], K.CHROM, s, G) for s in starts])
        sets = {"full": list(job["inputs"]), "thin3": K.thin3(job["target"], list(job["inputs"]))}
        for cond in conds:
            if (cond, job["track"]) in done:
                continue
            mus, ns, sms = [], [], []
            for b0 in range(0, len(wins), a.batch):
                t0 = time.time()
                with p._hidden_target(job):
                    batch = C.collate([ds.window(K.CHROM, w, sets[cond], [job["target"]])
                                       for w in wins[b0:b0 + a.batch]])
                t1 = time.time()
                b = {k: (v.to(device) if torch.is_tensor(v) else v) for k, v in batch.items()}
                with torch.no_grad():
                    o = predict(b)
                if o.get("samples") is not None:
                    sms.append(o["samples"][..., t].double().cpu().numpy())
                if o.get("mu") is not None:
                    mus.append(o["mu"][:, :, t].double().cpu().numpy())
                if o.get("n") is not None:
                    ns.append(o["n"][:, :, t].double().cpu().numpy())
                tm["build"] += t1 - t0
                tm["forward"] += time.time() - t1
            samples = np.concatenate(sms, axis=1).reshape(sms[0].shape[0], -1) if sms else None
            mu = np.concatenate(mus).ravel() if mus else samples.mean(0)
            n = np.concatenate(ns).ravel() if ns else None
            r = {"cond": cond, "track": job["track"], "target": job["target"],
                 "assay": row["assay"], "cell": row["cell"], "n_inputs": len(sets[cond]),
                 "bins": int(mu.size)}
            t0 = time.time()
            try:
                sigrow = p.signal_row(job["target"])[0]
                if a.mode == "expectation" and n is None:
                    raise ValueError("mode expectation needs n")
                sig, src = SIG.signal_from_nb(n if n is not None else np.ones_like(mu), mu, sigrow,
                                              ds=ds, regions=[(K.CHROM, s) for s in starts], rb=G,
                                              mode=a.mode)
                tm["convert"] += time.time() - t0
                t0 = time.time()
                r.update(K.signal_metrics(K.gather(truth[job["track"]], starts),
                                          np.asarray(sig, np.float64), masks))
                r["lambda_source"] = src
                tm["signal_metrics"] += time.time() - t0
            except (ValueError, KeyError) as e:     # e.g. no observed control, no fragment length
                r["signal_error"] = str(e)[:200]
                r.update({m: None for m in K.SIGNAL_METRICS + ["nmse"]})
            t0 = time.time()
            r.update(count_metrics(mu, n, samples, y, not a.no_crps))
            tm["count_metrics"] += time.time() - t0
            rows.append(r)
        print(f"{job['track']} {ji + 1}/{len(jobs)} {time.time() - T0:.0f} s", flush=True)
        K.write_json(out, {**meta, "seconds": tm, "wall_seconds": time.time() - T0,
                           "complete": False, "summary": K.summarize(rows), "rows": rows})
    K.write_json(out, {**meta, "seconds": tm, "wall_seconds": time.time() - T0,
                       "complete": True, "summary": K.summarize(rows), "rows": rows})
    print(json.dumps({"seconds": tm, "wall_seconds": time.time() - T0}))
    print(json.dumps(K.summarize(rows), indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
