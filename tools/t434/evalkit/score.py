"""t434 evalkit: score one pilot run on the 45 EIC validation targets (fixed regions of chr21).

    python score.py --run RUN --out OUT.json [--name NAME] [--adapter module:function]
        [--conds full,thin3] [--whole-chrom] [--mode plug_in|expectation] [--batch 32]
        [--targets-step 1] [--no-crps]

Run it through score.sh, which sets the code tree. Per (condition, target):
  signal space  the predicted mean count -> the validation board's count-to-signal call
                (tools/t399/score_ext.convert_ext: signal_from_counts.signal_track on mu + 1e-6,
                mode plug_in, counting extended, dnase_route macs2_no_control, the target's
                observed control and the extension sizes of ext.tsv) -> -log10 p, scored against
                the organizers' validation bigWig binned to 25 bp: mse gwcorr gwspear mseprom msegene mseenh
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


ROUTE_CLASS = {"chip": "narrow_histone", "dnase": "DNase-seq", "atac": "ATAC-seq"}   # score_entry.ROUTE_CLASS
EPS = 1e-6          # score_entry's --eps default
FLANK = 400         # bins of observed control read on each side of a region (the 10 kb window)


def load_ext(tables) -> dict:
    import csv
    with open(Path(tables) / "ext.tsv", newline="") as fh:
        return {r["measurement_id"]: r["extsize"] for r in csv.DictReader(fh, delimiter="\t")}


def to_signal(mu, n, row, ds, ext, starts, mode="plug_in"):
    """-log10 p of one target on the concatenated regions, and the lambda source. The call of
    score_ext.convert_ext, region by region. ChIP-seq: lambda comes from the observed control
    alone, so the control is read with FLANK bins on each side and the local windows are whole.
    ATAC-seq and DNase-seq: lambda comes from the predicted mean, so its 10 kb window is cut at
    the region ends."""
    G = K.REGION_BINS
    route = SIG.route_of(row["assay_class"] or row["assay"])
    cov = {"depth_reads": row["depth_reads"], "read_length": row["read_length"],
           "extsize": ext.get(row["measurement_id"])}
    ctl_id = (row.get("control_measurement_id") or "").strip()
    if route == "chip":
        if not ctl_id:
            raise ValueError("no observed control")
        cov.update(control_depth_reads=ds.rows[ctl_id]["depth_reads"],
                   control_extsize=ext.get(ctl_id), control_is_predicted=False)
    out, src = [], None
    for i, s in enumerate(starts):
        m = np.asarray(mu[i * G:(i + 1) * G], np.float64) + EPS
        nn = None if (n is None or mode == "plug_in") else np.maximum(n[i * G:(i + 1) * G], 1e-6)
        if route == "chip":
            lo = max(0, s - FLANK)
            ln = s + G + FLANK - lo
            mp = np.full(ln, EPS)
            mp[s - lo:s - lo + G] = m
            npad = None
            if nn is not None:
                npad = np.ones(ln)
                npad[s - lo:s - lo + G] = nn
            sig, src = SIG.signal_track(mp, npad, ROUTE_CLASS[route],
                                        ds.read(ctl_id, K.CHROM, lo, ln).astype(np.float64), cov,
                                        mode=mode, dnase_route="macs2_no_control", counting="extended")
            sig = sig[s - lo:s - lo + G]
        else:
            sig, src = SIG.signal_track(m, nn, ROUTE_CLASS[route], None, cov, mode=mode,
                                        dnase_route="macs2_no_control", counting="extended")
        out.append(np.asarray(sig, np.float64))
    return np.concatenate(out), src


def sample_crps(x: np.ndarray, y: np.ndarray) -> np.ndarray:
    """Per-bin CRPS from x [S, N] draws, y [N]: mean |x - y| minus half the mean |x - x'| over
    the S (S - 1) pairs of different draws (the unbiased form, so few draws do not inflate it)."""
    S = x.shape[0]
    xs = np.sort(x, axis=0)
    w = (2 * np.arange(S) - S + 1)[:, None]
    return np.abs(xs - y[None]).mean(0) - (w * xs).sum(0) / (S * (S - 1))


FIT_COARSE, FIT_FINE = 5000, 20000     # bins read by the oracle's search (settings of the argmin)


def oracle_split(crps_at, N: int) -> dict:
    """crps, crps_oracle_scaled, scale_error, c_star. The definition of
    candi.bench.distributional.oracle_scale: c* = argmin_c CRPS(mean x 2^c), one factor per target.
    Search: the repo's coarse grid (-6 to 6, step 0.25) on FIT_COARSE seeded bins, then steps of
    0.05 and 0.01 on FIT_FINE seeded bins (the repo: both grids on 20,000 bins). Both reported
    values read every bin. c* = 0 is kept when the search does not beat it on every bin, so
    scale_error is never negative. The repo's third value (size also rescaled) is not computed.
    `crps_at(c, sel)` -> mean CRPS."""
    rng = np.random.default_rng(0)
    pick = lambda k: None if N <= k else np.sort(rng.choice(N, k, replace=False))  # noqa: E731
    s1, s2 = pick(FIT_COARSE), pick(FIT_FINE)
    c = float(min(np.arange(-6.0, 6.001, 0.25), key=lambda v: crps_at(v, s1)))
    c = float(min(np.arange(c - 0.25, c + 0.2501, 0.05), key=lambda v: crps_at(v, s2)))
    c = float(min(np.arange(c - 0.04, c + 0.0401, 0.01), key=lambda v: crps_at(v, s2)))
    full, orc = crps_at(0.0, None), crps_at(c, None)
    if orc > full:
        c, orc = 0.0, full
    return {"crps": full, "crps_oracle_scaled": orc, "scale_error": full - orc, "c_star": c}


def count_metrics(mu, n, samples, y, crps: bool) -> dict:
    """Runs in a worker process. Returns the count measures and the seconds it took."""
    t0 = time.time()
    out = {m: None for m in K.COUNT_METRICS}
    y = np.asarray(y, np.float64)
    if n is not None:
        nc, mc = np.clip(n, 1e-3, 1e4), np.clip(mu, 1e-4, 1e6)
        out["nll"] = float(C.nb_nll(torch.as_tensor(nc), torch.as_tensor(mc), torch.as_tensor(y)))
        if crps:
            from candi.metrics import nb_crps

            def at(c, sel):
                a, b, t = (nc, mc, y) if sel is None else (nc[sel], mc[sel], y[sel])
                m = b * 2.0 ** c
                return float(np.mean(nb_crps(a, a / (a + m), t)))
            out.update(oracle_split(at, len(y)))
    elif samples is not None and crps:
        def at(c, sel):
            x, t = (samples, y) if sel is None else (samples[:, sel], y[sel])
            return float(sample_crps(x * 2.0 ** c, t).mean())
        out.update(oracle_split(at, len(y)))
    out["_seconds"] = time.time() - t0
    return out


class Batches(torch.utils.data.Dataset):
    """One item = one collated contract batch of windows of one (target, condition); built in
    loader workers with the target's own track hidden."""

    def __init__(self, p, items):
        self.p, self.items = p, items

    def __len__(self):
        return len(self.items)

    def __getitem__(self, k):
        job, inputs, part = self.items[k]
        with self.p._hidden_target(job):
            return C.collate([self.p.ds.window(K.CHROM, w, inputs, [job["target"]]) for w in part])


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
    ap.add_argument("--workers", type=int, default=7, help="loader workers that build windows")
    ap.add_argument("--crps-workers", type=int, default=3)
    a = ap.parse_args(argv)
    T0 = time.time()
    from concurrent.futures import ProcessPoolExecutor
    pool = ProcessPoolExecutor(a.crps_workers)          # forked before CUDA is touched
    for f in [pool.submit(time.time) for _ in range(a.crps_workers * 2)]:
        f.result()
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
    ext = load_ext(a.tables)
    wins = [s + i * L for s in starts for i in range(G // L)]
    here = Path(__file__).resolve().parent
    ruler = {f.name: K.sha256_file(f) for f in (here / "ek_lib.py", here / "score.py",
                                                Path(SIG.__file__))}
    meta = {"name": a.name or Path(a.out).stem, "run": str(a.run), "args": vars(a), "ruler": ruler,
            "chrom": K.CHROM, "regions": len(starts), "region_bins": G, "edge": K.EDGE,
            "kept_bins": int(masks["keep"].sum()), "signal_mode": a.mode,
            "tables_sha256": ev["tables_sha256"], "ranked": True}
    out = Path(a.out)
    rows, tm = [], {"wait_for_windows": 0.0, "forward": 0.0, "convert": 0.0, "signal_metrics": 0.0,
                    "count_metrics_in_workers": 0.0, "truth_read": 0.0}
    if out.is_file():
        old = json.loads(out.read_text())
        if old.get("ruler") == ruler and old.get("regions") == len(starts) \
                and old.get("signal_mode") == a.mode:
            rows = old["rows"]
    done = {(r["cond"], r["track"]) for r in rows}
    jobs = p.jobs[:: a.targets_step]
    units = []                                   # (job, cond, inputs), in order
    for job in jobs:
        sets = {"full": list(job["inputs"]), "thin3": K.thin3(job["target"], list(job["inputs"]))}
        units += [(job, c, sets[c]) for c in conds if (c, job["track"]) not in done]
    nb = (len(wins) + a.batch - 1) // a.batch
    items = [(job, inp, wins[i * a.batch:(i + 1) * a.batch]) for job, _, inp in units for i in range(nb)]
    loader = iter(torch.utils.data.DataLoader(Batches(p, items), batch_size=None, shuffle=False,
                                              num_workers=a.workers,
                                              prefetch_factor=4 if a.workers else None))
    pending = []

    def flush(block: bool) -> None:
        keep = []
        for r, fut in pending:
            if block or fut.done():
                cm = fut.result()
                tm["count_metrics_in_workers"] += cm.pop("_seconds")
                r.update(cm)
                rows.append(r)
            else:
                keep.append((r, fut))
        pending[:] = keep
        rows.sort(key=lambda r: (r["track"], r["cond"]))
        K.write_json(out, {**meta, "seconds": tm, "wall_seconds": time.time() - T0,
                           "complete": block and len(rows) == len(jobs) * len(conds),
                           "summary": K.summarize(rows), "rows": rows})

    ycache = {}
    for ui, (job, cond, inputs) in enumerate(units):
        row = ds.rows[job["target"]]
        t = C.TRACK_INDEX[row["assay"]]
        t0 = time.time()
        if job["track"] not in ycache:
            ycache = {job["track"]: np.concatenate([ds.read(job["target"], K.CHROM, s, G) for s in starts])}
        y = ycache[job["track"]]
        tm["truth_read"] += time.time() - t0
        mus, ns, sms = [], [], []
        for _ in range(nb):
            t0 = time.time()
            batch = next(loader)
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
            tm["wait_for_windows"] += t1 - t0
            tm["forward"] += time.time() - t1
        samples = np.concatenate(sms, axis=1).reshape(sms[0].shape[0], -1) if sms else None
        mu = np.concatenate(mus).ravel() if mus else samples.mean(0)
        n = np.concatenate(ns).ravel() if ns else None
        r = {"cond": cond, "track": job["track"], "target": job["target"], "assay": row["assay"],
             "cell": row["cell"], "n_inputs": len(inputs), "bins": int(mu.size)}
        t0 = time.time()
        try:
            if a.mode == "expectation" and n is None:
                raise ValueError("mode expectation needs n")
            sig, src = to_signal(mu, n, row, ds, ext, starts, a.mode)
            tm["convert"] += time.time() - t0
            t0 = time.time()
            r.update(K.signal_metrics(K.gather(truth[job["track"]], starts), sig, masks))
            r["lambda_source"] = src
            tm["signal_metrics"] += time.time() - t0
        except (ValueError, KeyError) as e:         # e.g. no observed control
            r["signal_error"] = str(e)[:200]
            r.update({m: None for m in K.SIGNAL_METRICS + ["nmse"]})
        pending.append((r, pool.submit(count_metrics, mu, n, samples, y, not a.no_crps)))
        print(f"{job['track']} {cond} {ui + 1}/{len(units)} {time.time() - T0:.0f} s", flush=True)
        if cond == conds[-1]:
            flush(False)
    flush(True)
    pool.shutdown()
    print(json.dumps({"seconds": tm, "wall_seconds": time.time() - T0}))
    print(json.dumps(K.summarize(rows), indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
