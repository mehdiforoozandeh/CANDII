"""Sparse-input probe (issue 72, cause analysis, aspect sparse_inputs).

python probe.py <kit> <run_dir> <tables_dir> <val_inputs.tsv> <out_dir> [targets...]

For each validation target, predict chr21 with the seed-0 weights under several input arms:
  full          the validation input set (as the validation array)
  thinA / thinB blind-like input sets (see ARMS)
  *_noavg       the same, with the Average input set to 0 (what training shows where no other
                training cell holds the track)
  *_avg2x       the same, with the Average rate doubled
  avgonly       no observed input at all; Average only
Each window is built once with the full input set; an arm drops a track by zeroing its counts
column, its x_avail flag and its c_in row, which is what `OnionDataset.window` does for a track
that is not in the input list (checked against window() on a few windows; see `check`).
Writes <out>/<target>.json (metrics) and <out>/<target>_mu.npz (float32 mu per arm, truth, avg).
"""
import csv
import json
import sys
import time
from pathlib import Path

import numpy as np
import torch

KIT, RUN, TABLES, VAL_INPUTS, OUT = sys.argv[1:6]
sys.path.insert(0, str(Path(KIT) / "tools"))
from minicandi import contract as C  # noqa: E402
from minicandi.dataset import OnionDataset  # noqa: E402
from minicandi.predict import tiles  # noqa: E402
from minicandi.registry import load_run  # noqa: E402

# target -> {arm: list of input assays to keep}; None = all inputs
ARMS = {
    "C46M18": {"thinA": ["DNase-seq"], "thinB": ["DNase-seq", "H3K4me3", "chipseq-control"]},
    "C16M17": {"thinA": ["DNase-seq"], "thinB": ["DNase-seq", "H3K4me3", "chipseq-control"]},
    "C32M20": {"thinA": ["DNase-seq"], "thinB": ["DNase-seq", "H3K4me3", "chipseq-control"]},
    "C20M22": {"thinA": ["ATAC-seq"], "thinB": ["ATAC-seq", "H3K27ac", "chipseq-control"]},
    "C03M02": {"thinA": ["H3K27ac", "chipseq-control"],
               "thinB": ["H3K4me3", "H3K27ac", "chipseq-control"]},
}
targets = sys.argv[6:] or list(ARMS)
CHROM = "chr21"
dev = "cuda" if torch.cuda.is_available() else "cpu"
out = Path(OUT)
out.mkdir(parents=True, exist_ok=True)

model, cfg = load_run(RUN, map_location=dev)
cfg = dict(cfg)
cfg.pop("chroms", None)
print("config average_h5", cfg.get("average_h5"), "transform", cfg.get("count_transform"), flush=True)
ds = OnionDataset(TABLES, "val", cfg, seed=0)
L = ds.L
tr = model.transform if hasattr(model, "transform") else model.nb.transform

inv = {}
for r in csv.DictReader(open(VAL_INPUTS), delimiter="\t"):
    inv.setdefault(r["target_track"], []).append((r["measurement_id"], r["assay"]))
tmeta = {}
for mid, row in ds.rows.items():
    if row.get("eic_track") and row["in_eic"] == "val":
        tmeta[row["eic_track"]] = mid


def pearson(a, b):
    a = a - a.mean(); b = b - b.mean()
    d = np.sqrt((a * a).sum() * (b * b).sum())
    return float((a * b).sum() / d) if d > 0 else float("nan")


def metrics(mu, y, a, ref):
    o = {"sum": float(mu.sum()), "ratio_obs_total": float(mu.sum() / y.sum())}
    for q, name in ((0.99, "top1"), (0.999, "top01")):
        k = max(1, int(round((1 - q) * len(y))))
        it = np.argpartition(y, -k)[-k:]                 # truth's top bins
        o[f"{name}_pred_over_obs"] = float(mu[it].mean() / y[it].mean())
        o[f"{name}_avg_over_obs"] = float(a[it].mean() / y[it].mean())
        if ref is not None:
            ir = np.argpartition(ref, -k)[-k:]           # the full arm's own top bins
            o[f"{name}_vs_full_fixedbins"] = float(mu[ir].mean() / ref[ir].mean())
            o[f"q{q}_vs_full"] = float(np.quantile(mu, q) / np.quantile(ref, q))
    if ref is not None:
        o["total_vs_full"] = float(mu.sum() / ref.sum())
    o["pearson_obs"] = pearson(mu, y)
    o["pearson_log1p_obs"] = pearson(np.log1p(mu), np.log1p(y))
    o["pearson_avg"] = pearson(mu, a)
    o["pearson_log1p_avg"] = pearson(np.log1p(mu), np.log1p(a))
    return o


def forward(b):
    with torch.no_grad():
        o = model({k: (v.to(dev) if torch.is_tensor(v) else v) for k, v in b.items()})
    return o["mu"].detach().float().cpu().numpy()


def arm_batch(base, keep_idx, avg_mult):
    b = {k: (v.clone() if torch.is_tensor(v) else v) for k, v in base.items()}
    drop = [i for i in range(C.A) if bool(base["x_avail"][0, i]) and i not in keep_idx]
    for i in drop:
        b["x_counts"][:, :, i] = 0
        b["x_avail"][:, i] = False
        b["c_in"][:, i] = 0
        b["x_bin_mask"][:, :, i] = False
    b["avg"] = b["avg"] * avg_mult
    return b


for tt in targets:
    t0 = time.time()
    tid = tmeta[tt]
    row = ds.rows[tid]
    t = C.TRACK_INDEX[row["assay"]]
    ins = inv[tt]
    all_ids = [m for m, _ in ins]
    by_assay = {a: m for m, a in ins}
    arms = {"full": (None, 1.0), "full_noavg": (None, 0.0), "full_avg2x": (None, 2.0),
            "avgonly": ([], 1.0)}
    for nm, keep in ARMS[tt].items():
        miss = [a for a in keep if a not in by_assay]
        if miss:
            raise SystemExit(f"{tt}: {nm} needs {miss}, not among the inputs")
        arms[nm] = (keep, 1.0)
        arms[nm + "_noavg"] = (keep, 0.0)
        arms[nm + "_avg2x"] = (keep, 2.0)
    keep_idx = {nm: (set(range(C.A)) if k is None else {C.TRACK_INDEX[a] for a in k})
                for nm, (k, _) in arms.items()}
    nb = ds.n_bins[CHROM]
    res = {nm: np.empty(nb, np.float32) for nm in arms}
    y = np.empty(nb, np.float32)
    a = np.empty(nb, np.float32)
    tl = tiles(nb, L, 512)
    checked = 0
    for b0 in range(0, len(tl), 8):
        part = tl[b0:b0 + 8]
        base = C.collate([ds.window(CHROM, w, all_ids, [tid]) for w, _, _ in part])
        for nm, (k, mult) in arms.items():
            mu = forward(arm_batch(base, keep_idx[nm], mult))[:, :, t]
            if checked < 2 and k is not None and mult == 1.0:     # equivalence with window()
                sub = [by_assay[x] for x in k]
                ref = C.collate([ds.window(CHROM, w, sub, [tid]) for w, _, _ in part])
                mu2 = forward(ref)[:, :, t]
                d = float(np.abs(mu - mu2).max())
                print(f"check {tt} {nm}: max |mu(arm) - mu(window subset)| = {d:.3g}", flush=True)
                if d > 1e-3 * max(1.0, float(np.abs(mu2).max())):
                    raise SystemExit("arm construction differs from window(); stop")
            for i, (w, lo, hi) in enumerate(part):
                res[nm][lo:hi] = mu[i, lo - w:hi - w]
        yy = base["y_counts"][:, :, t].numpy().astype(np.float32)
        aa = base["avg"][:, :, t].numpy().astype(np.float32)
        for i, (w, lo, hi) in enumerate(part):
            y[lo:hi] = yy[i, lo - w:hi - w]
            a[lo:hi] = aa[i, lo - w:hi - w]
        checked += 1
    depth = float(row["depth_reads"])
    a_cnt = a * depth / 1e6                       # Average rate expressed as counts at target depth
    rep = {"target": tt, "measurement_id": tid, "assay": row["assay"], "chrom": CHROM,
           "depth_reads": depth, "read_length": row["read_length"], "run_type": row["run_type"],
           "n_inputs_full": len(all_ids), "inputs_full": sorted(by_assay),
           "arms": {nm: {"inputs": (sorted(by_assay) if k is None else k), "avg_mult": m}
                    for nm, (k, m) in arms.items()},
           "pearson_lambda": float(tr.lam[t]), "pearson_r": float(tr.r[t]),
           "obs_sum": float(y.sum()), "avg_count_sum": float(a_cnt.sum()),
           "avg_over_obs_total": float(a_cnt.sum() / y.sum()),
           "avg_pearson_obs": pearson(a_cnt, y), "avg_pearson_log1p_obs": pearson(np.log1p(a_cnt), np.log1p(y)),
           "metrics": {}}
    for nm in arms:
        rep["metrics"][nm] = metrics(res[nm].astype(np.float64), y.astype(np.float64),
                                     a_cnt.astype(np.float64),
                                     None if nm == "full" else res["full"].astype(np.float64))
    rep["seconds"] = time.time() - t0
    (out / f"{tt}.json").write_text(json.dumps(rep, indent=1))
    np.savez_compressed(out / f"{tt}_mu.npz", y=y, avg_rate=a, **res)
    m = rep["metrics"]
    print(tt, row["assay"], f"{rep['seconds']:.0f}s",
          " | ".join(f"{nm}: tot/obs {m[nm]['ratio_obs_total']:.2f} r {m[nm]['pearson_obs']:.3f}"
                     for nm in arms), flush=True)
