"""Output-covariate re-prompt probe (issue 72 cause, aspect output_covariates), chr21 only.

For each target, build every chr21 window ONCE (inputs as in the blind/validation prediction,
target hidden), then run the model once per ARM. An arm overwrites columns 0-2 of the target's
C' (log2 depth, run_type_pe, read_length) in the batch; inputs are never touched. Writes per target
<out>/<track>.npz (mu float32 per arm, chr21) and <out>/<track>.json (summaries).

python oc_probe.py <kit> <run> <tables> <evalset> <split val|blind> <out> <device> <spec.json>
spec.json: {"targets": {"<track>": [[arm_name, depth_reads|null, run_type_pe|null, read_len|null], ...]},
            "repeat_reason": "<text, blind only>", "freeze": "<FREEZE.md, blind only>"}
null keeps the target's own value.
"""
import json
import math
import sys
import time
from pathlib import Path

import h5py
import numpy as np
import torch

KIT, RUN, TABLES, EVALSET, SPLIT, OUT, DEVICE, SPEC = sys.argv[1:9]
sys.path.insert(0, f"{KIT}/tools")
from minicandi import contract as C  # noqa: E402
from minicandi import predict as P  # noqa: E402
from minicandi.registry import load_run  # noqa: E402
from minicandi.components import CountTransform  # noqa: E402

spec = json.loads(Path(SPEC).read_text())
out = Path(OUT)
out.mkdir(parents=True, exist_ok=True)
model, config = load_run(RUN, map_location=DEVICE)
pr = P.Predictor(RUN, TABLES, EVALSET, split=SPLIT, allow_blind=SPLIT == "blind",
                 freeze=spec.get("freeze"), out=str(out / "_pred"), model=model, config=config,
                 device=DEVICE, chroms=["chr21"],
                 repeat_blind_reason=spec.get("repeat_reason"))
# pearson stats of the output transform (the NB head's add-back)
lam = r_ = None
for mod in model.modules():
    if isinstance(mod, CountTransform):
        lam, r_ = mod.lam.cpu().numpy().tolist(), mod.r.cpu().numpy().tolist()
        name = mod.name
stats = {"transform": name, "tracks": list(C.TRACKS), "lam": lam, "r": r_}
(out / "pearson_stats.json").write_text(json.dumps(stats, indent=1))
print("transform", name, flush=True)
for t, l, rr in zip(C.TRACKS, lam, r_):
    print(f"  {t}: lam {l:.4g} r {rr:.4g}", flush=True)

ledger = entry = None
if SPLIT == "blind":
    ledger, entry = pr._ledger_start()

jobs = {j["track"]: j for j in pr.jobs}
chrom = "chr21"
for track, arms in spec["targets"].items():
    if (out / f"{track}.json").is_file():
        print("skip", track, flush=True)
        continue
    t0 = time.time()
    job = jobs[track]
    row = pr.ds.rows[job["target"]]
    ti = C.TRACK_INDEX[row["assay"]]
    nb = pr.ds.n_bins[chrom]
    tl = P.tiles(nb, pr.L, pr.stride)
    mus = {a[0]: np.empty(nb, np.float32) for a in arms}
    etas = {}
    c_own = None
    for b0 in range(0, len(tl), pr.bs):
        part = tl[b0:b0 + pr.bs]
        with pr._hidden_target(job):
            batch = C.collate([pr.ds.window(chrom, w, job["inputs"], [job["target"]])
                               for w, _, _ in part])
        if c_own is None:
            c_own = batch["c_out"][0, ti, :3].tolist()
        for name, dep, pe, rl in arms:
            b = {k: (v.clone() if torch.is_tensor(v) else v) for k, v in batch.items()}
            if dep is not None:
                b["c_out"][:, ti, 0] = math.log2(float(dep))
            if pe is not None:
                b["c_out"][:, ti, 1] = float(pe)
            if rl is not None:
                b["c_out"][:, ti, 2] = float(rl)
            p = pr._forward(b)
            for i, (w, lo, hi) in enumerate(part):
                mus[name][lo:hi] = p["mu"][i, lo - w:hi - w, ti]
    np.savez_compressed(out / f"{track}.npz", **mus)
    # observed counts of the target (truth for val; observed reads for blind)
    cp = row["counts_path"].split("h5:", 1)[1]
    with h5py.File(cp, "r") as f:
        obs = f[chrom][()].astype(np.float64)
    n = min(len(obs), nb)
    obs = obs[:n]
    s_own = {"own_c_out": c_own, "row_depth_reads": float(row["depth_reads"]),
             "row_run_type": row["run_type"], "row_read_length": row["read_length"],
             "assay": row["assay"], "cell": row["cell"], "target": job["target"],
             "obs_total": float(obs.sum()), "obs_q99": float(np.quantile(obs, .99)),
             "obs_q999": float(np.quantile(obs, .999)), "obs_max": float(obs.max()),
             "lam": lam[ti], "r": r_[ti], "arms": {}}
    hi_o = obs >= np.quantile(obs, .999)
    hi1_o = obs >= np.quantile(obs, .99)
    for name, dep, pe, rl in arms:
        m = mus[name][:n].astype(np.float64)
        d = float(dep) if dep is not None else float(2 ** c_own[0])
        s = d / 2 ** 24
        mm = s * lam[ti]
        eta = (m - mm) / np.sqrt(mm + mm * mm / r_[ti])
        k = obs.sum() / m.sum()
        mr = m * k                                   # global rescale to the observed total
        s_own["arms"][name] = {
            "depth_reads": d, "run_type_pe": pe if pe is not None else c_own[1],
            "read_length": rl if rl is not None else c_own[2],
            "total": float(m.sum()), "mean": float(m.mean()), "q50": float(np.quantile(m, .5)),
            "q90": float(np.quantile(m, .9)), "q99": float(np.quantile(m, .99)),
            "q999": float(np.quantile(m, .999)), "max": float(m.max()),
            "eta_q50": float(np.quantile(eta, .5)), "eta_q99": float(np.quantile(eta, .99)),
            "eta_q999": float(np.quantile(eta, .999)), "eta_max": float(eta.max()),
            "pred_over_obs_total": float(m.sum() / obs.sum()),
            "pearson_obs": float(np.corrcoef(m, obs)[0, 1]),
            "pearson_log_obs": float(np.corrcoef(np.log1p(m), np.log1p(obs))[0, 1]),
            "rescaled_k": float(k),
            "rescaled_nmse": float(np.mean((mr - obs) ** 2) / np.var(obs)),
            "rescaled_top01pct_ratio": float(mr[hi_o].mean() / obs[hi_o].mean()),
            "rescaled_top1pct_ratio": float(mr[hi1_o].mean() / obs[hi1_o].mean()),
            "rescaled_q999_ratio": float(np.quantile(mr, .999) / np.quantile(obs, .999)),
        }
        own = mus[arms[0][0]][:n].astype(np.float64)
        s_own["arms"][name]["pearson_vs_first_arm"] = float(np.corrcoef(m, own)[0, 1])
    (out / f"{track}.json").write_text(json.dumps(s_own, indent=1))
    print(f"{track}: {len(arms)} arms in {time.time() - t0:.0f} s", flush=True)
    for name in s_own["arms"]:
        a = s_own["arms"][name]
        print(f"   {name:14s} D {a['depth_reads']/1e6:7.1f}M pe {a['run_type_pe']} rl {a['read_length']}"
              f" total {a['total']:.4g} pred/obs {a['pred_over_obs_total']:.3f} q99 {a['q99']:.3g}"
              f" q999 {a['q999']:.3g} max {a['max']:.4g} eta999 {a['eta_q999']:.3g}"
              f" r {a['pearson_obs']:.3f} r_vs_own {a['pearson_vs_first_arm']:.4f}"
              f" top0.1%ratio {a['rescaled_top01pct_ratio']:.3f}", flush=True)

if ledger is not None:
    pr._ledger_finish(ledger, entry)
print("done", flush=True)
