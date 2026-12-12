"""Training-fit probe (issue 72, high-count compression): predict TRAINING targets on chr21 with the
final seed-0 weights, leave-one-assay-out (inputs = the cell's other training base views), and
compute the same shape-calibration curve as calib_curve.py. Also reports, per input, the share of
chr21 bins at the Pearson-residual clip (|z| = PEARSON_CLIP) and the fold over the transform's
mean at which the clip binds.

python train_fit_probe.py <kit> <run dir> <tables> <evalset> <out dir> [--noclip] target_mid ...
A target given as <target>=<view> also gets that other view of the same track as an input (the
correction setting: the peak shape is in the input, so a compressed top shows the map itself).
--noclip: an inference-only arm, PEARSON_CLIP set to 1e9 (the model was trained with the clip, so
this is off-distribution; it only shows whether the top of mu responds to unclipped inputs).
"""
import json, os, sys
import numpy as np

kit, run, tables, evalset, out = sys.argv[1:6]
args = sys.argv[6:]
noclip = "--noclip" in args
targets = [a for a in args if not a.startswith("--")]
sys.path.insert(0, f"{kit}/tools")
import h5py, torch  # noqa: E402
from minicandi import components as CP  # noqa: E402
from minicandi import contract as C  # noqa: E402
from minicandi.predict import Predictor  # noqa: E402

if noclip:
    CP.PEARSON_CLIP = 1e9
torch.set_num_threads(int(os.environ.get("SLURM_CPUS_PER_TASK", "4")))
os.makedirs(out, exist_ok=True)
P = Predictor(run, tables, evalset, split="val", out=out, device="cpu")
rows = P.ds.rows
tr = P.model.transform if hasattr(P.model, "transform") else None
lam = tr.lam.numpy().astype(np.float64)
rr = tr.r.numpy().astype(np.float64)
G = [(i / 10, (i + 1) / 10) for i in range(10)] + [(0.99, 1.0), (0.999, 1.0), (0.9999, 1.0)]
NAMES = [f"d{i}" for i in range(10)] + ["top1", "top0.1", "top0.01"]


def h5(mid, name="counts.h5", chrom="chr21"):
    p = rows[mid]["counts_path"].split("h5:", 1)[1]
    p = os.path.join(os.path.dirname(p), name)
    with h5py.File(p, "r") as f:
        return f[chrom][()].astype(np.float64)


def groups(sel, rng):
    o = np.argsort(sel + rng.uniform(0, 1e-3, sel.size), kind="stable")
    return [o[int(lo * sel.size):int(hi * sel.size)] for lo, hi in G]


for arg in targets:
    mid, _, same_view = arg.partition("=")     # target=view: that view of the same track is an input
    row = rows[mid]
    cell, assay = row["cell"], row["assay"]
    tag = ("noclip" if noclip else "base") + ("_sameview" if same_view else "")
    if os.path.exists(f"{out}/{mid}.{tag}.json"):
        continue
    best = {}                                   # one input per assay: the deepest base view
    for m, r in rows.items():
        if r["cell"] == cell and r["in_eic"] == "train" and r["assay"] != assay \
                and m.endswith(".pooled.uniform.base"):
            if r["assay"] not in best or float(r["depth_reads"]) > float(rows[best[r["assay"]]]["depth_reads"]):
                best[r["assay"]] = m
    inputs = sorted(best.values()) + ([same_view] if same_view else [])
    job = {"target": mid, "inputs": inputs, "track": row.get("eic_track") or mid,
           "cell": cell, "assay": assay}
    n, mu, _ = P.predict_chrom(job, "chr21")
    y = h5(mid)
    p1, p2 = h5(mid, "pr1.h5"), h5(mid, "pr2.h5")
    L = min(len(mu), len(y), len(p1), len(p2))
    mu, y, p1, p2 = mu[:L], y[:L], p1[:L], p2[:L]
    rng = np.random.default_rng(0)
    mun = mu * y.sum() / mu.sum()
    res = {"target": mid, "assay": assay, "cell": cell, "inputs": inputs, "noclip": noclip, "same_view_input": same_view,
           "depth_reads": row["depth_reads"], "run_type": row["run_type"],
           "read_length": row["read_length"], "groups": NAMES,
           "sum_mu_over_sum_y": float(mu.sum() / y.sum()), "y_max": float(y.max()),
           "mu_max": float(mu.max()), "pearson": float(np.corrcoef(mu, y)[0, 1])}
    gy = groups(y, rng)
    res["A_by_obs"] = [float(mun[g].mean() / max(y[g].mean(), 1e-12)) for g in gy]
    res["A_mean_obs"] = [float(y[g].mean()) for g in gy]
    res["A_mean_mu"] = [float(mu[g].mean()) for g in gy]
    mu1 = mu * p1.sum() / mu.sum()
    p2n = p2 * p1.sum() / p2.sum()
    g1 = groups(p1, rng)
    res["Ap_model"] = [float(mu1[g].mean() / max(p1[g].mean(), 1e-12)) for g in g1]
    res["Ap_ceiling"] = [float(p2n[g].mean() / max(p1[g].mean(), 1e-12)) for g in g1]
    gm = groups(mu, rng)
    res["B_by_pred"] = [float(y[g].mean() / max(mun[g].mean(), 1e-12)) for g in gm]
    # the target's own counts through the input transform: where would its clip bind?
    clip = {}
    for m in inputs + [mid]:
        a = C.TRACK_INDEX[rows[m]["assay"]]
        s = 2.0 ** (np.log2(float(rows[m]["depth_reads"])) - 24.0)
        mm = s * lam[a]
        sd = np.sqrt(mm + mm * mm / rr[a])
        x = h5(m)
        z = (x - mm) / sd
        clip[m] = {"assay": rows[m]["assay"], "m": mm, "sd": sd, "y_at_clip": mm + 30 * sd,
                   "fold_at_clip_over_mean": (mm + 30 * sd) / max(x.mean(), 1e-12),
                   "frac_bins_clipped": float((z > 30).mean()),
                   "frac_count_mass_clipped": float(np.clip(x - (mm + 30 * sd), 0, None).sum() / x.sum()),
                   "mean": float(x.mean()), "max": float(x.max())}
    res["input_clip"] = clip
    json.dump(res, open(f"{out}/{mid}.{tag}.json", "w"), indent=1, default=float)
    np.savez_compressed(f"{out}/{mid}.{tag}.chr21.npz", mu=mu.astype(np.float32), n=n.astype(np.float32))
    print(mid, assay, tag, "k", round(res["sum_mu_over_sum_y"], 3),
          "A", [round(v, 3) for v in res["A_by_obs"][-4:]],
          "ceil", [round(v, 3) for v in res["Ap_ceiling"][-4:]],
          "B", [round(v, 3) for v in res["B_by_pred"][-4:]], flush=True)
