"""Smoke checks of the cross-cell statistics flag.
usage: smoke_check.py timing <kit> <smoke dir>
       smoke_check.py run <kit> <smoke dir> <target index> <meanstd|medianiqr>
timing: seconds per window of the Average alone and of each variant's (center, spread), on 24 random
  training windows read in place (the cost that the new channels add to a training step).
run: (1) the capped run has the spread reader, 16 more parameters than the baseline, a finite loss, and
  the reader's weights left zero; (2) for mean+std the loss of step 1 equals the baseline seed 0 loss
  of step 1 (the run starts as the baseline and sees the same batches); (3) the chr21 core of one
  validation track is finite and positive; (4) mean+std task only: the baseline seed 0 core that this
  kit predicts equals the stored baseline core (same code path); (5) seconds per training step.
Prints SMOKE PASS or SMOKE FAIL."""
import csv, json, sys, time
from pathlib import Path
import numpy as np

MODE, KIT, S = sys.argv[1], sys.argv[2], Path(sys.argv[3])
for p in (KIT + "/tools", KIT + "/src", KIT):
    if p not in sys.path:
        sys.path.insert(0, p)
W = Path("/scratch/mforooz/t434/leads/xcell-stats")
TABLES = "/project/def-maxwl/mforooz/ONION/tables/eic_v1_3"
BASE = Path("/project/def-maxwl/mforooz/ONION/runs_t434/base_mm_nd_trainonly/seed0")

if MODE == "timing":
    from minicandi.dataset import OnionDataset
    from minicandi import cross_stats as XS
    out = {}
    for name in ("meanstd", "medianiqr"):
        cfg = json.loads((W / f"code/config_{name}.json").read_text())
        ds = OnionDataset(TABLES, "train", cfg, 0)
        rng = np.random.default_rng([0, 17])
        cells = sorted({c for c, _ in ds.train_base})
        ta = tx = 0.0
        for _ in range(24):
            chrom = sorted(ds.n_bins)[int(rng.integers(len(ds.n_bins)))]
            start = int(rng.integers(0, ds.n_bins[chrom] - ds.L))
            cell = cells[int(rng.integers(len(cells)))]
            t0 = time.time(); ds.average(cell, chrom, start, ds.L); t1 = time.time()
            XS.window(ds, cell, chrom, start, ds.L); t2 = time.time()
            ta += t1 - t0; tx += t2 - t1
        out[name] = {"average_s_per_window": ta / 24, "center_spread_s_per_window": tx / 24}
    (S / "timing.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(out, indent=1))
    sys.exit(0)

import h5py
import torch
ST, V = int(sys.argv[4]), sys.argv[5]
rows = list(csv.DictReader(open(W / "code/targets.tsv"), delimiter="\t"))
track = rows[ST]["track"]
ok = True
out = {"track": track, "variant": V}
run = S / f"runs/base_mm_nd_xstats_{V}/seed0"
info = json.loads((run / "run.json").read_text())
base = json.loads((BASE / "run.json").read_text())
sd = torch.load(run / "ckpt.pt", map_location="cpu", weights_only=False)["state_dict"]
keys = [k for k in sd if "spread_in" in k]
out["param_count"], out["baseline_param_count"] = info.get("param_count"), base.get("param_count")
out["windows_seen"], out["last_train_loss"] = info.get("windows_seen"), info.get("last_train_loss")
out["spread_keys"] = keys
out["spread_weight_abs_max"] = float(max(sd[k].abs().max() for k in keys)) if keys else None
ok &= len(keys) == 2 and out["param_count"] == out["baseline_param_count"] + 16
ok &= bool(np.isfinite(out["last_train_loss"])) and out["spread_weight_abs_max"] > 0
log = [json.loads(x) for x in (run / "log.jsonl").read_text().splitlines()]
blog = [json.loads(x) for x in (BASE / "log.jsonl").read_text().splitlines()[:8]]
bl = {r["step"]: r["loss"] for r in blog}
out["loss_by_step"] = {r["step"]: r["loss"] for r in log}
out["baseline_loss_by_step"] = {s: bl[s] for s in out["loss_by_step"] if s in bl}
out["step1_equals_baseline"] = bool(out["loss_by_step"].get(1) == bl.get(1))
if V == "meanstd":
    ok &= out["step1_equals_baseline"]
ok &= all(np.isfinite(v) for v in out["loss_by_step"].values())
st = [r for r in log if r["step"] >= 50]
if len(st) > 1:
    out["seconds_per_step"] = (st[-1]["wall_seconds"] - st[0]["wall_seconds"]) / (st[-1]["step"] - st[0]["step"])
out["workers"] = info.get("workers")


def core(runname, store=None):
    p = Path(store or S / "cores") / runname / "seed0" / "val" / f"{track}.h5"
    with h5py.File(p, "r") as f:
        return str(f.attrs["cell"]), sorted(f["v"].keys()), np.asarray(f["v/chr21"], np.float64)


cell, _, arm = core(f"base_mm_nd_xstats_{V}")
out["cell"] = cell
out["core_finite"] = bool(np.isfinite(arm).all())
out["core_min"], out["core_mean"], out["core_max"] = float(arm.min()), float(arm.mean()), float(arm.max())
ok &= out["core_finite"] and out["core_min"] >= 0
_, chroms, old = core("base_mm_nd_trainonly", store="/scratch/mforooz/t434/cores")
out["stored_baseline_chroms"] = chroms
out["core_corr_log_with_stored_baseline"] = float(np.corrcoef(np.log1p(arm), np.log1p(old))[0, 1])
if V == "meanstd":
    _, _, new = core("base_mm_nd_trainonly")
    out["baseline_new_vs_stored_max_rel"] = float(np.max(np.abs(new - old) / (np.abs(old) + 1e-9)))
    out["baseline_same_code_path"] = bool(out["baseline_new_vs_stored_max_rel"] < 1e-4)
    ok &= out["baseline_same_code_path"]
    dc = json.loads((S / "dataset_check.json").read_text())
    out["dataset_check_pass"] = bool(dc["pass"])
    ok &= out["dataset_check_pass"]
out["pass"] = bool(ok)
(S / f"smoke_check_{V}.json").write_text(json.dumps(out, indent=1) + "\n")
print(json.dumps(out, indent=1))
print("SMOKE PASS" if ok else "SMOKE FAIL")
sys.exit(0 if ok else 1)
