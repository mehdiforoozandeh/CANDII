"""Checks of the smoke job (no-neighbor lead). usage: smoke_check.py <smoke dir> <target index> <arm> ...
Exit 1 when a check fails, so the training jobs that wait on the smoke do not start.
  1. this kit reproduces the stored baseline: step 1 of the unchanged config has the loss of the
     baseline seed 0 (the 3 baseline seeds are the yardstick of every arm);
  2. an arm with the skip starts as the baseline (equal step-1 loss), its new weights move, and
     its parameter count is the baseline's plus the skip's;
  3. every arm: finite losses, a finite and non-negative chr21 core."""
import csv, json, sys
from pathlib import Path
import h5py
import numpy as np
import torch

S, ST, ARMS = Path(sys.argv[1]), int(sys.argv[2]), sys.argv[3:]
BASE = Path("/project/def-maxwl/mforooz/ONION/runs_t434/base_mm_nd_trainonly/seed0")
track = list(csv.DictReader(open(S.parent / "code/targets.tsv"), delimiter="\t"))[ST]["track"]
logs = lambda p: [json.loads(x) for x in (p / "log.jsonl").read_text().splitlines() if '"loss"' in x]  # noqa: E731
bl = {r["step"]: r["loss"] for r in logs(BASE)[:40]}
binfo = json.loads((BASE / "run.json").read_text())
out, ok = {"track": track, "baseline_step1": bl[1]}, True
kit0 = logs(S / "runs/base/seed0")
out["kit_base_step1"] = kit0[0]["loss"]
out["kit_reproduces_baseline"] = bool(kit0[0]["step"] == 1 and kit0[0]["loss"] == bl[1])
ok &= out["kit_reproduces_baseline"]
for V in ARMS:
    run = S / "runs" / V / "seed0"
    lg = logs(run)
    info = json.loads((run / "run.json").read_text())
    sd = torch.load(run / "ckpt.pt", map_location="cpu", weights_only=False)["state_dict"]
    o = {"param_count": info["param_count"], "baseline_param_count": binfo["param_count"],
         "loss_by_step": {r["step"]: r["loss"] for r in lg},
         "parts_last": lg[-1].get("parts")}
    good = all(np.isfinite(v) for v in o["loss_by_step"].values())
    keys = sorted(k for k in sd if k.startswith("lxs_"))
    if V.startswith("lxs"):
        o["lxs_abs_max"] = {k: float(sd[k].abs().max()) for k in keys}
        good &= len(keys) > 0 and all(v > 0 for k, v in o["lxs_abs_max"].items() if "gate_mlp.0" not in k)
        good &= info["param_count"] == binfo["param_count"] + sum(sd[k].numel() for k in keys)
    if V == "lxs":
        o["step1_equals_baseline"] = bool(lg[0]["step"] == 1 and lg[0]["loss"] == bl[1])
        o["step50"] = [o["loss_by_step"].get(50), bl.get(50)]
        good &= o["step1_equals_baseline"]
    st = [r for r in lg if r["step"] >= 10]
    if len(st) > 1:
        o["seconds_per_step"] = (st[-1]["wall_seconds"] - st[0]["wall_seconds"]) / (st[-1]["step"] - st[0]["step"])
    with h5py.File(S / "cores" / V / "seed0" / "val" / f"{track}.h5", "r") as f:
        v = np.asarray(f["v/chr21"], np.float64)
    with h5py.File(f"/scratch/mforooz/t434/cores/base_mm_nd_trainonly/seed0/val/{track}.h5", "r") as f:
        old = np.asarray(f["v/chr21"], np.float64)
    o["core"] = {"finite": bool(np.isfinite(v).all()), "min": float(v.min()), "mean": float(v.mean()),
                 "max": float(v.max()),
                 "corr_log_with_stored_baseline": float(np.corrcoef(np.log1p(v), np.log1p(old))[0, 1])}
    good &= o["core"]["finite"] and o["core"]["min"] >= 0
    o["pass"] = bool(good)
    ok &= good
    out[V] = o
out["pass"] = bool(ok)
(S / "smoke_check.json").write_text(json.dumps(out, indent=1) + "\n")
print(json.dumps(out, indent=1))
print("SMOKE PASS" if ok else "SMOKE FAIL")
sys.exit(0 if ok else 1)
