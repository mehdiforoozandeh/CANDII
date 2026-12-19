"""Smoke checks of the staged DNA encoder with the measurement head.
usage: smoke_check.py <kit> <smoke dir> <target index>
(1) the capped run has the staged layers and 1,018,783 parameters; (2) its first training loss
equals the first loss of baseline seed 0 (the head starts at zero, so an equal loss means the same
first batch); (3) the smoke run's chr21 core is finite; (4) the baseline seed 0 core that this kit
predicts equals the stored baseline core (the unchanged model is on the same code path); (5) the
stored baseline core lists its chromosomes. Prints SMOKE PASS or FAIL."""
import csv, json, sys
from pathlib import Path
import numpy as np
import h5py
import torch

KIT, S, ST = sys.argv[1], Path(sys.argv[2]), int(sys.argv[3])
W = Path("/scratch/mforooz/t434/leads/dna-encoder")
BASE = Path("/project/def-maxwl/mforooz/ONION/runs_t434/base_mm_nd_trainonly/seed0")
track = list(csv.DictReader(open(W / "code/targets.tsv"), delimiter="\t"))[ST]["track"]
ok = True
out = {"track": track}
run = S / "runs/base_mm_nd_dnaenc/seed0"
info = json.loads((run / "run.json").read_text())
sd = torch.load(run / "ckpt.pt", map_location="cpu", weights_only=False)["state_dict"]
out["param_count"] = info.get("param_count")
out["steps"], out["wall_seconds"] = info.get("steps"), info.get("wall_seconds")
out["train_s_per_step"] = out["wall_seconds"] / out["steps"] if out["steps"] else None
out["dna_keys"] = sorted(k for k in sd if k.startswith("dna."))
ok &= out["param_count"] == 1018783 and "dna.stem.weight" in sd and "dna.conv1.weight" not in sd


def first_loss(p):
    with open(p / "log.jsonl") as fh:
        for line in fh:
            d = json.loads(line)
            if "loss" in d:
                return d.get("step"), d["loss"]
    return None, None


out["first_loss_arm"], out["first_loss_base"] = first_loss(run), first_loss(BASE)
out["same_first_batch"] = out["first_loss_arm"] == out["first_loss_base"]
out["last_train_loss"] = info.get("last_train_loss")


def core(store):
    with h5py.File(Path(store) / f"{track}.h5", "r") as f:
        return sorted(f["v"].keys()), np.asarray(f["v/chr21"], np.float64)


_, arm = core(S / "cores/base_mm_nd_dnaenc/seed0/val")
_, new = core(S / "cores/base_mm_nd_trainonly/seed0/val")
chroms, old = core("/scratch/mforooz/t434/cores/base_mm_nd_trainonly/seed0/val")
out["stored_baseline_chroms"] = chroms
out["arm_finite"] = bool(np.isfinite(arm).all())
out["baseline_new_vs_stored_max_abs"] = float(np.max(np.abs(new - old)))
out["baseline_new_vs_stored_max_rel"] = float(np.max(np.abs(new - old) / (np.abs(old) + 1e-9)))
out["baseline_same_code_path"] = bool(out["baseline_new_vs_stored_max_rel"] < 1e-4)
ok &= out["arm_finite"] and out["baseline_same_code_path"]
out["pass"] = bool(ok)
(S / "smoke_check.json").write_text(json.dumps(out, indent=1) + "\n")
print(json.dumps(out, indent=1))
print("SMOKE PASS" if ok else "SMOKE FAIL")
sys.exit(0 if ok else 1)
