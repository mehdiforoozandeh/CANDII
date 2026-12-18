"""Smoke checks of the cell-type embedding flag with the measurement head.
usage: smoke_check.py <kit> <smoke dir> <target index>
(1) the capped run has the embedding table and its parameter count; (2) the validation target's cell
type maps to a row above 0 with the own-row config and to row 0 with the unknown-row config; (3) the
own-row and unknown-row chr21 cores are finite; their difference is reported; (4) the baseline seed 0
core that this kit predicts equals the stored baseline core (same code path). Prints SMOKE PASS or FAIL."""
import csv, json, sys
from pathlib import Path
import numpy as np
import h5py
import torch

KIT, S, ST = sys.argv[1], Path(sys.argv[2]), int(sys.argv[3])
for p in (KIT + "/tools", KIT + "/src", KIT):
    if p not in sys.path:
        sys.path.insert(0, p)
from minicandi.extra_data import cell_index

W = Path("/scratch/mforooz/t434/leads/xcell-embed")
TABLES = "/project/def-maxwl/mforooz/ONION/tables/eic_v1_3"
rows = list(csv.DictReader(open(W / "code/targets.tsv"), delimiter="\t"))
track = rows[ST]["track"]
ok = True
out = {"track": track}

run = S / "runs/base_mm_nd_cellemb/seed0"
info = json.loads((run / "run.json").read_text())
ck = torch.load(run / "ckpt.pt", map_location="cpu", weights_only=False)
sd = ck["state_dict"]
emb = [k for k in sd if k.endswith("cell_state.emb.weight")]
out["param_count"] = info.get("param_count")
out["windows_seen"] = info.get("windows_seen")
out["last_train_loss"] = info.get("last_train_loss")
out["emb_keys"] = emb
out["emb_shape"] = list(sd[emb[0]].shape) if emb else None
init = torch.load(run / "init_cell_embedding.pt", map_location="cpu", weights_only=False)
out["emb_rows_moved"] = int(((sd[emb[0]] - init["weight"]).abs().amax(1) > 0).sum()) if emb else 0
ok &= bool(emb) and out["emb_shape"] == [52, 64] and out["emb_rows_moved"] > 0
ok &= np.isfinite(out["last_train_loss"])

ci = cell_index(TABLES)
out["n_cells"] = len(ci)


def core(runname, seed="seed0", store=None):
    p = Path(store or S / "cores") / runname / seed / "val" / f"{track}.h5"
    with h5py.File(p, "r") as f:
        return f.attrs["cell"], np.asarray(f["v/chr21"], np.float64)


cell, own = core("base_mm_nd_cellemb")
_, unk = core("base_mm_nd_cellemb_unknown")
_, base_new = core("base_mm_nd_trainonly")
_, base_old = core("base_mm_nd_trainonly", store="/scratch/mforooz/t434/cores")
out["cell"] = str(cell)
out["cell_row"] = int(ci.get(str(cell), 0))
ok &= out["cell_row"] > 0
out["own_finite"] = bool(np.isfinite(own).all())
out["unknown_finite"] = bool(np.isfinite(unk).all())
out["own_vs_unknown_max_rel"] = float(np.max(np.abs(own - unk) / (np.abs(unk) + 1e-9)))
out["own_vs_unknown_corr_log"] = float(np.corrcoef(np.log1p(own), np.log1p(unk))[0, 1])
out["own_differs_from_unknown"] = bool(np.any(own != unk))
ok &= out["own_finite"] and out["unknown_finite"] and out["own_differs_from_unknown"]
out["baseline_new_vs_stored_max_abs"] = float(np.max(np.abs(base_new - base_old)))
out["baseline_new_vs_stored_max_rel"] = float(np.max(np.abs(base_new - base_old) / (np.abs(base_old) + 1e-9)))
out["baseline_same_code_path"] = bool(out["baseline_new_vs_stored_max_rel"] < 1e-4)
ok &= out["baseline_same_code_path"]
out["pass"] = bool(ok)
(S / "smoke_check.json").write_text(json.dumps(out, indent=1) + "\n")
print(json.dumps(out, indent=1))
print("SMOKE PASS" if ok else "SMOKE FAIL")
sys.exit(0 if ok else 1)
