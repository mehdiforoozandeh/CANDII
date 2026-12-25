"""gaze3: read the pilot model's dumped predictions for one target and chromosome."""
import json, os
import numpy as np
import g3

_IDX = None


def model_pred(i, chrom):
    global _IDX
    if _IDX is None:
        _IDX = g3.index()
    r = _IDX[i]; mus = []
    for seed in os.environ.get("G3_SEEDS", "seed0,seed1").split(","):
        f = g3.PRED / seed / f"{r['eic_track']}.{chrom}.npz"
        if f.exists():
            mus.append(np.load(f)["mu"])
    if not mus:
        return None
    w = json.loads((g3.PRED / "seed0" / "windows.json").read_text())
    st = np.array(w["wins"][chrom])
    pos = (st[:, None] + np.arange(w["L"])[None]).ravel()
    return pos, np.mean(mus, 0).ravel(), len(mus)
