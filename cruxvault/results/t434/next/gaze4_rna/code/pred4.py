"""gaze4: pilot-model predictions (NB n, mu) and truth on gene-tiled windows, on CPU.

Adapted from the third gaze's pred_dump.py (same Predictor, same hiding of the target, spec k=1, seed0 only).
Windows come from a JSON file {"L": L, "wins": {chrom: [start bins]}} written by wins4.py (tiles that hold gene loci).
  <out>/<track>.<chrom>.npz   mu float32, n float32, y uint16  [windows x L]
Run from /project/compbio-lab/mfa76/t434_iter/code with its PYTHONPATH.  --part k/n takes every n-th target.
"""
import argparse, json, sys, tempfile, time
from pathlib import Path
import numpy as np
import torch

from minicandi import contract as C
from minicandi import iterative as IT
from minicandi.predict import Predictor
from minicandi.dataset import tables_sha256
from tools.t434.iter_pilot import load


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True); ap.add_argument("--tables", required=True); ap.add_argument("--evalset", required=True)
    ap.add_argument("--out", required=True); ap.add_argument("--winfile", required=True); ap.add_argument("--chroms", required=True)
    ap.add_argument("--batch", type=int, default=16); ap.add_argument("--remap", default=""); ap.add_argument("--part", default="0/1")
    ap.add_argument("--limit", type=int, default=0)
    a = ap.parse_args()
    device = "cpu"
    torch.set_num_threads(int(__import__("os").environ.get("OMP_NUM_THREADS", "4")))
    ev = json.loads(Path(a.evalset).read_text()); ev["tables_sha256"] = tables_sha256(a.tables)
    tmp = Path(tempfile.mkdtemp()); evp = tmp / "evalset.json"; evp.write_text(json.dumps(ev))
    typical = IT.typical_cout(a.tables); spec = IT.parse_spec("k=1")
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    model, cfg = load(a.run, a.remap, device)
    p = Predictor(a.run, a.tables, evp, split="val", out=tmp / "o", model=model, config=cfg, device=device, log=lambda *m: None)
    W = json.loads(Path(a.winfile).read_text()); L = p.L; assert W["L"] == L, (W["L"], L)
    k, n = map(int, a.part.split("/")); t0 = time.time(); meta = []
    for ji, job in enumerate(p.jobs):
        row = p.ds.rows[job["target"]]; t = C.TRACK_INDEX[row["assay"]]
        meta.append({"track": job["track"], "assay": row["assay"], "cell": row["cell"], "target": row["measurement_id"], "n_inputs": len(job["inputs"])})
        if ji % n != k:
            continue
        for c in a.chroms.split(","):
            f = out / f"{job['track']}.{c}.npz"
            if f.exists():
                continue
            todo = W["wins"][c][: a.limit] if a.limit else W["wins"][c]
            mus, ns, ys = [], [], []
            for b0 in range(0, len(todo), a.batch):
                part = todo[b0:b0 + a.batch]
                with p._hidden_target(job):
                    batch = C.collate([p.ds.window(c, w, job["inputs"], [job["target"]]) for w in part])
                ys.append(np.stack([p.ds.read(job["target"], c, w, L) for w in part]))
                with torch.no_grad():
                    o = IT.FillIterator(model, spec, typical)(batch)
                mus.append(o["mu"][:, :, t].float().numpy()); ns.append(o["n"][:, :, t].float().numpy())
            tmpf = out / f"{job['track']}.{c}.tmp.npz"
            np.savez(tmpf, mu=np.concatenate(mus), n=np.concatenate(ns), y=np.minimum(np.concatenate(ys), 65535).astype(np.uint16))
            tmpf.rename(f)
            print(f"{job['track']} {c} {ji + 1}/{len(p.jobs)} windows={len(todo)} {time.time() - t0:.0f} s", flush=True)
    if k == 0:
        (out / "targets.json").write_text(json.dumps(meta, indent=1))
    print("DONE")


if __name__ == "__main__":
    sys.exit(main())
