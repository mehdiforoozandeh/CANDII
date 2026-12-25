"""gaze3: dump the pilot model's predictions (NB n, mu) and the truth on random windows.

Adapted from tools/t434/iter_pilot.py (same Predictor, same hiding of the target, spec k=1).
For every validation leave-one-assay-out target and each chromosome: the same seeded random
windows (never a prefix; chr21 from bin 400,000). Output per run seed:
  <out>/<seed>/windows.json                 {chrom: [start bins]}
  <out>/<seed>/<track>.<chrom>.npz          mu float32, n float32, y uint16  [windows x L]
Run from /project/compbio-lab/mfa76/t434_iter/code with its PYTHONPATH.
"""
import argparse, json, sys, tempfile, time
from pathlib import Path
import numpy as np
import torch

from minicandi import contract as C
from minicandi import iterative as IT
from minicandi.predict import Predictor, tiles
from minicandi.dataset import tables_sha256
from tools.t434.iter_pilot import load


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--runs", required=True)
    ap.add_argument("--tables", required=True)
    ap.add_argument("--evalset", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--chroms", default="chr8,chr21,chr10,chr19")
    ap.add_argument("--windows", type=int, default=700)
    ap.add_argument("--batch", type=int, default=32)
    ap.add_argument("--remap", default="")
    a = ap.parse_args()
    device = "cuda" if torch.cuda.is_available() else "cpu"
    ev = json.loads(Path(a.evalset).read_text())
    ev["tables_sha256"] = tables_sha256(a.tables)
    tmp = Path(tempfile.mkdtemp())
    evp = tmp / "evalset.json"
    evp.write_text(json.dumps(ev))
    typical = IT.typical_cout(a.tables)
    spec = IT.parse_spec("k=1")
    for run in a.runs.split(","):
        seed = Path(run).name
        out = Path(a.out) / seed
        out.mkdir(parents=True, exist_ok=True)
        model, cfg = load(run, a.remap, device)
        assert not hasattr(model, "sc_in")
        p = Predictor(run, a.tables, evp, split="val", out=tmp / ("o" + seed), model=model,
                      config=cfg, device=device, log=lambda *m: None)
        L = p.L
        rng = np.random.default_rng(20261225)
        wins = {}
        for c in a.chroms.split(","):
            lo = 400_000 if c == "chr21" else 0
            starts = [w for w, _, _ in tiles(p.ds.n_bins[c], L, L) if w >= lo]
            wins[c] = sorted(int(w) for w in rng.choice(starts, size=min(a.windows, len(starts)),
                                                         replace=False))
        (out / "windows.json").write_text(json.dumps({"L": L, "wins": wins}))
        t0 = time.time()
        meta = []
        for ji, job in enumerate(p.jobs):
            row = p.ds.rows[job["target"]]
            t = C.TRACK_INDEX[row["assay"]]
            meta.append({"track": job["track"], "assay": row["assay"], "cell": row["cell"],
                         "target": row["measurement_id"], "n_inputs": len(job["inputs"])})
            for c in wins:
                f = out / f"{job['track']}.{c}.npz"
                if f.exists():
                    continue
                mus, ns, ys = [], [], []
                todo = wins[c]
                for b0 in range(0, len(todo), a.batch):
                    part = todo[b0:b0 + a.batch]
                    with p._hidden_target(job):
                        batch = C.collate([p.ds.window(c, w, job["inputs"], [job["target"]])
                                           for w in part])
                    ys.append(np.stack([p.ds.read(job["target"], c, w, L) for w in part]))
                    b = {k: (v.to(device) if torch.is_tensor(v) else v) for k, v in batch.items()}
                    with torch.no_grad():
                        o = IT.FillIterator(model, spec, typical).to(device)(b)
                    mus.append(o["mu"][:, :, t].float().cpu().numpy())
                    ns.append(o["n"][:, :, t].float().cpu().numpy())
                tmpf = out / f"{job['track']}.{c}.tmp.npz"
                np.savez(tmpf, mu=np.concatenate(mus), n=np.concatenate(ns),
                         y=np.minimum(np.concatenate(ys), 65535).astype(np.uint16))
                tmpf.rename(f)
            print(f"{seed} {job['track']} {ji + 1}/{len(p.jobs)} {time.time() - t0:.0f} s", flush=True)
            (out / "targets.json").write_text(json.dumps(meta, indent=1))
    print("DONE")


if __name__ == "__main__":
    sys.exit(main())
