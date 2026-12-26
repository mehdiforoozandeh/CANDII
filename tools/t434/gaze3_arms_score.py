"""t434 gaze3 arms: score one pilot run under three input conditions (proxy eval; exploration only).

    python -m tools.t434.gaze3_arms_score --run RUN --tables T --evalset E --out OUT.json \
        --gcclass chr21_gcclass.npy [--chrom chr21] [--windows 96]

For every validation leave-one-assay-out target, the same seeded random windows as
tools/t434/iter_pilot.py (never a prefix) are predicted under each condition:
  full   the inputs of the evaluation set
  thin3  at most 3 of those inputs: the sorted input list, and when it is longer than 3, a draw of
         3 without replacement from numpy default_rng([20261225, crc32(target id)]); the control
         track is a candidate like any other input
  none   no same-cell input
The cross-cell average, the DNA and the covariates are as the run's config says in every condition.
Per (condition, target): NB negative log-likelihood over all bins (as iter_pilot.py), and on the
valid bins of each GC class (--gcclass: 0, 1, 2 = 1 kb GC below 0.40, 0.40 to 0.52, above) the bin
count, the observed counts and the predicted means. GC tilt = log(obs/pred) in class 2 minus class 0.
"""
from __future__ import annotations

import argparse
import json
import sys
import tempfile
import time
import zlib
from pathlib import Path

import numpy as np
import torch

ROOT = Path(__file__).resolve().parents[2]
for _p in (ROOT / "tools", ROOT):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

from minicandi import contract as C  # noqa: E402
from minicandi import iterative as IT  # noqa: E402
from minicandi.dataset import tables_sha256  # noqa: E402
from minicandi.predict import Predictor, tiles  # noqa: E402
from t434.iter_pilot import load, nb_nll  # noqa: E402

CONDS = ("full", "thin3", "none")


def thin3(target: str, inputs: list) -> list:
    s = sorted(inputs)
    if len(s) <= 3:
        return s
    rng = np.random.default_rng([20261225, zlib.crc32(target.encode())])
    return [s[i] for i in sorted(rng.choice(len(s), 3, replace=False))]


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True); ap.add_argument("--tables", required=True)
    ap.add_argument("--evalset", required=True); ap.add_argument("--out", required=True)
    ap.add_argument("--gcclass", required=True); ap.add_argument("--chrom", default="chr21")
    ap.add_argument("--windows", type=int, default=96); ap.add_argument("--batch", type=int, default=16)
    a = ap.parse_args(argv)
    device = "cuda" if torch.cuda.is_available() else "cpu"
    ev = json.loads(Path(a.evalset).read_text()); ev["tables_sha256"] = tables_sha256(a.tables)
    tmp = Path(tempfile.mkdtemp()); evp = tmp / "evalset.json"; evp.write_text(json.dumps(ev))
    typical = IT.typical_cout(a.tables); spec = IT.parse_spec("k=1")
    model, cfg = load(a.run, "", device)
    p = Predictor(a.run, a.tables, evp, split="val", out=tmp / "o", model=model, config=cfg,
                  device=device, log=lambda *m: None)
    L, c = p.L, a.chrom
    rng = np.random.default_rng(20261222)
    starts = [w for w, _, _ in tiles(p.ds.n_bins[c], L, L)]
    wins = sorted(int(w) for w in rng.choice(starts, size=min(a.windows, len(starts)), replace=False))
    gcc = np.load(a.gcclass)
    pos = np.array(wins)[:, None] + np.arange(L)[None]
    cls = np.where(pos < len(gcc), gcc[np.minimum(pos, len(gcc) - 1)], 3)
    rows, t0, out = [], time.time(), Path(a.out)
    for ji, job in enumerate(p.jobs):
        row = p.ds.rows[job["target"]]; t = C.TRACK_INDEX[row["assay"]]
        y = np.stack([p.ds.read(job["target"], c, w, L) for w in wins]).astype(np.float64)
        sets = {"full": list(job["inputs"]), "thin3": thin3(job["target"], list(job["inputs"])), "none": []}
        for cond in CONDS:
            ns, mus = [], []
            for b0 in range(0, len(wins), a.batch):
                with p._hidden_target(job):
                    batch = C.collate([p.ds.window(c, w, sets[cond], [job["target"]]) for w in wins[b0:b0 + a.batch]])
                b = {k: (v.to(device) if torch.is_tensor(v) else v) for k, v in batch.items()}
                with torch.no_grad():
                    o = IT.FillIterator(model, spec, typical).to(device)(b)
                ns.append(o["n"][:, :, t].double().cpu().numpy()); mus.append(o["mu"][:, :, t].double().cpu().numpy())
            n, mu = np.concatenate(ns), np.concatenate(mus)
            rows.append({"cond": cond, "track": job["track"], "target": job["target"], "assay": row["assay"],
                         "cell": row["cell"], "lab": row["lab"], "n_inputs": len(sets[cond]),
                         "input_assays": [p.ds.rows[m]["assay"] for m in sets[cond]],
                         "nll": nb_nll(n.ravel(), mu.ravel(), y.ravel()),
                         "gc": [[int((cls == k).sum()), float(y[cls == k].sum()), float(mu[cls == k].sum())] for k in range(3)]})
        print(f"{job['track']} {ji + 1}/{len(p.jobs)} {time.time() - t0:.0f} s", flush=True)
        tmpf = out.with_suffix(".tmp")
        tmpf.write_text(json.dumps({"args": vars(a), "run": a.run, "rows": rows}, indent=1)); tmpf.replace(out)
    for cond in CONDS:
        print(cond, "mean nll %.4f" % np.mean([r["nll"] for r in rows if r["cond"] == cond]), flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
