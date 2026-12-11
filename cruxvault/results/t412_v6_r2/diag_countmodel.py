"""Repair-B diagnosis for generator round 2 (t412 plan v6, chunk C24r2): per-track count-model
curves (noisefit.track_curve on chr21) of the real training reference tracks and of one
synthetic set, with each track's run type, so the round can see whether the count-model
failure follows the paired-end mate doubling (counts in steps of 2) or the signal.

    python diag_countmodel.py --data D --exclude X --reference countmodel_ref.json \
        --synthetic <tables dir> --set NAME --out diag_tracks.tsv [--workers 16]

Per track: run type, read length, depth, the share of grid points inside the assay's
reference band (`score_curve`), the Fano factor and zero fraction at the 16 grid points, and
the share of nonzero bins with an even count (near 0.5 or below for single-end coverage; well
above 0.5 when every fragment adds 2). Real rows: the reference's own rows (uniform, pooled
base, train, fold experiments removed), the eight high-weight assays.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "tools"))
from t412 import noisefit as NF  # noqa: E402
from t412 import realism as R  # noqa: E402

HW = ("DNase-seq", "H3K27ac", "H3K27me3", "H3K36me3", "H3K4me1", "H3K4me3", "H3K9me3",
      "chipseq-control")
_F: dict = {}


def _job(t):
    kind, r, path = t
    try:
        x = R.load_counts(str(path), _F["F"])
    except Exception as e:                      # noqa: BLE001
        return {"error": f"{r['measurement_id']}: {e}"}
    v = _F["F"]["valid"]
    c = NF.track_curve(x, v)
    ref = NF._ref_for(_F["ref"], r["assay"], r.get("assay_class", ""))
    frac, tot = NF.score_curve(c, {k: NF._arr(ref[k]) for k in
                                   ("fano_lo", "fano_hi", "zero_lo", "zero_hi")})
    xv = np.asarray(x)[v]
    nz = xv[xv > 0]
    row = {"set": kind, "measurement_id": r["measurement_id"], "assay": r["assay"],
           "run_type": r.get("run_type", ""), "read_length": r.get("read_length", ""),
           "depth_reads": r.get("depth_reads", ""), "frac_in": f"{frac:.3f}", "n_points": tot,
           "mean": f"{float(xv.mean()):.4f}",
           "even_share_nonzero": f"{float((nz % 2 == 0).mean()) if nz.size else float('nan'):.3f}"}
    for k in range(NF.K):
        row[f"fano{k:02d}"] = f"{c['fano'][k]:.3f}"
        row[f"zero{k:02d}"] = f"{c['zero'][k]:.4f}"
    return row


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", required=True)
    ap.add_argument("--exclude", required=True)
    ap.add_argument("--reference", required=True)
    ap.add_argument("--synthetic", required=True)
    ap.add_argument("--set", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--chroms", default="chr21")
    ap.add_argument("--workers", type=int, default=8)
    a = ap.parse_args(argv)
    import json
    _F["ref"] = json.load(open(a.reference))
    P = NF._paths(a.data)
    _F["F"] = R.load_features(P["features"], a.chroms.split(","))
    xids = NF._exclude_ids(a.exclude)
    from t412.covfx import common as CM
    real = [r for r in NF.uniform_rows(P["table"], xids)
            if not (r.get("arm_knob") or "").strip() and r.get("unit") == "pooled"
            and r.get("in_eic") == "train" and r["assay"] in HW]
    tables = Path(a.synthetic)
    syn = [r for r in R.read_tsv(tables / "measurements.tsv")
           if not (r.get("arm_knob") or "").strip() and r["assay"] in HW]
    tasks = ([("real", r, CM._strip(r["counts_path"])) for r in real]
             + [(a.set, r, R.counts_path(r, tables)) for r in syn])
    print(f"{len(real)} real, {len(syn)} synthetic tracks", flush=True)
    rows, err = [], []
    for i, o in enumerate(NF._pool_map(_job, tasks, a.workers)):
        (err if "error" in o else rows).append(o)
        if i % 50 == 0:
            print(f"track {i + 1}/{len(tasks)}", flush=True)
    cols = list(rows[0])
    with open(a.out, "w") as f:
        f.write("\t".join(cols) + "\n")
        for r in rows:
            f.write("\t".join(str(r[c]) for c in cols) + "\n")
    print(f"wrote {a.out}: {len(rows)} rows, {len(err)} errors {err[:3]}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
