"""Round-4 diagnosis of the covariate effects (t412 plan v6, chunk C24r5). CPU, chr21.

Writes the per-pair effect values of one synthetic set (the `qc2_effects.py score` pairs and
statistics, unchanged code) together with the setup of each pair (run type, read length, depth,
arm), and the setup of every real reference pair (from the real table rows), so each failing
effect can be split by run type and read length.

    python effects_diag.py --synthetic <set>/tables/synth --real <eic tables> \
        --features <h5> --exclude tools/t412/pefold_exclude.txt --out <dir> [--chroms chr21]

Outputs: <out>/syn_pair_values.tsv, <out>/real_pair_meta.tsv.
"""
from __future__ import annotations

import argparse
import csv
from pathlib import Path

from t412 import qc2_effects as QE

META = ("assay", "run_type", "read_length", "depth_reads", "lab")


def _meta(r: dict, pre: str) -> dict:
    return {f"{pre}_{k}": r.get(k, "") for k in META}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--synthetic", required=True)
    ap.add_argument("--real", required=True)
    ap.add_argument("--features", required=True)
    ap.add_argument("--exclude", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--chroms", default="chr21")
    ap.add_argument("--workers", type=int, default=1)
    a = ap.parse_args(argv)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    chroms = tuple(a.chroms.split(","))
    xids = QE._xids(a.exclude)

    rows = QE._load_rows(Path(a.real), xids)
    pairs = QE.real_pairs(rows, "train") + QE.real_pairs(rows, "val")
    cols = ("split", "key", "assay_class", "factor", "parent", "view") + \
        tuple(f"p_{k}" for k in META) + tuple(f"v_{k}" for k in META)
    with open(out / "real_pair_meta.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for cls, key, f, p, r in pairs:
            w.writerow({"split": r.get("in_eic"), "key": key, "assay_class": cls, "factor": f,
                        "parent": p["measurement_id"], "view": r["measurement_id"],
                        **_meta(p, "p"), **_meta(r, "v")})

    syn = Path(a.synthetic)
    spairs = QE.synthetic_pairs(QE._load_rows(syn, xids))
    vals = QE.compute_values(spairs, syn, a.features, chroms, a.workers)
    cols = ("key", "assay_class", "factor", "parent", "view") + \
        tuple(f"p_{k}" for k in META) + tuple(f"v_{k}" for k in META) + QE.STATS
    with open(out / "syn_pair_values.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for (cls, key, f, p, r), (_, _, d) in zip(spairs, vals):
            w.writerow({"key": key, "assay_class": cls, "factor": f,
                        "parent": p["measurement_id"], "view": r["measurement_id"],
                        **_meta(p, "p"), **_meta(r, "v"),
                        **{s: (f"{d[s]:.5g}" if QE._isfin(d[s]) else "nan") for s in QE.STATS}})
    print(f"real pairs {len(pairs)}, synthetic pairs {len(spairs)}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
