"""Round 8 diagnosis (t412 plan v6, chunk C24r8), before any generator change. CPU only; run on
Solar by diag_job.sh. Reuses the round-7 diagnosis functions (../t412_v6_r7/diag.py) and the
scorer's own pairing (tools/t412/qc2_effects.py, unchanged).

  python diag_r8.py --real <real tables> --features <h5> --exclude <pefold list>
      --reference <effects_ref.json> --synthetic <set tables> [...] --out diag_r8.json

Writes one small json:
  meta           every real uniform-layer knob pair (train and val): split, key, class, parent and
                 view ids, parent run type and read length, PBC1, PBC2, NRF, depth of both.
  shares         per source (real_train, real_val, each synthetic set), class and key (nodedup,
                 mapq0): the median over pairs of the extra-read share per GC decile and per
                 mappability stratum, (W_b / P_b - 1) / (q - 1) (ratio of sums, no pseudocount),
                 and the median share of view reads in bins where the parent is zero.
  runtype_score  per synthetic set: failing statistics of `score_values` for all pairs, pairs with
                 a single-end parent and pairs with a paired-end parent.
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import multiprocessing as mp
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
TOOLS = HERE.parents[2] / "tools"
sys.path.insert(0, str(TOOLS))
from t412 import qc2_effects as QE  # noqa: E402
from t412 import realism as RZ  # noqa: E402

_spec = importlib.util.spec_from_file_location("diag_r7", HERE.parent / "t412_v6_r7" / "diag.py")
DG = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(DG)

KEYS = ("nodedup", "mapq0")
META = ("pbc1", "pbc2", "nrf", "depth_reads", "run_type", "read_length")


def meta_rows(rows: list) -> list:
    out = []
    for split in ("train", "val"):
        for cls, key, f, p, r in QE.real_pairs(rows, split):
            out.append({"split": split, "key": key, "class": cls,
                        "parent": p["measurement_id"], "view": r["measurement_id"],
                        **{f"p_{k}": p.get(k, "") for k in META},
                        **{f"v_{k}": r.get(k, "") for k in META}})
    return out


def _work(task):
    src, split = task[0], task[-1]
    b = DG._bins_work(task[:-1])
    if b is None:
        return None
    b["split"] = split
    return b


def shares(real_rows, real_root, syn_sets, xids, workers) -> dict:
    tasks = []
    for split in ("train", "val"):
        for cls, key, f, p, r in QE.real_pairs(real_rows, split):
            if key in KEYS:
                tasks.append((f"real_{split}", cls, key, RZ.counts_path(p, real_root),
                              RZ.counts_path(r, real_root), split))
    for syn in syn_sets:
        rows = QE._load_rows(syn, xids)
        for cls, key, f, p, r in QE.synthetic_pairs(rows):
            if key in KEYS:
                tasks.append((syn.parent.parent.name, cls, key, RZ.counts_path(p, syn),
                              RZ.counts_path(r, syn), ""))
    with mp.get_context("fork").Pool(workers) as pool:
        res = [x for x in pool.map(_work, tasks, chunksize=1) if x]
    g = defaultdict(lambda: {"gc": [], "map": [], "zero": []})
    for b in res:
        q1 = b["q"] - 1.0
        if q1 <= 1e-6:
            continue
        e = g[(b["src"], b["class"], b["key"])]
        e["gc"].append([np.nan if x is None else x / q1 for x in b["gc_excess"]])
        e["map"].append([np.nan if x is None else x / q1 for x in b["map_excess"]])
        e["zero"].append(b["zero_share_view"])
    out = defaultdict(dict)
    for (src, cls, key), e in sorted(g.items()):
        out[src][f"{key}|{cls}"] = {
            "n": len(e["gc"]),
            "gc": [round(float(x), 5) for x in np.nanmedian(np.array(e["gc"]), 0)],
            "map": [round(float(x), 5) for x in np.nanmedian(np.array(e["map"]), 0)],
            "zero_share_view": round(float(np.median(e["zero"])), 6)}
    return dict(out)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--real", required=True)
    ap.add_argument("--features", required=True)
    ap.add_argument("--exclude", required=True)
    ap.add_argument("--reference", required=True)
    ap.add_argument("--synthetic", nargs="+", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--chroms", default="chr21")
    ap.add_argument("--workers", type=int, default=8)
    a = ap.parse_args(argv)
    chroms = tuple(a.chroms.split(","))
    real = Path(a.real)
    xids = QE._xids(a.exclude)
    rows = [r for r in RZ.read_tsv(real / "measurements.tsv") if not RZ.excluded(r, xids)]
    doc = {"meta": meta_rows(rows)}
    print("meta", len(doc["meta"]), flush=True)
    DG._F.update(RZ.load_features(a.features, chroms))
    syn = [Path(s) for s in a.synthetic]
    doc["shares"] = shares(rows, real, syn, xids, a.workers)
    print("shares done", flush=True)
    ref = json.loads(Path(a.reference).read_text())
    doc["runtype_score"] = {}
    for s in syn:
        full = DG.runtype_score(s, ref, xids, a.features, chroms, a.workers)
        doc["runtype_score"][s.parent.parent.name] = full
        print("runtype score done", s, flush=True)
    Path(a.out).write_text(json.dumps(doc, indent=1, sort_keys=True) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
