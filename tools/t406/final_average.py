"""t406 E6: the leave-one-cell-out Average files of the final EIC model (train+val), and their role check.

Why: with `train_on_validation`, `OnionDataset.train_base` (the base view of each training track) is
taken over train and val rows. Cell C02 holds a train control (ENCSR828HXJ) and a val control
(ENCSR815BDB); the final dataset takes ENCSR815BDB as the base view, so the train-only
`eic_v1_3_average.h5` sums an id the final dataset may not average over (RoleError; Fir 9904239).
So the final model needs an Average built under its own config, and the blind pass needs one that
the blind tables accept under the same config.

    check   (kit venv) --kit K --tables T --config C --mode train|blind
            (--average A | --ids-from-tables T0) --out conflicts.tsv
            Every group, not stop-at-first: the summed ids (of A, or the ids `build` would sum from
            T0 under C) that the dataset (T, mode, C) does not count as a training base view
            (`bad`), and its base views that are not summed (`base_not_summed`, information only).
    build   (kit venv) --kit K --tables T --config C --out O [--drop ids,...]
            Without --drop: the kit's own `build_average_h5(T, O, C)`. With --drop: the same loop
            (float64 sum of counts x 1e6 / depth_reads of each base view, float32, chunks 4096,
            gzip) over the summed ids minus the dropped ones (as tools/t399/blind_average.py did).
    digest  (kit venv) --average A --out D.json   sha256 of every group's attrs and data, per chromosome.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

COLS = ("track", "n_summed", "n_bad", "bad", "n_base_not_summed", "base_not_summed")


def _kit(kit):
    sys.path.insert(0, str(Path(kit) / "tools"))


def _cfg(path, mode) -> dict:
    cfg = json.loads(Path(path).read_text())
    cfg["context_bins"] = 1
    cfg.pop("average_h5", None)          # the dataset must not read the file being checked
    if mode == "blind":
        cfg["allow_blind"] = True
    return cfg


def would_sum(tables, cfg) -> dict:
    """track -> ids that build_average_h5(tables, ., cfg) sums (its own selection rule)."""
    from minicandi.dataset import OnionDataset
    ds = OnionDataset(tables, "train", dict(cfg))
    out: dict = {}
    for (c, a), m in sorted(ds.train_base.items()):
        if ds.rows[m]["depth_reads"]:
            out.setdefault(a, []).append(m)
    return out


def summed_ids(average) -> dict:
    import h5py
    import numpy as np
    with h5py.File(average, "r") as f:
        return {t: [str(x) for x in np.atleast_1d(g.attrs["measurement_ids"])] for t, g in f.items()}


def cmd_check(a):
    _kit(a.kit)
    from minicandi.dataset import OnionDataset
    cfg = _cfg(a.config, a.mode)
    summed = summed_ids(a.average) if a.average else would_sum(a.ids_from_tables, _cfg(a.config, "train"))
    ds = OnionDataset(a.tables, a.mode, dict(cfg))
    src = set(ds.train_base.values())
    rows = []
    for t in sorted(summed):
        ids = summed[t]
        bad = sorted(set(ids) - src)
        nb = sorted(m for (c, tr), m in ds.train_base.items() if tr == t and m not in ids)
        rows.append({"track": t, "n_summed": len(ids), "n_bad": len(bad), "bad": ",".join(bad),
                     "n_base_not_summed": len(nb), "base_not_summed": ",".join(nb)})
    out = Path(a.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    with open(out, "w") as f:
        f.write("\t".join(COLS) + "\n")
        for r in rows:
            f.write("\t".join(str(r[k]) for k in COLS) + "\n")
    nbad = sum(r["n_bad"] for r in rows)
    print(f"{a.mode} {a.tables}: {len(rows)} groups, {nbad} bad ids in "
          f"{sum(r['n_bad'] > 0 for r in rows)} groups -> {out}", flush=True)
    return 0


def cmd_build(a):
    _kit(a.kit)
    import h5py
    import numpy as np
    from minicandi.dataset import OnionDataset, build_average_h5
    cfg = json.loads(Path(a.config).read_text())
    cfg.pop("average_h5", None)
    drop = {x for x in (a.drop or "").split(",") if x}
    out = Path(a.out)
    tmp = out.with_name(out.name + ".part")
    if not drop:
        build_average_h5(a.tables, tmp, cfg)
        tmp.replace(out)
        print(f"built {out} with the kit's build_average_h5", flush=True)
        return 0
    cfg.setdefault("context_bins", 1)
    ds = OnionDataset(a.tables, "train", cfg)
    per: dict = {}
    for (c, t), m in sorted(ds.train_base.items()):
        if ds.rows[m]["depth_reads"]:
            per.setdefault(t, []).append(m)
    allids = {m for v in per.values() for m in v}
    miss = sorted(drop - allids)
    if miss:
        raise SystemExit(f"--drop ids not summed: {miss}")
    tmp.parent.mkdir(parents=True, exist_ok=True)
    with h5py.File(tmp, "w") as f:
        for t, mids in per.items():
            mids = [m for m in mids if m not in drop]
            g = f.create_group(t)
            g.attrs["n_cells"] = len(mids)
            g.attrs["measurement_ids"] = np.asarray(mids, dtype=h5py.string_dtype())
            for chrom, nb in ds.n_bins.items():
                s = np.zeros(nb, np.float64)
                for k in range(0, nb, 1 << 20):
                    L = min(1 << 20, nb - k)
                    for m in mids:
                        s[k:k + L] += ds._rate(m, chrom, k, L)
                g.create_dataset(chrom, data=s.astype(np.float32), chunks=(min(4096, nb),),
                                 compression="gzip")
    tmp.replace(out)
    print(f"built {out}; dropped {sorted(drop)}", flush=True)
    return 0


def cmd_digest(a):
    import h5py
    import numpy as np
    res = {}
    with h5py.File(a.average, "r") as f:
        for t, g in f.items():
            h = hashlib.sha256()
            h.update(json.dumps({"n_cells": int(g.attrs["n_cells"]), "ids": [str(x) for x in
                     np.atleast_1d(g.attrs["measurement_ids"])]}).encode())
            for c in sorted(g):
                h.update(c.encode())
                h.update(np.ascontiguousarray(g[c][:]).tobytes())
            res[t] = h.hexdigest()
    Path(a.out).write_text(json.dumps(res, indent=1, sort_keys=True) + "\n")
    print(f"digest of {len(res)} groups -> {a.out}", flush=True)
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("check")
    for k in ("kit", "tables", "config", "out"):
        p.add_argument(f"--{k}", required=True)
    p.add_argument("--mode", choices=("train", "blind"), required=True)
    g = p.add_mutually_exclusive_group(required=True)
    g.add_argument("--average")
    g.add_argument("--ids-from-tables", dest="ids_from_tables")
    p = sub.add_parser("build")
    for k in ("kit", "tables", "config", "out"):
        p.add_argument(f"--{k}", required=True)
    p.add_argument("--drop", default="")
    p = sub.add_parser("digest")
    p.add_argument("--kit", default="")
    p.add_argument("--average", required=True)
    p.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    return {"check": cmd_check, "build": cmd_build, "digest": cmd_digest}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
