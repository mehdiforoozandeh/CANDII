#!/usr/bin/env python3
"""t399: the Average file of the blind pass on extension counts.

    python tools/t399/blind_average.py track --tables <eic_v1_3> --config <train config.json>
        --average <eic_v1_3_average.h5> --track DNase-seq --drop <ids,...> --out <track.h5>   (Fir)
    python tools/t399/blind_average.py assemble --average <eic_v1_3_average.h5>
        --track-h5 <track.h5> --out <blind average.h5>                                         (Nibi)

Why: the blind tables (eic_v1_2_blind) make the paired-end base view the training view of 9
DNase-seq cells whose single-end view eic_v1_3_average.h5 sums, so `OnionDataset.average` refuses
the file (RoleError; the same guard stopped the t390 probe, its decision D22). Every other track
passes (all 37 groups checked on the blind tables). The extension counts of the 9 paired-end views
are not built (6 of 9 need nearline restores), so the DNase-seq group is rebuilt over the 25
other cells, i.e. the 9 cells leave the DNase-seq sum; every other group is copied unchanged.

`track`: the group rebuilt exactly as `minicandi.dataset.build_average_h5` builds it (float64
sum of counts x 1e6 / depth_reads of each kept cell's base view, stored float32, chunks 4096,
gzip), over the group's `measurement_ids` minus `--drop`. Checks that every dropped id is summed.
`assemble`: a copy of the average with that group replaced; provenance json beside it.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import shutil
import sys
import time
from pathlib import Path

import h5py
import numpy as np

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 24), b""):
            h.update(b)
    return h.hexdigest()


def track(a) -> int:
    from minicandi.dataset import OnionDataset
    cfg = json.loads(Path(a.config).read_text())
    cfg["context_bins"] = 1
    cfg.pop("average_h5", None)
    ds = OnionDataset(a.tables, "train", cfg)
    drop = [x for x in a.drop.split(",") if x]
    with h5py.File(a.average) as f:
        g = f[a.track]
        ids = [str(x) for x in np.atleast_1d(g.attrs["measurement_ids"])]
        assert int(g.attrs["n_cells"]) == len(ids)
    miss = sorted(set(drop) - set(ids))
    if miss:
        raise SystemExit(f"not summed in {a.track}: {miss}")
    keep = [m for m in ids if m not in drop]
    out = Path(a.out)
    tmp = out.with_name(out.name + ".tmp")
    with h5py.File(tmp, "w") as f:
        g = f.create_group(a.track)
        g.attrs["n_cells"] = len(keep)
        g.attrs["measurement_ids"] = np.asarray(keep, dtype=h5py.string_dtype())
        for chrom, nb in ds.n_bins.items():
            s = np.zeros(nb, np.float64)
            for k in range(0, nb, 1 << 20):
                L = min(1 << 20, nb - k)
                for m in keep:
                    s[k:k + L] += ds._rate(m, chrom, k, L)
            g.create_dataset(chrom, data=s.astype(np.float32), chunks=(min(4096, nb),),
                             compression="gzip")
            print(chrom, flush=True)
    # check on chr21: kept sum + dropped sum = the stored group, to float32 rounding
    nb = ds.n_bins["chr21"]
    d = np.zeros(nb, np.float64)
    for m in drop:
        d += ds._rate(m, "chr21", 0, nb)
    with h5py.File(tmp) as fn, h5py.File(a.average) as fo:
        new = fn[a.track]["chr21"][()].astype(np.float64)
        old = fo[a.track]["chr21"][()].astype(np.float64)
    err = float(np.max(np.abs(new + d - old) / np.maximum(np.abs(old), 1.0)))
    print(f"chr21 check: max relative |kept + dropped - stored| = {err:.3g}", flush=True)
    if err > 1e-5:
        raise SystemExit(f"chr21 check failed: {err}")
    tmp.rename(out)
    prov = {"tool": "tools/t399/blind_average.py track", "track": a.track, "tables": a.tables,
            "config": a.config, "average": a.average, "dropped": drop, "kept": len(keep),
            "created_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "chr21_check_max_rel_err": err, "sha256": sha256(out)}
    Path(str(out) + ".json").write_text(json.dumps(prov, indent=1) + "\n")
    print(json.dumps(prov))
    return 0


def assemble(a) -> int:
    out = Path(a.out)
    if out.exists():
        raise SystemExit(f"{out} exists")
    tmp = out.with_name(out.name + ".tmp")
    shutil.copyfile(a.average, tmp)
    with h5py.File(a.track_h5) as src, h5py.File(tmp, "r+") as dst:
        (name,) = list(src)
        del dst[name]
        src.copy(src[name], dst, name=name)
        groups = sorted(dst)
    tmp.rename(out)
    prov = {"tool": "tools/t399/blind_average.py assemble", "average": a.average,
            "average_sha256": sha256(a.average), "track_h5": a.track_h5,
            "track_sha256": sha256(a.track_h5), "replaced": name, "groups": len(groups),
            "created_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "sha256": sha256(out)}
    Path(str(out) + ".json").write_text(json.dumps(prov, indent=1) + "\n")
    print(json.dumps(prov))
    return 0


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = p.add_subparsers(dest="cmd", required=True)
    t = sub.add_parser("track")
    for k in ("tables", "config", "average", "track", "drop", "out"):
        t.add_argument(f"--{k}", required=True)
    s = sub.add_parser("assemble")
    for k in ("average", "track-h5", "out"):
        s.add_argument(f"--{k}", required=True)
    a = p.parse_args(argv)
    return track(a) if a.cmd == "track" else assemble(a)


if __name__ == "__main__":
    sys.exit(main())
