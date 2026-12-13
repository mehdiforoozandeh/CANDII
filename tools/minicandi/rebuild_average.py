"""t401: rebuild a leave-one-cell-out average file (`average_h5`) on another tables version.

    python tools/minicandi/rebuild_average.py build --reference <average.h5> --tables <dir> --out <h5>
    python tools/minicandi/rebuild_average.py gate --reference <average.h5> --tables <its tables> --out <h5>
    python tools/minicandi/rebuild_average.py compare <a.h5> <b.h5>

`build` keeps every track's `measurement_ids` and `n_cells` from `--reference` and recomputes the
per-chromosome sums from the counts of `--tables`, with the arithmetic of
`dataset.build_average_h5`: float64 sums of counts x 1e6 / depth_reads over 1 Mi-bin chunks, in the
stored id order, written as float32 in chunks of 4096 bins. A listed id with no row or no depth
raises. Run on the reference's own tables, `build` must reproduce the reference bit for bit; that
is the gate before the file is built on new tables (eic_v1_3, ENCODE-convention counts).

`compare` prints per track the number of differing values and exits 1 if any value or attribute
differs.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import h5py
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from minicandi.dataset import OnionDataset  # noqa: E402

STEP = 1 << 20


def _ids(attr) -> list[str]:
    return [x.decode() if isinstance(x, bytes) else str(x) for x in np.atleast_1d(attr)]


def build(reference, tables, out) -> Path:
    ds = OnionDataset(tables, "train", {"context_bins": 1})
    out = Path(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    with h5py.File(reference, "r") as fr, h5py.File(out, "w") as fo:
        for track, gr in fr.items():
            mids = _ids(gr.attrs["measurement_ids"])
            missing = [m for m in mids if m not in ds.rows]
            if missing:
                raise KeyError(f"track {track}: {missing} not in {tables}/measurements.tsv")
            go = fo.create_group(track)
            go.attrs["n_cells"] = gr.attrs["n_cells"]
            go.attrs["measurement_ids"] = np.asarray(mids, dtype=h5py.string_dtype())
            for chrom in gr.keys():
                nb = int(gr[chrom].shape[0])
                s = np.zeros(nb, np.float64)
                for k in range(0, nb, STEP):
                    L = min(STEP, nb - k)
                    for m in mids:
                        r = ds._rate(m, chrom, k, L)
                        if r is None:
                            raise ValueError(f"track {track}: {m} has no depth_reads")
                        s[k:k + L] += r
                go.create_dataset(chrom, data=s.astype(np.float32),
                                  chunks=(min(4096, nb),), compression="gzip")
            print(f"[rebuild_average] {track}: {len(mids)} ids", flush=True)
    return out


def compare(a, b) -> int:
    bad = 0
    with h5py.File(a, "r") as fa, h5py.File(b, "r") as fb:
        if sorted(fa.keys()) != sorted(fb.keys()):
            print("track sets differ")
            return 1
        for t in fa:
            ga, gb = fa[t], fb[t]
            if (_ids(ga.attrs["measurement_ids"]) != _ids(gb.attrs["measurement_ids"])
                    or int(ga.attrs["n_cells"]) != int(gb.attrs["n_cells"])
                    or sorted(ga.keys()) != sorted(gb.keys())):
                print(f"{t}: attributes or chromosomes differ")
                bad += 1
                continue
            n = sum(int(np.count_nonzero(ga[c][:] != gb[c][:])) for c in ga)
            print(f"{t}: {n} differing values")
            bad += n > 0
    return 1 if bad else 0


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = p.add_subparsers(dest="cmd", required=True)
    b = sub.add_parser("build")
    b.add_argument("--reference", required=True)
    b.add_argument("--tables", required=True)
    b.add_argument("--out", required=True)
    g = sub.add_parser("gate", help="build on the reference's own tables, then compare")
    g.add_argument("--reference", required=True)
    g.add_argument("--tables", required=True)
    g.add_argument("--out", required=True)
    c = sub.add_parser("compare")
    c.add_argument("a")
    c.add_argument("b")
    a = p.parse_args(argv)
    if a.cmd in ("build", "gate"):
        print(f"[rebuild_average] wrote {build(a.reference, a.tables, a.out)}")
        if a.cmd == "build":
            return 0
        rc = compare(a.reference, a.out)
        print(f"[rebuild_average] gate {'PASSED' if rc == 0 else 'FAILED'}")
        return rc
    return compare(a.a, a.b)


if __name__ == "__main__":
    sys.exit(main())
