"""t403 -- an average file for a patched tables version: recompute the tracks that sum a rebuilt
row, copy every other track.

    python patch_average.py --reference <average.h5> --tables <tables> --tracks H3K4me3,... \\
        (--out <new.h5> | --check) [--read-start-store <root> [<root> ...]]

The average files (`minicandi.dataset.build_average_h5`, read-count and extension counts;
`minicandi.rs_dataset.build_average_h5`, read starts) hold per track the sum over a set of
measurements of counts x 1e6 / depth_reads, one float32 dataset per chromosome ([n_bins] or
[n_bins, 2] for read starts), with the set in the group attrs `measurement_ids` and `n_cells`.

For each listed track this tool keeps the reference's set, attrs and chromosome grid, and sums
again, by the builders' rule (float64 in `measurement_ids` order, then float32), with each id's
counts and `depth_reads` from `--tables`: the counts file of the row's `counts_path` (`h5:`), or
under `--read-start-store` the row's `starts.h5` (several roots resolved per row as in
`rs_dataset.StoreResolver`). Every other track is copied as is (h5py group copy). A listed id
that is not a row of `--tables` raises.

`--check` writes nothing: it recomputes the listed tracks and asserts they equal the reference
bit for bit. Run it with the reference's own tables to show the rule reproduces the file.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import h5py
import numpy as np

TOOLS = Path(__file__).resolve().parents[1]
if str(TOOLS) not in sys.path:
    sys.path.insert(0, str(TOOLS))

from minicandi.dataset import read_tsv  # noqa: E402

STEP = 1 << 20


def _ids(attr) -> list[str]:
    return [x.decode() if isinstance(x, bytes) else str(x) for x in np.atleast_1d(attr)]


def source_files(mids, rows, rs_roots=None) -> dict:
    """{id: counts file} of the listed ids."""
    missing = [m for m in mids if m not in rows]
    if missing:
        raise KeyError(f"not rows of the tables: {missing}")
    if rs_roots:
        from minicandi.rs_dataset import STORE_FILES, StoreResolver
        res = StoreResolver(rs_roots, rows)
        return {m: res.dir(m) / STORE_FILES["counts"] for m in mids}
    out = {}
    for m in mids:
        p = rows[m]["counts_path"]
        if not p.startswith("h5:"):
            raise ValueError(f"{m}: counts_path {p!r} is not h5:")
        out[m] = Path(p[3:])
    return out


def track_sums(group, rows, rs_roots=None):
    """Yield (chrom, float32 array) of one track, summed again (module doc)."""
    mids = _ids(group.attrs["measurement_ids"])
    depth = {m: float(rows[m]["depth_reads"] or 0) for m in mids if m in rows}
    files = source_files(mids, rows, rs_roots)
    bad = [m for m in mids if depth.get(m, 0) <= 0]
    if bad:
        raise ValueError(f"no depth_reads: {bad}")
    handles = {m: h5py.File(p, "r") for m, p in files.items()}
    try:
        for chrom in group.keys():
            shape = group[chrom].shape
            s = np.zeros(shape, np.float64)
            for m in mids:
                ds = handles[m][chrom]
                n = min(shape[0], int(ds.shape[0]))
                for k in range(0, n, STEP):
                    e = min(k + STEP, n)
                    s[k:e] += ds[k:e].astype(np.float64) * (1e6 / depth[m])
            yield chrom, s.astype(np.float32)
    finally:
        for h in handles.values():
            h.close()


def run(reference, tables, tracks, out=None, rs_roots=None) -> dict:
    rows = {r["measurement_id"]: r for r in read_tsv(Path(tables) / "measurements.tsv")}
    report = {}
    with h5py.File(reference, "r") as fr:
        unknown = [t for t in tracks if t not in fr]
        if unknown:
            raise SystemExit(f"tracks not in {reference}: {unknown}")
        if out is None:                                       # --check
            for t in tracks:
                diff = [c for c, a in track_sums(fr[t], rows, rs_roots)
                        if not np.array_equal(a, fr[t][c][:])]
                report[t] = diff
                print(f"[patch_average] check {t}: "
                      f"{'bit-identical' if not diff else 'DIFFERS on ' + ','.join(diff)}")
            return report
        out = Path(out)
        if out.exists():
            raise SystemExit(f"{out} exists")
        tmp = out.with_name(out.name + ".part")
        with h5py.File(tmp, "w") as fo:
            for k, v in fr.attrs.items():
                fo.attrs[k] = v
            fo.attrs["patched_from"] = str(reference)
            fo.attrs["patched_tables"] = str(tables)
            fo.attrs["patched_tracks"] = np.asarray(tracks, dtype=h5py.string_dtype())
            for t in fr.keys():
                if t not in tracks:
                    fr.copy(fr[t], fo, name=t)
                    continue
                g = fo.create_group(t)
                for k, v in fr[t].attrs.items():
                    g.attrs[k] = v
                n_changed = 0
                for chrom, a in track_sums(fr[t], rows, rs_roots):
                    ref = fr[t][chrom]
                    n_changed += int(np.count_nonzero(a != ref[:]))
                    g.create_dataset(chrom, data=a, chunks=ref.chunks, compression=ref.compression,
                                     compression_opts=ref.compression_opts, shuffle=ref.shuffle)
                report[t] = n_changed
                print(f"[patch_average] {t}: {n_changed} bins differ from the reference")
        tmp.rename(out)
    return report


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--reference", required=True)
    ap.add_argument("--tables", required=True)
    ap.add_argument("--tracks", required=True, help="comma-separated track names")
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--out")
    g.add_argument("--check", action="store_true")
    ap.add_argument("--read-start-store", nargs="+")
    a = ap.parse_args(argv)
    tracks = [t for t in a.tracks.split(",") if t]
    rep = run(a.reference, a.tables, tracks, None if a.check else a.out, a.read_start_store)
    if a.check and any(rep.values()):
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
