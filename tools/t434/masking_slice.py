"""t434 masking round 2: a pilot copy of the training files with chr1, chr8 and chr21 and the halves.

    python masking_slice.py SLICE_ROOT_OLD FULL_ROOT NEW_ROOT [--chroms chr1,chr8,chr21] [--threads 12]

For every measurement folder under SLICE_ROOT_OLD/scratch/mforooz/onion/*/ (the chr1 pilot tree
of the iteration line), copies the datasets of the listed chromosomes of counts.h5, pr1.h5 and
pr2.h5 (when they exist) from the same folder under FULL_ROOT into NEW_ROOT, with their filters
and attributes (h5py copy). Also slices the cross-cell average file the same way and copies the
measurement-model track table. Skips a file that exists. Reads training-tree files only.
"""
import argparse
import shutil
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import h5py


def slice_file(src: Path, dst: Path, chroms) -> int:
    if dst.is_file():
        return 0
    dst.parent.mkdir(parents=True, exist_ok=True)
    tmp = dst.with_name(dst.name + ".part")
    with h5py.File(src, "r") as fi, h5py.File(tmp, "w") as fo:
        for k, v in fi.attrs.items():
            fo.attrs[k] = v

        def walk(gi, go):
            for name, obj in gi.items():
                if isinstance(obj, h5py.Group) and name not in chroms:
                    g2 = go.create_group(name)
                    for k, v in obj.attrs.items():
                        g2.attrs[k] = v
                    walk(obj, g2)
                elif name in chroms:
                    gi.copy(obj, go, name=name)
                elif isinstance(obj, h5py.Dataset) and not name.startswith("chr"):
                    gi.copy(obj, go, name=name)       # a non-chromosome dataset (metadata)
        walk(fi, fo)
    tmp.replace(dst)
    return 1


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("old"); ap.add_argument("full"); ap.add_argument("new")
    ap.add_argument("--chroms", default="chr1,chr8,chr21")
    ap.add_argument("--threads", type=int, default=12)
    a = ap.parse_args()
    chroms = set(a.chroms.split(","))
    old, full, new = Path(a.old), Path(a.full), Path(a.new)
    jobs = []
    for d in sorted((old / "scratch/mforooz/onion").glob("*/*")):
        rel = d.relative_to(old)
        for f in ("counts.h5", "pr1.h5", "pr2.h5"):
            if (full / rel / f).is_file():
                jobs.append((full / rel / f, new / rel / f))
    for f in sorted((old / "scratch/mforooz/t434/aux").glob("*.h5")):
        rel = f.relative_to(old)
        jobs.append((full / rel, new / rel))
    with ThreadPoolExecutor(a.threads) as pool:
        n = sum(pool.map(lambda j: slice_file(j[0], j[1], chroms), jobs))
    for f in (old / "scratch/mforooz/t434/final/runs").glob("*"):
        dst = new / f.relative_to(old)
        dst.parent.mkdir(parents=True, exist_ok=True)
        if not dst.exists():
            shutil.copyfile(f, dst)
    print(f"files {len(jobs)} written {n}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
