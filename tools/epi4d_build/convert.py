"""Epi4D production converter (BUILD_PLAN.md step D1): one ChIP-Atlas bigWig -> one count track.

    python convert.py IN.bw OUT.npz --assay H3K27ac --layout PE --read-length 101 --d 250 \
        --mask-dir REF/masks [--mode chip] [--chroms chr1,...,chrX]

The frozen recipe of METHODS.md section 3 (revision of 2026-12-19), applied exactly as
`conversion_check/scripts/build_pair.py` builds track 3 (`t3_localp1_assay`) with the flags of
`matefix_pair.sbatch` (`--variants center,random,localp1 --knee-span --mate-aware --mapq-mask-dir`):
  1. N = 1e6 / (smallest positive value of the bigWig on chr21)                 [recipe.min_nonzero]
  2. D = round(c N / 1e6)                                                         [recipe.denormalize]
  3. decoder span L by the read-count knee on the last chromosome (chrX), from the read length L0  [recipe.knee_L]
  4. leftmost positions                                                           [recipe.decode]
  4b. near-repeat mask of class K = max{36, 50, 75, 100 <= L}: n(x) = 0 on masked bases
  5. strand: ChIP-seq localp1; paired-end ChIP-seq mate-aware (recipe.MATE_DEFAULT); ATAC/DNase random
  6. boxes, pileup at the bin centres 25 i + 12
The seed is that of build_pair.py: 17 + the index of the variant in (center, random, localp1), i.e. 19 for
localp1 and 18 for random, per chromosome.

Output (npz, int32): `extended|<chrom>` [floor(len / 25)] (the count track: the fragment pileup at the bin
centres, the same quantity as the ENCODE route's `extended/<chrom>`), and `starts|<chrom>` [n, 2] (plus, minus
5' ends per 25 bp bin, the ENCODE route's `starts/<chrom>`; the minus 5' end of a decoded read is l + L - 1).
A sidecar OUT.json holds N, L, the knee curve, the mask class, the decoded reads over N (all chromosomes of the
bigWig, before the mask; production check 0.98 to 1.02, agent row av), the mate-pair counts, timing, peak memory
and versions. The h5 store files are written by the aggregation step (D5), whose environment has h5py.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import os
import platform
import resource
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "frozen"))
import recipe as R  # noqa: E402  (frozen copy of conversion_check/scripts/recipe.py, md5 in frozen/MD5SUMS)

RECIPE_MD5 = "9eff4565423b5be9089e0df5db1c9d57"
VARIANTS = ("center", "random", "localp1")          # the --variants of matefix_pair.sbatch (sets the seeds)
CHROMS = tuple(f"chr{i}" for i in range(1, 23)) + ("chrX",)
N_CHROM = "chr21"                                    # step 1 on chr21, as build_pair.py
MASK_K = (36, 50, 75, 100)
ATAC = {"ATAC-seq"}
DNASE = {"DNase-seq"}
CHECK_BAND = (0.98, 1.02)


def mode_of(assay: str) -> str:
    return "atac" if assay in ATAC else "dnase" if assay in DNASE else "chip"


def mask_class(L: int) -> int:
    return max([k for k in MASK_K if k <= L] or [36])


def load_mask(path: str) -> dict:
    """{chrom: int64 array [n, 2]} of a near-repeat BED (gzip)."""
    rows: dict = {}
    with gzip.open(path, "rt") as f:
        for line in f:
            if line.startswith(("#", "track")):
                continue
            c, s, e = line.split("\t")[:3]
            rows.setdefault(c, []).append((int(s), int(e)))
    return {c: np.array(v, np.int64) for c, v in rows.items()}


def bed_mask(iv, G: int) -> np.ndarray:
    """Per-base boolean mask (metrics.bed_mask)."""
    d = np.zeros(G + 1, np.int32)
    if iv is not None and len(iv):
        np.add.at(d, np.clip(iv[:, 0], 0, G), 1)
        np.add.at(d, np.clip(iv[:, 1], 0, G), -1)
    return np.cumsum(d)[:G] > 0


def strand_split(n: np.ndarray, L: int, d: int, mode: str, pe: bool, stats: dict):
    """(pos, plus reads, all reads, box offsets) of one chromosome; the strand draw of the recipe.
    Equal to recipe.extend_bins / extend_bins_pe by construction (tests/test_epi4d_convert.py)."""
    if mode == "chip" and pe:
        sx: dict = {}
        x =R.extend_bins_pe(n, L, int(d), seed=VARIANTS.index("localp1") + 17, stats=sx, **R.MATE_DEFAULT)
        stats["mate"] = {k: v for k, v in sx.items() if not k.startswith("_")}
        return x, sx["_pos"], sx["_plus"], n[sx["_pos"]].astype(np.float64)
    v = "localp1" if mode == "chip" else "random"
    seed = VARIANTS.index(v) + 17
    G = n.size
    pos = np.flatnonzero(n)
    cnt = n[pos].astype(np.float64)
    (op, wp), (om, wm) = R.plus_minus_boxes(L, d, mode)
    rng = np.random.default_rng(seed)
    p = np.full(pos.size, 0.5) if v == "random" else R.local_plus_share(n, pos, L, d, prior=1.0)
    k = rng.binomial(n[pos], p).astype(np.float64)
    x = np.rint(R.pile_centres(pos + op, wp, G, k) + R.pile_centres(pos + om, wm, G, cnt - k)).astype(np.int32)
    return x, pos, k, cnt


def starts_bins(pos, plus, cnt, L: int, G: int) -> np.ndarray:
    """[n_bins, 2] plus and minus 5' ends per 25 bp bin (minus 5' end = l + L - 1)."""
    nb = G // R.RES
    sp = np.bincount(pos // R.RES, plus, minlength=nb + 1)[:nb]
    e = pos + L - 1
    ok = e < nb * R.RES
    sm = np.bincount(e[ok] // R.RES, (cnt - plus)[ok], minlength=nb + 1)[:nb]
    return np.rint(np.column_stack([sp, sm])).astype(np.int32)


def file_md5(path: str) -> str:
    h = hashlib.md5()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def convert(bw_path: str, assay: str, layout: str, read_length: int, d: int | None, mask_dir: str,
            chroms=CHROMS, with_starts: bool = True, log=print):
    """Returns ({key: array}, meta)."""
    import pyBigWig
    import numba
    t0 = time.time()
    mode = mode_of(assay)
    pe = layout == "PE"
    if mode == "chip" and not d:
        raise ValueError("chip mode needs a fragment length d")
    bw = pyBigWig.open(bw_path)
    sizes = bw.chroms()
    chroms = [c for c in chroms if c in sizes]
    meta = dict(bigwig=os.path.basename(bw_path), assay=assay, mode=mode, layout=layout, read_length_L0=int(read_length),
                d=(int(d) if mode == "chip" else None), mate_aware=(dict(R.MATE_DEFAULT) if mode == "chip" and pe else None),
                chroms={}, timing={},
                versions=dict(python=platform.python_version(), numpy=np.__version__, numba=numba.__version__,
                              pyBigWig=getattr(pyBigWig, "__version__", ""), recipe_md5=file_md5(R.__file__),
                              host=platform.node()))
    if meta["versions"]["recipe_md5"] != RECIPE_MD5:
        raise RuntimeError(f"frozen recipe changed: {meta['versions']['recipe_md5']}")
    mn = R.min_nonzero(bw, [N_CHROM])
    N = 1e6 / mn
    meta.update(min_nonzero=mn, N=N)
    # step 3: knee span on the last chromosome of the run
    t1 = time.time()
    Dk, _ = R.denormalize(R.bw_chrom(bw, chroms[-1]), N)
    L, curve, at_end = R.knee_L(Dk, int(read_length))
    del Dk
    K = mask_class(L)
    meta.update(L=int(L), knee=dict(curve={str(k): v for k, v in curve.items()}, at_scan_end=at_end), mask_k=K)
    meta["timing"]["knee"] = time.time() - t1
    mask = load_mask(os.path.join(mask_dir, f"lowmapq_k{K}.bed.gz")) if mode == "chip" else None
    out = {}
    dec_total = 0
    for c in chroms:
        tc = time.time()
        G = sizes[c]
        D, share = R.denormalize(R.bw_chrom(bw, c), N)
        n, st = R.decode(D, L)
        del D
        cm = dict(integer_share=share, **st)
        dec_total += st["reads"]
        if mask is not None:
            mq = bed_mask(mask.get(c), G)
            cm["masked_share"] = float(n[mq].sum() / max(n.sum(), 1))
            n = np.where(mq, 0, n).astype(np.int32)
            del mq
        x, pos, plus, cnt = strand_split(n, L, int(d) if d else 150, mode, pe, cm)
        out[f"extended|{c}"] = x
        if with_starts:
            out[f"starts|{c}"] = starts_bins(pos, plus, cnt, L, G)
        cm["reads_after_mask"] = int(n.sum())
        del n
        meta["chroms"][c] = cm
        meta["timing"][c] = time.time() - tc
        log(f"[{time.strftime('%T')}] {c}: {st['reads']} reads, {time.time() - tc:.0f}s", flush=True)
    # decoded reads over N: every other chromosome of the bigWig decoded for the count only
    t2 = time.time()
    other = 0
    for c in sizes:
        if c in chroms:
            continue
        D, _ = R.denormalize(R.bw_chrom(bw, c), N)
        if D.any():
            other += int(R._decode(D.astype(np.int32), int(L))[0].sum())
    meta["timing"]["other_chroms"] = time.time() - t2
    meta["decoded_reads_main"] = int(dec_total)
    meta["decoded_reads_all"] = int(dec_total + other)
    meta["decoded_over_N"] = (dec_total + other) / N
    meta["check_decoded_over_N"] = bool(CHECK_BAND[0] <= meta["decoded_over_N"] <= CHECK_BAND[1])
    meta["timing"]["total"] = time.time() - t0
    meta["peak_rss_mb"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024 if sys.platform != "darwin" else 1024 ** 2)
    return out, meta


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("bigwig")
    ap.add_argument("out_npz")
    ap.add_argument("--assay", required=True, help="target or assay name (ATAC-seq, DNase-seq: cut modes)")
    ap.add_argument("--layout", choices=("SE", "PE"), required=True)
    ap.add_argument("--read-length", type=int, required=True, help="experimentList.tab read length (L0)")
    ap.add_argument("--d", type=int, default=0, help="fragment length of step 7 (route B or C); chip mode only")
    ap.add_argument("--mask-dir", required=True)
    ap.add_argument("--chroms", default=",".join(CHROMS))
    ap.add_argument("--no-starts", action="store_true")
    ap.add_argument("--extra-meta", default="", help="json object merged into the sidecar (srx, d_route, ...)")
    a = ap.parse_args(argv)
    if os.path.exists(a.out_npz) and os.path.exists(a.out_npz.replace(".npz", ".json")):
        print("exists", a.out_npz)
        return 0
    out, meta = convert(a.bigwig, a.assay, a.layout, a.read_length, a.d or None, a.mask_dir,
                        a.chroms.split(","), not a.no_starts)
    if a.extra_meta:
        meta.update(json.loads(a.extra_meta))
    ts = time.time()
    tmp = a.out_npz[:-4] + ".tmp.npz"
    np.savez_compressed(tmp, **out)
    os.replace(tmp, a.out_npz)
    meta["timing"]["save"] = time.time() - ts
    meta["out_bytes"] = os.path.getsize(a.out_npz)
    js = a.out_npz.replace(".npz", ".json")
    with open(js + ".tmp", "w") as f:
        json.dump(meta, f, indent=1, default=float)
    os.replace(js + ".tmp", js)
    print(json.dumps({k: meta[k] for k in ("N", "L", "mask_k", "decoded_over_N", "check_decoded_over_N", "peak_rss_mb")}
                     | {"total_s": round(meta["timing"]["total"], 1)}))
    return 0


if __name__ == "__main__":
    sys.exit(main())
