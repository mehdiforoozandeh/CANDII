"""Read-length crop emulation: the crop36 and crop50 views (DESIGN.md section 4; decision rows 5(a), 6).

    emulate.crop(ta_in, ta_out, k, umap_bed, paired_end) -> {"n_in": int, "n_kept": int}
    python -m epi4d.emulate --k 36 --umap k36.umap.bed.gz --in base.tagAlign.gz --out crop36.tagAlign.gz [--paired-end]

The recipe emulates a FASTQ re-run with reads cropped to k bp (k = 36 or 50) from the base reads, by
the Umap single-read mappability track for that k on GRCh38 (Karimzadeh et al. 2018):

- A read is kept when the k-mer that starts at its 5' end lies inside one uniquely mappable interval
  of the track: plus strand `[start, start + k)`, minus strand `[end - k, end)`.
- A read shorter than k is dropped. A read on a chromosome the track does not list is dropped.
- A kept read is written with its coordinates cropped to that k-mer (the read a k bp FASTQ crop
  would give); the 5' end and every other column are unchanged. With extended counts the 5' start
  and the extension do not depend on read length, so the crop changes a count only through the
  reads it drops.
- Paired-end tagAligns hold 2 lines per fragment (as the pilot's thinning assumes). A fragment is
  kept when both mates are kept, and then both lines are written.
- `n_in` and `n_kept` count tagAlign lines (reads), as the `lines` of `meta.json` do.

The track's intervals are merged and held in memory per chromosome (numpy int64 arrays; one
`searchsorted` per chunk of reads); the reads are streamed in chunks and never held whole. The
fragment length of the view is not this function's work: `reads.prepare` runs xcor on the kept reads.

Known gaps (DESIGN.md section 4): the emulation reproduces only the loss of uniqueness. A real
k bp re-alignment can also place a read elsewhere, change its MAPQ, or rescue a read that the full
length read could not place; none of these are emulated. The Umap single-read BED marks the bases
that some uniquely mappable k-mer covers, so a k-mer that lies inside one interval but is itself
not unique (it is covered by two overlapping unique k-mers) is kept; this rule is the one the plan
fixes. The emulation gate (gates.emulation_pass against the real FASTQ-built crop rows of
eic_v1_3) measures whether these gaps matter; a view that fails is dropped, not tuned.
"""
from __future__ import annotations

import argparse
import gzip
import io
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

CHUNKSIZE = 1_000_000  # lines per chunk; even, so a paired-end chunk never splits a fragment


def _open_text(path, mode):
    path = str(path)
    if path.endswith(".gz"):
        if "w" in mode:
            # mtime=0 and no file name in the header: the same reads give the same bytes
            raw = open(path, "wb")
            gz = gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0)
            return _Closing(io.TextIOWrapper(gz, encoding="ascii", newline="\n"), raw)
        return io.TextIOWrapper(gzip.open(path, "rb"), encoding="ascii", newline="\n")
    return open(path, mode, encoding="ascii", newline="\n")


class _Closing:
    """A text wrapper over a GzipFile that also closes the underlying raw file."""

    def __init__(self, text, raw):
        self.text, self.raw = text, raw

    def write(self, s):
        return self.text.write(s)

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.text.close()
        self.raw.close()


def load_umap(umap_bed) -> dict:
    """{chrom: (starts, ends)} of the merged, sorted intervals of a BED (or BED.gz) file.

    Overlapping and adjacent intervals are merged, so one query interval lies inside the track
    exactly when it lies inside one merged interval."""
    per = {}
    with _open_text(umap_bed, "r") as f:
        for line in f:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            p = line.split("\t", 3)
            per.setdefault(p[0], []).append((int(p[1]), int(p[2])))
    out = {}
    for c, iv in per.items():
        a = np.array(iv, dtype=np.int64).reshape(-1, 2)
        a = a[np.argsort(a[:, 0], kind="stable")]
        s, e = a[:, 0], np.maximum.accumulate(a[:, 1])
        # a new merged interval starts where the start is past every end before it
        new = np.ones(len(s), bool)
        new[1:] = s[1:] > e[:-1]
        idx = np.flatnonzero(new)
        last = np.append(idx[1:], len(s)) - 1
        out[c] = (s[idx], e[last])
    return out


def _inside(track, chrom, qs, qe):
    """bool array: is [qs, qe) inside one merged interval of `track` on `chrom`."""
    if chrom not in track:
        return np.zeros(len(qs), bool)
    s, e = track[chrom]
    i = np.searchsorted(s, qs, side="right") - 1
    ok = i >= 0
    ok[ok] = e[i[ok]] >= qe[ok]
    return ok


def crop(ta_in, ta_out, k: int, umap_bed, paired_end: bool) -> dict:
    """Write the reads of `ta_in` whose 5' k-mer is uniquely mappable to `ta_out`, cropped to k bp.

    See the module docstring for the rule. Returns {"n_in": lines read, "n_kept": lines written}."""
    k = int(k)
    if k < 1:
        raise ValueError(f"bad k {k}")
    track = load_umap(umap_bed) if not isinstance(umap_bed, dict) else umap_bed
    n_in = n_kept = 0
    with _open_text(ta_in, "r") as fin, _open_text(ta_out, "w") as fout:
        try:
            reader = pd.read_csv(fin, sep="\t", header=None, dtype=str, chunksize=CHUNKSIZE,
                                 na_filter=False, quoting=3)
        except pd.errors.EmptyDataError:
            reader = ()
        for g in reader:
            if g.shape[1] < 6:
                raise ValueError(f"{ta_in}: a tagAlign line has {g.shape[1]} columns, expected 6")
            n = len(g)
            n_in += n
            chrom = g[0].to_numpy()
            st = g[1].to_numpy(np.int64)
            en = g[2].to_numpy(np.int64)
            strand = g[5].to_numpy()
            plus = strand == "+"
            minus = strand == "-"
            if not (plus | minus).all():
                raise ValueError(f"{ta_in}: a strand is neither '+' nor '-'")
            qs = np.where(plus, st, en - k)
            qe = qs + k
            keep = (en - st) >= k
            for c in pd.unique(chrom):
                m = (chrom == c) & keep
                if m.any():
                    keep[m] = _inside(track, c, qs[m], qe[m])
            if paired_end:
                if n % 2:
                    raise ValueError(f"{ta_in}: paired-end tagAlign has an odd number of lines")
                both = keep[0::2] & keep[1::2]
                keep[0::2] = both
                keep[1::2] = both
            if not keep.any():
                continue
            out = g[keep].copy()
            out[1] = qs[keep].astype(str)
            out[2] = qe[keep].astype(str)
            n_kept += len(out)
            fout.write(out.to_csv(sep="\t", header=False, index=False, lineterminator="\n",
                                  quoting=3))
    return {"n_in": n_in, "n_kept": n_kept}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="python -m epi4d.emulate", description=__doc__.split("\n")[0])
    ap.add_argument("--k", type=int, required=True, choices=(36, 50))
    ap.add_argument("--umap", required=True, help="Umap single-read BED (or BED.gz) for this k")
    ap.add_argument("--in", dest="ta_in", required=True)
    ap.add_argument("--out", dest="ta_out", required=True)
    ap.add_argument("--paired-end", action="store_true")
    a = ap.parse_args(argv)
    for p in (a.umap, a.ta_in):
        if not Path(p).exists():
            print(f"missing file {p}", file=sys.stderr)
            return 1
    print(json.dumps(crop(a.ta_in, a.ta_out, a.k, a.umap, a.paired_end)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
