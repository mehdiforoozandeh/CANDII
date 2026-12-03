"""t403: per-chromosome read-depth balance of one read set, for the build guard and the store scan.

A truncated FASTQ whose reads are in genome-coordinate order loses whole chromosomes when it is cut
(ENCSR806XIU replicate 1: nothing after chr10:84 Mb; results/t400_encsr806xiu/REPORT.md). The
read-count check of the repair cannot see this, so the build and the store are checked here.

The measure. For each chromosome c, density d_c = depth on c / length of c, where depth is the
read (tagAlign line) count (the guard) or the sum of the 25 bp counts (the scan). The ratio of c
is d_c / median(d over chr1-chr22). A read set fails when one autosome or chrX has a ratio under
MIN_RATIO. chrY and the rest are reported, never judged (chrY is absent in female samples). One
X in a male sample gives chrX about 0.5, so MIN_RATIO sits under that.

The cut score. A cut in genome order keeps whole chromosomes in a mixed read set (a pooled row of
one cut and one complete replicate), and a cut source file can keep stray reads after the cut.
Both can pass MIN_RATIO. The cut score is the largest median(ratio, chr1..chr(k-1)) /
median(ratio, chrk..chr22) over split points k with at least 3 autosomes on each side; a read set
fails when it reaches MAX_CUT. The store scan of 2026-12-03 (3,400 Nibi overlap rows,
results/t403_encsr806xiu_fix) gave at most 1.58 on clean rows and at least 2.59 on the 18 rows of
the two cut experiments (ENCSR806XIU, ENCSR539TKY).

Stdlib only for `balance`, `tagalign_depth` and `judge`: the guard runs in the Caper venv.

    python chrom_balance.py scan --measurements DIR [--rows FILE] --out TSV [--per-chrom TSV]
    python chrom_balance.py tagalign --tagalign F [F ...] --sizes chrom_sizes.json
"""
from __future__ import annotations

import argparse
import gzip
import json
import statistics
import sys
from pathlib import Path

AUTOSOMES = tuple(f"chr{i}" for i in range(1, 23))
JUDGED = AUTOSOMES + ("chrX",)
REPORTED = JUDGED + ("chrY",)
#: a judged chromosome under this fraction of the autosomal median density fails the read set
MIN_RATIO = 0.25
#: a cut score at or above this fails the read set (clean rows: at most 1.58; cut rows: 2.59 up)
MAX_CUT = 2.0
GENOME_SIZES = "/project/def-maxwl/mforooz/ONION/genome/chrom_sizes.json"


def balance(depth: dict, sizes: dict) -> dict:
    """{chrom: ratio to the autosomal median density} over REPORTED chromosomes present in both."""
    dens = {c: depth.get(c, 0) / sizes[c] for c in REPORTED if c in sizes}
    med = statistics.median(dens[c] for c in AUTOSOMES if c in dens)
    if med <= 0:
        return {c: 0.0 for c in dens}
    return {c: dens[c] / med for c in dens}


def cut_score(ratios: dict) -> tuple:
    """(score, first chromosome after the split): the largest median ratio before a split in genome
    order over the median after it, with at least 3 autosomes on each side."""
    v = [max(ratios.get(c, 0.0), 1e-4) for c in AUTOSOMES]
    best, at = 1.0, ""
    for k in range(3, len(v) - 2):
        s = statistics.median(v[:k]) / statistics.median(v[k:])
        if s > best:
            best, at = s, AUTOSOMES[k]
    return best, at


def judge(ratios: dict, min_ratio: float = MIN_RATIO, max_cut: float = MAX_CUT) -> dict:
    """{ok, worst_chrom, worst_ratio, failing: [chrom], cut_score, cut_at} over the JUDGED
    chromosomes; a read set fails on a chromosome under min_ratio or a cut score at max_cut."""
    judged = {c: r for c, r in ratios.items() if c in JUDGED}
    worst = min(judged, key=judged.get)
    failing = sorted((c for c, r in judged.items() if r < min_ratio), key=lambda c: judged[c])
    cut, at = cut_score(ratios)
    return {"ok": not failing and cut < max_cut, "worst_chrom": worst,
            "worst_ratio": round(judged[worst], 4), "failing": failing, "min_ratio": min_ratio,
            "cut_score": round(cut, 4), "cut_at": at, "max_cut": max_cut}


def tagalign_depth(paths) -> dict:
    """{chrom: line count} over gzipped tagAlign files."""
    out: dict = {}
    for p in paths:
        with gzip.open(p, "rt") as fh:
            for line in fh:
                c = line.split("\t", 1)[0]
                out[c] = out.get(c, 0) + 1
    return out


def read_sizes(path=GENOME_SIZES) -> dict:
    """{chrom: length}: the store's chrom_sizes.json keeps them under "chrom_sizes"; a flat map works too."""
    d = json.loads(Path(path).read_text())
    return {k: int(v) for k, v in d.get("chrom_sizes", d).items()}


def h5_depth(path) -> dict:
    """{chrom: sum of the 25 bp counts} of one counts.h5 (the store layout: one dataset per chrom)."""
    import h5py
    import numpy as np
    with h5py.File(path, "r") as f:
        return {c: int(np.asarray(f[c][:], dtype=np.int64).sum()) for c in f.keys() if c in REPORTED}


def scan(measurements, out, per_chrom=None, rows=None, sizes=None) -> int:
    """One line per measurement dir with a counts.h5: the verdict and the ratios. Returns failures."""
    meas = Path(measurements)
    names = ([ln.strip() for ln in Path(rows).read_text().splitlines() if ln.strip()] if rows
             else sorted(p.name for p in meas.iterdir() if (p / "counts.h5").is_file()))
    if sizes is None:
        # bins are floor(len/25), so a 25 bp count sum over len is the same scale on every chrom
        sizes = read_sizes()
    n_bad = 0
    with open(out, "w") as fo, (open(per_chrom, "w") if per_chrom else open("/dev/null", "w")) as fp:
        fo.write("measurement_id\tok\tworst_chrom\tworst_ratio\tfailing\tchrX_ratio\tchrY_ratio\t"
                 "cut_score\tcut_at\n")
        fp.write("measurement_id\tchrom\tdepth\tratio\n")
        for name in names:
            h5 = meas / name / "counts.h5"
            if not h5.is_file():
                fo.write(f"{name}\tmissing\t\t\t\t\t\t\t\n")
                continue
            try:
                depth = h5_depth(h5)
            except Exception as e:  # noqa: BLE001 - one unreadable file must not stop the scan
                fo.write(f"{name}\tunreadable:{type(e).__name__}\t\t\t\t\t\t\t\n")
                continue
            r = balance(depth, sizes)
            j = judge(r)
            n_bad += not j["ok"]
            fo.write(f"{name}\t{int(j['ok'])}\t{j['worst_chrom']}\t{j['worst_ratio']}\t"
                     f"{','.join(j['failing'])}\t{r.get('chrX', 0):.4f}\t{r.get('chrY', 0):.4f}\t"
                     f"{j['cut_score']}\t{j['cut_at']}\n")
            for c in REPORTED:
                if c in r:
                    fp.write(f"{name}\t{c}\t{depth.get(c, 0)}\t{r[c]:.4f}\n")
            fo.flush()
    return n_bad


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("scan")
    s.add_argument("--measurements", required=True)
    s.add_argument("--rows")
    s.add_argument("--out", required=True)
    s.add_argument("--per-chrom")
    s.add_argument("--sizes", default=GENOME_SIZES)
    t = sub.add_parser("tagalign")
    t.add_argument("--tagalign", nargs="+", required=True)
    t.add_argument("--sizes", default=GENOME_SIZES)
    a = ap.parse_args(argv)
    if a.cmd == "scan":
        n = scan(a.measurements, a.out, a.per_chrom, a.rows, read_sizes(a.sizes))
        print(f"scan: {n} read sets fail (ratio < {MIN_RATIO} or cut score >= {MAX_CUT})")
        return 0
    r = balance(tagalign_depth(a.tagalign), read_sizes(a.sizes))
    print(json.dumps({"ratios": {c: round(v, 4) for c, v in r.items()}, **judge(r)}, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
