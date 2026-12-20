#!/usr/bin/env python3
"""Reproduce the EIC's published tracks from our own EIC data, and measure how close we get.

    python eic_verify.py pilot --tables <tables dir> --synapse <DATA_EIC_SYNAPSE> \
        --measurements <measurements root> --tracks C01M16,C05M02 --chrom chr21 --out <dir>
    python eic_verify.py pilot ... --truth-dir <se_unnormalized> (blind tracks, single-end truth)
    python eic_verify.py identity --candidates <tsv> --synapse <dir> --chrom chr21 --out <dir>

WHAT A PUBLISHED TRACK IS (evidence: `cruxvault/results/t434/eic_verify/REPORT.md`). A bigWig of
MACS2 `bdgcmp -m ppois` output, -log10 p per base, values written with 5 decimals, no transform
(no arcsinh; entrants applied that themselves). The organizers ran the ENCODE pipelines on FASTQs
in 2019: histone ChIP-seq through chip-seq-pipeline2 (MACS2 against the pooled control, reads
extended 5'->3' by the estimated fragment length), DNase-seq and ATAC-seq through
atac-seq-pipeline (MACS2 without control on read 5' ends, 150 bp smoothing window, i.e.
`--shift -75 --extsize 150`), replicates pooled, depth capped at 50 M reads (Schreiber et al.
2023, Methods, "Data processing"). The challenge scores a track after `bw_to_npy.py`: the mean
over each 25 bp bin, missing = 0, on a ceil(len/25) grid (`eic_score.bin_bigwig`, ported and
checked against the organizers' code). We compare on our floor(len/25) grid (the first
floor(len/25) bins of theirs).

ROUTES (what we regenerate the published track from):
  macs2_ours   our pipeline's own MACS2 signal step at base resolution on our pooled reads, binned
               by the 25 bp mean (`signal.h5`, validation and blind rows only). INPUT: our
               alignments. This is the like-for-like reproduction.
  counts       the MACS2 ppois formula evaluated at each bin centre on our stored counts, which are
               MACS2's own treatment pileup at the bin centre (t400 gate: 0 differing bins on 14
               tracks). INPUT: our counts (and the control's counts). ChIP-seq: lambda = max(
               d N / gsize, r c_d, r c_1k, r c_10k), r = N / N_ctl, c = control pileup re-scaled to
               the treatment's d; DNase-seq and ATAC-seq: lambda = max(150 N / gsize, t_10k).
               `tools/onion_eval/signal_from_counts.py` (`_signal_extended`) holds the same rule.
  counts_cap50 the same with both depths capped at 50 M reads (the challenge's cap): every pileup
               is multiplied by min(1, 50e6 / N) before the score, i.e. the expected pileup of a
               uniform read subsample.

Each route's score sits at the bin centre (counts routes) or is the bin mean (macs2_ours), while the
published value is the bin mean, so only macs2_ours can match exactly.

Standalone: numpy, scipy, h5py, plus `eic_score.py` and `pval_from_counts.py` beside this file
(or importable). Nothing here writes anywhere but `--out`.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import json
import math
import os
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
for p in (HERE, HERE.parents[0] / "onion_eval", HERE.parents[1] / "src" / "candi" / "store"):
    if p.is_dir() and str(p) not in sys.path:
        sys.path.append(str(p))

from eic_score import bin_bigwig  # noqa: E402
from pval_from_counts import MACS2_GSIZE_HS, local_lambda, log10_upper_tail  # noqa: E402

BIN = 25
CAP = 50_000_000
ACCESS_D = 150
SLOCAL, LLOCAL = 1000, 10000
SPLITS = ("training_data", "validation_data", "blind_truth")
#: a bin "matches exactly" when |ours - published| <= ABS_TOL + REL_TOL * |published|. bdgcmp writes
#: 5 decimals and the bigWig stores float32, so two identical pipelines agree far inside this.
ABS_TOL, REL_TOL = 1e-4, 1e-4
TOP_K = 5


# ------------------------------------------------------------------------------------------ io
def read_tsv(path):
    with open(path) as fh:
        return list(csv.DictReader((ln for ln in fh if not ln.startswith("#")), delimiter="\t"))


def h5_path(counts_path: str) -> str:
    return counts_path[3:] if counts_path.startswith("h5:") else counts_path


def read_chrom(path, chrom):
    import h5py
    with h5py.File(path, "r") as f:
        return np.asarray(f[chrom][...]), dict(f.attrs)


def genome_sum(path):
    """Sum of the stored pileup over every chromosome dataset (a second read of the depth)."""
    import h5py
    tot = 0
    with h5py.File(path, "r") as f:
        for k in f.keys():
            tot += int(np.asarray(f[k][...], dtype=np.uint64).sum())
    return tot


def npz_first(path):
    with np.load(path) as z:
        return np.asarray(z[z.files[0]])


def published_path(synapse, track, truth_dir=None):
    if truth_dir:
        p = Path(truth_dir) / f"{track}.bigwig"
        return p if p.exists() else None
    for s in SPLITS:
        p = Path(synapse) / s / f"{track}.bigwig"
        if p.exists():
            return p
    return None


def load_blacklist(path, chrom, n):
    """Bins of `chrom` (floor grid) that overlap the challenge blacklist (38 regions)."""
    m = np.zeros(n, bool)
    if not path or not Path(path).exists():
        return m
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rt") as fh:
        for ln in fh:
            f = ln.split()
            if len(f) >= 3 and f[0] == chrom:
                a, b = int(f[1]) // BIN, (int(f[2]) - 1) // BIN + 1
                m[max(a, 0):min(b, n)] = True
    return m


def reads_pileup(kind, path, chrom, clen, flags="-F 1804 -q 30"):
    """Bin-centre pileup of one chromosome straight from reads, and the genome-wide read count.

    `tagalign`: comma-separated gzipped tagAligns (one line = one read, BED6). `bam`: comma-separated BAMs
    (replicates pooled), each read through `samtools view -u <flags> | bedtools bamtobed` (each mate
    one read, as the pipelines' tagAligns hold them). DNase-seq rule: shift -75, extsize 150 around the 5' end, i.e. +
    strand [start-75, start+75), - strand [end-75, end+75), start clipped at 0; bin i counts the
    fragments covering base 25 i + 12 (the store's extended-count rule, t400).
    """
    import subprocess
    if kind == "tagalign":
        src = "gzip -dc " + " ".join(path.split(","))
    else:                       # several BAMs are pooled; `flags` may be one per BAM, `;`-separated
        bams = path.split(",")
        fl = flags.split(";") if ";" in flags else [flags] * len(bams)
        if len(fl) != len(bams):
            raise ValueError(f"{len(bams)} BAMs but {len(fl)} flag sets")
        src = "{ " + " ".join(f"samtools view -u {f} {b} | bedtools bamtobed -i stdin;"
                              for b, f in zip(bams, fl)) + " }"
    awk = (f"awk -v c={chrom} 'BEGIN{{OFS=\"\\t\"}} {{n++}} $1==c {{print $2,$3,$6}} "
           "END{print n > \"/dev/stderr\"}'")
    pr = subprocess.run(["bash", "-o", "pipefail", "-c", f"{src} | {awk}"],
                        capture_output=True, text=True, check=True)
    n_total = int(pr.stderr.strip().split()[-1])
    tok = np.array(pr.stdout.split(), dtype=object).reshape(-1, 3)
    st = tok[:, 0].astype(np.int64)
    en = tok[:, 1].astype(np.int64)
    plus = tok[:, 2] == "+"
    pos = np.where(plus, st, en)
    lo = np.clip(pos - 75, 0, clen)
    hi = np.clip(pos + 75, 0, clen)
    diff = np.zeros(clen + 1, np.int32)
    np.add.at(diff, lo, 1)
    np.add.at(diff, hi, -1)
    cov = np.cumsum(diff[:-1])
    n_bins = clen // BIN
    return cov[np.arange(n_bins) * BIN + 12].astype(np.float64), n_total


# ------------------------------------------------------------------------------------ routes
def score(pile, lam):
    """-log10 P(Poisson(lam) > floor(pile)), MACS2 ppois with its int() of the pileup."""
    return log10_upper_tail(np.floor(pile).astype(np.int64), lam)


def counts_route(t, n_t, route, d, ctl=None, n_c=None, d_c=None, cap=None, gsize=MACS2_GSIZE_HS):
    """The MACS2 score at each bin centre from stored pileups (module docstring, ROUTES)."""
    t = t.astype(np.float64)
    f_t = min(1.0, cap / n_t) if cap else 1.0
    t = t * f_t
    n_eff = n_t * f_t
    if route in ("dnase", "atac"):
        d = float(ACCESS_D)
        lam = np.maximum(local_lambda(t, LLOCAL // BIN), d * n_eff / gsize)
        return score(t, lam)
    f_c = min(1.0, cap / n_c) if cap else 1.0
    c = ctl.astype(np.float64) * f_c * (d / d_c)          # control pileup at the treatment's d
    r = n_eff / (n_c * f_c)
    lam = np.maximum(c * r, d * n_eff / gsize)
    for w in (SLOCAL, LLOCAL):
        lam = np.maximum(lam, local_lambda(c, w // BIN) * r)
    return score(t, lam)


def route_of(assay_class):
    if "dnase" in assay_class:
        return "dnase"
    if "atac" in assay_class:
        return "atac"
    return "chip"


# ----------------------------------------------------------------------------------- compare
def compare(ours, pub, chrom, blk):
    from scipy.stats import pearsonr, spearmanr
    n = min(ours.size, pub.size)
    a, b = ours[:n].astype(np.float64), pub[:n].astype(np.float64)
    diff = a - b
    exact = np.abs(diff) <= ABS_TOL + REL_TOL * np.abs(b)
    keep = ~blk[:n]
    out = {
        "n_bins": n,
        "exact_frac": float(exact.mean()),
        "within_0.1_frac": float((np.abs(diff) <= 0.1).mean()),
        "pearson": float(pearsonr(a, b)[0]),
        "spearman": float(spearmanr(a, b)[0]),
        "pearson_scored": float(pearsonr(a[keep], b[keep])[0]),
        "mean_ours": float(a.mean()),
        "mean_pub": float(b.mean()),
        "mean_ratio": float(a.mean() / b.mean()) if b.mean() else float("nan"),
        "max_ours": float(a.max()),
        "max_pub": float(b.max()),
    }
    top = np.argsort(-np.abs(diff))[:TOP_K]
    out["top"] = ";".join(
        f"{chrom}:{i * BIN}-{(i + 1) * BIN} pub={b[i]:.3f} ours={a[i]:.3f}"
        f"{' [blacklist]' if blk[i] else ''}" for i in top)
    return out


# -------------------------------------------------------------------------------------- pilot
def pick_row(rows, track):
    """The pooled base row of an EIC track: uniform, then native, then testbed layer."""
    cand = [r for r in rows if r["eic_track"] == track and r["unit"] == "pooled"
            and not r["arm_knob"] and r["measurement_id"].endswith(".base")]
    for layer in ("uniform", "native", "testbed"):
        hit = [r for r in cand if r["layer"] == layer]
        if hit:
            return hit[0]
    return None


def pilot(a):
    t0 = time.time()
    tables = Path(a.tables)
    rows = read_tsv(tables / "measurements.tsv")
    by_id = {r["measurement_id"]: r for r in rows}
    ext = {r["measurement_id"]: r for r in read_tsv(tables / "ext.tsv")}
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    res = []
    for track in a.tracks.split(","):
        ts = time.time()
        row = pick_row(rows, track)
        pubp = published_path(a.synapse, track, a.truth_dir)
        base = {"track": track, "chrom": a.chrom}
        if row is None or pubp is None:
            res.append({**base, "route": "-", "status": f"missing row={row is not None} pub={pubp}"})
            continue
        pub = bin_bigwig(pubp, [a.chrom])[a.chrom]
        cpath = h5_path(row["counts_path"])
        t, attrs = read_chrom(cpath, a.chrom)
        n = t.size
        pub = pub[:n]
        blk = load_blacklist(a.blacklist, a.chrom, n)
        route = route_of(row["assay_class"])
        n_t = float(attrs.get("depth_reads", row["depth_reads"]))
        e = ext[row["measurement_id"]]
        d = float(e["extsize"])
        info = {**base, "measurement_id": row["measurement_id"], "experiment": row["experiment"],
                "split": row["in_eic"], "assay": row["assay"], "assay_class": row["assay_class"],
                "run_type": row["run_type"], "layer": row["layer"], "depth_reads": int(n_t),
                "extsize": int(d), "ext_source": e["source"], "published": str(pubp)}
        if a.depth_check:
            gs = genome_sum(cpath)
            info["depth_from_pileup"] = round(gs * BIN / d)      # sum(pileup) * 25 / d ~ N
        ctl = n_c = d_c = None
        routes = {}
        if route == "chip":
            cid = row["control_measurement_id"]
            crow = by_id.get(cid)
            if crow is not None:
                ctl, cattrs = read_chrom(h5_path(crow["counts_path"]), a.chrom)
                n_c = float(cattrs.get("depth_reads", crow["depth_reads"]))
                d_c = float(ext[cid]["extsize"])
                info.update(control=cid, control_depth_reads=int(n_c), control_extsize=int(d_c))
            else:                      # blind testbed rows carry no control: signal route only
                info["status"] = f"no control row ({cid or 'none'}): counts routes skipped"
        if route != "chip" or ctl is not None:
            routes["counts"] = counts_route(t, n_t, route, d, ctl, n_c, d_c)
            routes["counts_cap50"] = counts_route(t, n_t, route, d, ctl, n_c, d_c, cap=CAP)
        sig = Path(a.measurements) / row["measurement_id"] / "signal.h5"
        if sig.exists():
            routes["macs2_ours"] = read_chrom(sig, a.chrom)[0].astype(np.float64)
        for name, y in routes.items():
            res.append({**info, "route": name, "vs": "published", **compare(y, pub, a.chrom, blk)})
        if "macs2_ours" in routes and "counts" in routes:   # how far the counts route is from our own base-resolution MACS2
            res.append({**info, "route": "counts", "vs": "macs2_ours",
                        **compare(routes["counts"], routes["macs2_ours"], a.chrom, blk)})
        if a.save_arrays:
            np.savez_compressed(out / f"{track}.{a.chrom}.npz", published=pub.astype(np.float32),
                                **{k: v.astype(np.float32) for k, v in routes.items()})
        for r in res:
            if r.get("track") == track:
                r["seconds"] = round(time.time() - ts, 1)
        print(f"[{time.time() - t0:7.1f}s] {track} {row['measurement_id']} done", flush=True)
    write_rows(res, out / f"pilot.{a.tag}.tsv")


def write_rows(res, path):
    keys = []
    for r in res:
        for k in r:
            if k not in keys:
                keys.append(k)
    with open(path, "w") as fh:
        w = csv.DictWriter(fh, keys, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for r in res:
            w.writerow({k: (f"{v:.6g}" if isinstance(v, float) else v) for k, v in r.items()})
    print("wrote", path)


# ----------------------------------------------------------------------------------- identity
def identity(a):
    """Score each candidate source of a track against the published track.

    `--candidates` TSV columns: track, candidate, note, kind (`ext_h5` | `signal_h5` | `npz_dir` |
    `tagalign` | `bam`),
    path, depth_reads (blank: estimated from the genome-wide sum), rule (`extended` | `overlap`),
    read_length (overlap only). Accessibility
    tracks only (no control). `overlap` counts (a read adds 1 to every bin it touches) become a
    pileup by count * 150 / (read_length + 25).
    """
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    res, pubs = [], {}
    for c in read_tsv(a.candidates):
        tr = c["track"]
        if tr not in pubs:
            pubs[tr] = bin_bigwig(published_path(a.synapse, tr), [a.chrom])[a.chrom]
        pub = pubs[tr]
        info = {k: c[k] for k in ("track", "candidate", "note", "kind", "path")}
        try:
            if c["kind"] == "signal_h5":
                y = read_chrom(c["path"], a.chrom)[0].astype(np.float64)
                rname = "macs2"
            else:
                per_read = (float(c["read_length"]) + BIN) / BIN if c.get("rule") == "overlap" \
                    else ACCESS_D / BIN                          # bins a read adds to the sum
                if c["kind"] in ("tagalign", "bam"):
                    from eic_score import BigWig
                    with BigWig(published_path(a.synapse, tr)) as bw:
                        clen = bw.chroms()[a.chrom]
                    t, tot_reads = reads_pileup(c["kind"], c["path"], a.chrom, clen,
                                                c.get("flags") or "-F 1804 -q 30")
                    c = {**c, "depth_reads": c.get("depth_reads") or str(tot_reads)}
                    tot = None
                    if a.save_arrays:
                        np.savez_compressed(out / f"{tr}.{c['candidate']}.{a.chrom}.npz", pileup=t)
                elif c["kind"] == "ext_h5":
                    t = read_chrom(c["path"], a.chrom)[0].astype(np.float64)
                    tot = genome_sum(c["path"]) if not c.get("depth_reads") else None
                else:                                            # npz_dir: <dir>/<chrom>.npz
                    t = npz_first(Path(c["path"]) / f"{a.chrom}.npz").astype(np.float64)
                    tot = (sum(float(npz_first(f).sum()) for f in Path(c["path"]).glob("chr*.npz"))
                           if not c.get("depth_reads") else None)
                if c.get("rule") == "overlap":
                    t = t * ACCESS_D / (float(c["read_length"]) + BIN)
                n_t = float(c["depth_reads"]) if c.get("depth_reads") else tot / per_read
                info["depth_used"] = int(n_t)
                ys = {"counts": counts_route(t, n_t, "dnase", ACCESS_D)}
                if a.cap:                                        # --cap adds the 50 M-read route
                    ys["counts_cap50"] = counts_route(t, n_t, "dnase", ACCESS_D, cap=CAP)
            if c["kind"] == "signal_h5":
                ys = {rname: y}
        except Exception as exc:  # noqa: BLE001 - one bad candidate must not hide the others
            res.append({**info, "status": f"error: {exc}"})
            continue
        for rname, y in ys.items():
            n = min(y.size, pub.size)
            blk = load_blacklist(a.blacklist, a.chrom, n)
            res.append({**info, "route": rname, **compare(y[:n], pub[:n], a.chrom, blk)})
            print(tr, c["candidate"], rname, res[-1]["pearson"], flush=True)
    write_rows(res, out / f"identity.{a.tag}.tsv")


class RangeFile:
    """Read-only file object over HTTP range requests, in 4 MB pages, so a remote bigWig's index
    and one chromosome's blocks are read without downloading the file."""
    PAGE = 1 << 22

    def __init__(self, url, *_):
        self.url, self.pos, self.pages = url, 0, {}

    def seek(self, off, whence=0):
        self.pos = off

    def _page(self, i):
        if i not in self.pages:
            import urllib.request
            req = urllib.request.Request(self.url, headers={
                "Range": f"bytes={i * self.PAGE}-{(i + 1) * self.PAGE - 1}",
                "User-Agent": "CANDII-research-script (read-only, range reads)"})
            for attempt in range(5):
                try:
                    with urllib.request.urlopen(req, timeout=120) as r:
                        self.pages[i] = r.read()
                    break
                except Exception:  # noqa: BLE001 - transient network errors: retry
                    if attempt == 4:
                        raise
                    time.sleep(5 * (attempt + 1))
        return self.pages[i]

    def read(self, n):
        out = bytearray()
        while n > 0:
            i, o = divmod(self.pos, self.PAGE)
            pg = self._page(i)
            chunk = pg[o:o + n]
            if not chunk:
                break
            out += chunk
            self.pos += len(chunk)
            n -= len(chunk)
        return bytes(out)

    def close(self):
        self.pages = {}


def acf(x, k):
    """Lag-k (bins) autocorrelation: wider extension (larger fragment length) -> higher."""
    x = x - x.mean()
    return float((x[:-k] * x[k:]).sum() / (x * x).sum())


def screen(a):
    """Rank candidate sources of a track by how well ENCODE's own released signal of each candidate
    matches the published track on one chromosome. ENCODE's DNase-seq signal is read-depth
    normalized signal, not -log10 p, so only rank agreement (Spearman) and shape (Pearson of
    log1p) are meaningful; the screen ranks candidates, it does not reproduce the track."""
    import eic_score
    from scipy.stats import pearsonr, spearmanr
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    pubs, res = {}, []
    for c in read_tsv(a.candidates):
        tr = c["track"]
        if tr not in pubs:
            pubs[tr] = bin_bigwig(published_path(a.synapse, tr), [a.chrom])[a.chrom]
        pub = pubs[tr]
        ts = time.time()
        try:
            eic_score.open = RangeFile                     # BigWig opens through this name
            y = bin_bigwig(c["url"], [a.chrom])[a.chrom].astype(np.float64)
        except Exception as exc:  # noqa: BLE001
            res.append({**c, "status": f"error: {exc}"})
            continue
        finally:
            del eic_score.open
        n = min(y.size, pub.size)
        y, b = y[:n], pub[:n].astype(np.float64)
        res.append({**c, "spearman": float(spearmanr(y, b)[0]),
                    "pearson_log1p": float(pearsonr(np.log1p(y), np.log1p(b))[0]),
                    "pearson": float(pearsonr(y, b)[0]), "mean_ratio": float(y.mean() / b.mean()),
                    "acf2_cand": acf(y, 2), "acf2_pub": acf(b, 2), "acf8_cand": acf(y, 8),
                    "acf8_pub": acf(b, 8), "seconds": round(time.time() - ts, 1)})
        print(tr, c["candidate"], res[-1]["spearman"], res[-1]["seconds"], flush=True)
    write_rows(res, out / f"screen.{a.tag}.tsv")


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)
    q = sub.add_parser("pilot")
    q.add_argument("--tables", required=True)
    q.add_argument("--synapse", required=True)
    q.add_argument("--truth-dir", default=None, help="read <track>.bigwig here instead (blind se truth)")
    q.add_argument("--measurements", required=True, help="root holding <id>/signal.h5")
    q.add_argument("--tracks", required=True)
    q.add_argument("--chrom", default="chr21")
    q.add_argument("--blacklist", default=str(HERE / "hg38.blacklist.bed.gz"))
    q.add_argument("--depth-check", action="store_true", help="re-derive N from the genome-wide pileup")
    q.add_argument("--save-arrays", action="store_true")
    q.add_argument("--tag", default="run")
    q.add_argument("--out", required=True)
    q.set_defaults(fn=pilot)
    q = sub.add_parser("identity")
    q.add_argument("--candidates", required=True)
    q.add_argument("--synapse", required=True)
    q.add_argument("--chrom", default="chr21")
    q.add_argument("--cap", action="store_true")
    q.add_argument("--save-arrays", action="store_true")
    q.add_argument("--blacklist", default=str(HERE / "hg38.blacklist.bed.gz"))
    q.add_argument("--tag", default="run")
    q.add_argument("--out", required=True)
    q.set_defaults(fn=identity)
    q = sub.add_parser("screen")
    q.add_argument("--candidates", required=True, help="TSV with track, candidate, url, ...")
    q.add_argument("--synapse", required=True)
    q.add_argument("--chrom", default="chr21")
    q.add_argument("--tag", default="run")
    q.add_argument("--out", required=True)
    q.set_defaults(fn=screen)
    a = p.parse_args(argv)
    a.fn(a)


if __name__ == "__main__":
    main()
