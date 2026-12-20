"""Unit list of the Epi4D FASTQ route (step G) and the anchor set (step A), with their ENA runs.

    python tools/epi4d_build/fastq_units.py --r6 <R6_chipatlas_in_scope_experiments.tsv.gz> --out <dir>

Step G: every R6 row with kept == 1 and assay ATAC-seq or DNase-seq (ruling 17: 225 = 214 + 11).
Step A (ruling 26): 20 test-band experiments for each of H3K4me1, H3K4me3, H3K27ac, H3K27me3, H3K36me3,
H3K9me3, CTCF and 40 for each of H3K4me2, H3K9ac, H3K79me2, POLR2A (300). Ruling 26 gives no draw rule, so
the draw is a seeded uniform permutation within each assay (numpy default_rng(SEED), assays in the ruling's
order, pool sorted by SRX); the first N eligible experiments of the permutation are taken. Eligible: ENA lists a
FASTQ for every run (paired-end runs: both _1 and _2), and the runs do not differ in mean read length by more
than 20% (the class of agent row al; its 6 tracks are dropped from the build list).

Only metadata is fetched (ENA portal search API; generic User-Agent). Outputs:
  fastq_units.tsv   one row per unit: unit, route (G|A), srx, assay, band, layout, n_runs, runs, read_count,
                    base_count, fastq_bytes, urls (';'-joined, http://), md5s (';'-joined, same order)
  anchors.tsv       srx, assay, band, seed, rank (position in the assay's permutation)
  anchor_draw_log.tsv  every candidate examined, with the reason when it was skipped
"""
from __future__ import annotations

import argparse
import csv
import gzip
import io
import sys
import time
import urllib.parse
import urllib.request

import numpy as np

SEED = 20261220
ANCHOR_N = {"H3K4me1": 20, "H3K4me3": 20, "H3K27ac": 20, "H3K27me3": 20, "H3K36me3": 20, "H3K9me3": 20,
            "CTCF": 20, "H3K4me2": 40, "H3K9ac": 40, "H3K79me2": 40, "POLR2A": 40}
UA = "epi4d-build/0.1 (research script)"
URL = "https://www.ebi.ac.uk/ena/portal/api/search"
FIELDS = "experiment_accession,run_accession,library_layout,read_count,base_count,fastq_ftp,fastq_md5,fastq_bytes"
VARLEN_RATIO = 1.2


def ena_runs(accs, batch=100, tries=6):
    out = []
    for k in range(0, len(accs), batch):
        q = " OR ".join(f'experiment_accession="{a}"' for a in accs[k:k + batch])
        data = urllib.parse.urlencode(dict(result="read_run", query=q, fields=FIELDS, format="tsv",
                                           limit=0)).encode()
        for i in range(tries):
            try:
                req = urllib.request.Request(URL, data=data, headers={
                    "User-Agent": UA, "Content-Type": "application/x-www-form-urlencoded"})
                with urllib.request.urlopen(req, timeout=300) as r:
                    out += list(csv.DictReader(io.StringIO(r.read().decode()), delimiter="\t"))
                break
            except Exception as e:  # noqa: BLE001
                if i == tries - 1:
                    raise
                print("ENA retry", i, e, file=sys.stderr, flush=True)
                time.sleep(5 + 10 * i)
        print(f"ENA {min(k + batch, len(accs))}/{len(accs)} experiments, {len(out)} runs", flush=True)
    return out


def unit_of(srx, runs):
    """(row dict, None) when the experiment can be aligned from its ENA FASTQ, else (None, reason)."""
    if not runs:
        return None, "no ENA run"
    lays = {r["library_layout"] for r in runs}
    if len(lays) != 1:
        return None, "mixed layout " + ",".join(sorted(lays))
    pe = lays == {"PAIRED"}
    urls, md5s, nbytes, means = [], [], 0, []
    for r in sorted(runs, key=lambda r: r["run_accession"]):
        f = [x for x in r["fastq_ftp"].split(";") if x]
        m = [x for x in r["fastq_md5"].split(";") if x]
        b = [x for x in r["fastq_bytes"].split(";") if x]
        if not f or len(f) != len(m):
            return None, f"run {r['run_accession']} has no FASTQ"
        if pe:
            idx = [i for i, x in enumerate(f) if x.endswith("_1.fastq.gz") or x.endswith("_2.fastq.gz")]
            if len(idx) != 2:
                return None, f"run {r['run_accession']} paired-end without _1 and _2"
        else:
            # one file: take it; several: the one without a _1/_2 suffix (ENA's single-end file)
            idx = [0] if len(f) == 1 else [i for i, x in enumerate(f)
                                           if not x.endswith(("_1.fastq.gz", "_2.fastq.gz"))]
            if len(idx) != 1:
                return None, f"run {r['run_accession']} single-end with {len(f)} files"
        urls += ["http://" + f[i] for i in idx]
        md5s += [m[i] for i in idx]
        nbytes += sum(int(b[i]) for i in idx if i < len(b) and b[i])
        rc, bc = int(r["read_count"] or 0), int(r["base_count"] or 0)
        if rc:
            means.append(bc / rc / (2 if pe else 1))
    if means and max(means) / max(min(means), 1) > VARLEN_RATIO:
        return None, "runs differ in mean read length: " + ",".join(f"{x:.0f}" for x in means)
    return {"layout": "PE" if pe else "SE", "n_runs": len(runs),
            "runs": ";".join(sorted(r["run_accession"] for r in runs)),
            "read_count": sum(int(r["read_count"] or 0) for r in runs),
            "base_count": sum(int(r["base_count"] or 0) for r in runs),
            "fastq_bytes": nbytes, "urls": ";".join(urls), "md5s": ";".join(md5s)}, None


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--r6", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    rows = list(csv.DictReader(gzip.open(a.r6, "rt"), delimiter="\t"))
    g = sorted([r for r in rows if r["kept"] == "1" and r["assay"] in ("ATAC-seq", "DNase-seq")],
               key=lambda r: r["exp_id"])
    assert len(g) == 225, len(g)
    rng = np.random.default_rng(SEED)
    perm = {}
    for assay in ANCHOR_N:
        pool = sorted(r["exp_id"] for r in rows if r["kept"] == "1" and r["band"] == "test" and r["assay"] == assay)
        perm[assay] = [pool[i] for i in rng.permutation(len(pool))]
    band = {r["exp_id"]: r["band"] for r in rows}
    # candidates: the 225, and the first 2 N of each permutation (extended below when too few are eligible)
    want = [r["exp_id"] for r in g] + [s for k, n in ANCHOR_N.items() for s in perm[k][:2 * n]]
    meta = {}
    for r in ena_runs(want):
        meta.setdefault(r["experiment_accession"], []).append(r)
    units, log, anchors = [], [], []
    for r in g:
        u, why = unit_of(r["exp_id"], meta.get(r["exp_id"], []))
        if u is None:
            # the FASTQ route has no other source: the unit stays listed and fails visibly
            log.append({"srx": r["exp_id"], "assay": r["assay"], "route": "G", "rank": "", "skip": why})
            continue
        units.append({"unit": f"G_{r['exp_id']}", "route": "G", "srx": r["exp_id"], "assay": r["assay"],
                      "band": r["band"], **u})
    for assay, n in ANCHOR_N.items():
        took, rank, fetched = 0, 0, 2 * n
        while took < n:
            if rank >= len(perm[assay]):
                raise SystemExit(f"{assay}: only {took} eligible of {len(perm[assay])}")
            if rank >= fetched:
                more = perm[assay][fetched:fetched + n]
                for r in ena_runs(more):
                    meta.setdefault(r["experiment_accession"], []).append(r)
                fetched += n
            s = perm[assay][rank]
            u, why = unit_of(s, meta.get(s, []))
            log.append({"srx": s, "assay": assay, "route": "A", "rank": rank, "skip": why or ""})
            if u is not None:
                units.append({"unit": f"A_{s}", "route": "A", "srx": s, "assay": assay, "band": band[s], **u})
                anchors.append({"srx": s, "assay": assay, "band": band[s], "seed": SEED, "rank": rank})
                took += 1
            rank += 1
    cols = ["unit", "route", "srx", "assay", "band", "layout", "n_runs", "runs", "read_count", "base_count",
            "fastq_bytes", "urls", "md5s"]
    for name, data, c in (("fastq_units.tsv", units, cols), ("anchors.tsv", anchors, list(anchors[0])),
                          ("anchor_draw_log.tsv", log, ["srx", "assay", "route", "rank", "skip"])):
        with open(f"{a.out}/{name}", "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=c, delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(data)
    print(f"units {len(units)} (G {sum(u['route'] == 'G' for u in units)}, A {len(anchors)}); "
          f"G unavailable {sum(1 for x in log if x['route'] == 'G')}; "
          f"anchor candidates skipped {sum(1 for x in log if x['route'] == 'A' and x['skip'])}")


if __name__ == "__main__":
    main()
