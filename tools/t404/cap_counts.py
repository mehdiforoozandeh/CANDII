"""t404 -- the EIC 2019 depth cap applied to a store measurement, then the store's extended counts.

Public recipe (plan/t404/RECIPE.md): the challenge merged the biological and technical replicates
and then subsampled each dataset "to a maximum of 50 million reads" (Schreiber et al., Genome Biol
24:79, Methods, Data processing); DNase-seq and ATAC-seq count the cap "after excluding reads
mapping to mitochondria". A read is one tagAlign line, the ENCODE pipeline's own unit for paired
ends (chip-seq-pipeline2 v2.2.2 `subsample_ta_pe`: `shuf -n subsample/2` mate pairs). Mates stay
together: a fragment is `lines_per_fragment` adjacent lines. The control is not capped (the paper
caps the merged replicates; the pipeline subsamples a control only when it is deeper than 5x its
treatment, which no EIC control is after the cap).

    python cap_counts.py run --measurement ID --measurements DIR --ext-table TSV \\
        --assay-class CLASS --cap 50000000 --seed 0 --tmp DIR --out STORE

Writes <out>/<ID>.cap<cap>/{counts.h5, pr1.h5, pr2.h5, provenance.json}. Each fragment keeps the
pseudoreplicate half it had in the source measurement, so pr1 + pr2 = counts. A measurement at or
under the cap is copied through the same scan, and its counts must equal the store's extended
counts bin for bin (gate `identity`); a capped one must keep exactly `cap` lines (gate `n_lines`).
"""
from __future__ import annotations

import argparse
import gzip
import json
import os
import sys
import time
from pathlib import Path

import h5py
import numpy as np

TOOLS = Path(__file__).resolve().parents[1]
for _p in (TOOLS, TOOLS / "t112", TOOLS / "onion_eval"):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

from onion_data import align_views as AV  # noqa: E402
from onion_data import extended_counts as EC  # noqa: E402
from onion_data import read_starts as RS  # noqa: E402

MITO = "chrM"
NO_MITO_CLASSES = {"accessibility_dnase", "accessibility_atac"}


def _open(p):
    return gzip.open(p, "rt") if str(p).endswith(".gz") else open(p)


def count_fragments(paths, lpf: int, drop_mito: bool) -> list[int]:
    """Fragments per file that count toward the cap (all lines of a fragment off chrM)."""
    out = []
    for p in paths:
        n, buf = 0, []
        with _open(p) as f:
            for line in f:
                buf.append(line)
                if len(buf) == lpf:
                    if not (drop_mito and any(b.split("\t", 1)[0] == MITO for b in buf)):
                        n += 1
                    buf = []
        if buf:
            raise SystemExit(f"{p}: line count not a multiple of {lpf}")
        out.append(n)
    return out


def write_capped(paths, keep: np.ndarray, offsets, lpf: int, drop_mito: bool, dest) -> int:
    """Write the kept fragments of `paths` (in order) to `dest`; returns lines written."""
    written = 0
    with open(dest, "w") as o:
        for p, off in zip(paths, offsets):
            i, buf = off, []
            with _open(p) as f:
                for line in f:
                    buf.append(line)
                    if len(buf) < lpf:
                        continue
                    if not (drop_mito and any(b.split("\t", 1)[0] == MITO for b in buf)):
                        if keep[i]:
                            o.writelines(buf)
                            written += lpf
                        i += 1
                    buf = []
    return written


def run(a) -> int:
    t0 = time.time()
    mdir = Path(a.measurements) / a.measurement
    prov_in = json.loads((mdir / "provenance.json").read_text())
    lpf = int(prov_in.get("lines_per_fragment") or 1)
    drop_mito = a.assay_class in NO_MITO_CLASSES
    halves = {h: prov_in["halves"][h]["tagalign"] for h in RS.HALVES}
    files = [(h, p) for h in RS.HALVES for p in halves[h]]
    per_file = count_fragments([p for _, p in files], lpf, drop_mito)
    total_frag = sum(per_file)
    cap_frag = a.cap // lpf
    capped = total_frag > cap_frag
    rng = np.random.default_rng(a.seed)
    keep = np.ones(total_frag, bool)
    if capped:
        keep[:] = False
        keep[rng.choice(total_frag, cap_frag, replace=False)] = True
    offsets = np.concatenate([[0], np.cumsum(per_file)[:-1]]).astype(np.int64)

    tmp = Path(a.tmp)
    tmp.mkdir(parents=True, exist_ok=True)
    capped_paths, lines = {}, {}
    for h in RS.HALVES:
        idx = [i for i, (hh, _) in enumerate(files) if hh == h]
        dest = tmp / f"{a.measurement}.{h}.cap.tagAlign"
        lines[h] = write_capped([files[i][1] for i in idx], keep, [offsets[i] for i in idx],
                                lpf, drop_mito, dest)
        capped_paths[h] = [str(dest)]

    row = EC.load_ext(a.ext_table)[a.measurement]
    shift, size = int(row["shift"]), int(row["extsize"])
    grids = RS.reference_grids(mdir)
    res = {h: RS.scan(capped_paths[h], grids[f"{h}.h5"], reach=RS.REACH, ext=(shift, size))
           for h in RS.HALVES}
    sizes = grids["counts.h5"]
    res["counts"] = {k: {c: res["pr1"][k][c] + res["pr2"][k][c] for c in sizes}
                     for k in ("extended", "overlap")}

    oid = f"{a.measurement}.cap{a.cap}"
    odir = Path(a.out) / oid
    odir.mkdir(parents=True, exist_ok=True)
    gates, outputs = {}, {}
    for name, which in EC.FILES.items():
        r = res[which]
        with h5py.File(mdir / name, "r") as f:
            attrs = dict(f.attrs)
        attrs.update({"counting_rule": EC.EXT_RULE, "ext_shift": shift, "ext_extsize": size,
                      "measurement_id": oid, "cap_lines": a.cap, "cap_seed": a.seed})
        AV.write_h5(odir / (name + ".tmp"), r["extended"], attrs, np.uint32)
        os.replace(odir / (name + ".tmp"), odir / name)
        outputs[name] = {"sha256": RS.sha256_file(odir / name),
                         "sum_extended": int(sum(int(v.sum()) for v in r["extended"].values()))}
    n_cap = lines["pr1"] + lines["pr2"]
    if capped:
        gates["n_lines"] = {"expected": cap_frag * lpf, "observed": n_cap,
                            "result": "pass" if n_cap == cap_frag * lpf else "fail"}
    else:
        ref = Path(a.ext_store) / a.measurement / "counts.h5" if a.ext_store else None
        nd = None
        if ref and ref.exists():
            with h5py.File(ref, "r") as f:
                nd = int(sum(int((f[c][()] != res["counts"]["extended"][c]).sum()) for c in sizes))
        gates["identity"] = {"reference": str(ref), "n_differing": nd,
                             "result": "pass" if nd == 0 else ("fail" if nd else "no reference")}
    prov = {"schema": 1, "measurement_id": oid, "source_measurement": a.measurement,
            "source_provenance": str(mdir / "provenance.json"), "lines_per_fragment": lpf,
            "assay_class": a.assay_class, "drop_mito_for_cap": drop_mito,
            "fragments_counted": total_frag, "cap_lines": a.cap, "capped": capped,
            "seed": a.seed, "lines_kept": lines, "lines_kept_total": n_cap,
            "ext": {k: row[k] for k in ("assay_class", "shift", "extsize", "source", "detail")},
            "ext_table": str(a.ext_table), "count_rule": EC.EXT_RULE, "outputs": outputs,
            "gates": gates, "recipe": "plan/t404/RECIPE.md",
            "wall_s": round(time.time() - t0, 1), "peak_rss_kb": RS._peak_rss_kb(),
            "created_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}
    (odir / "provenance.json").write_text(json.dumps(prov, indent=1) + "\n")
    for ps in capped_paths.values():
        for p in ps:
            os.remove(p)
    ok = all(g["result"] in ("pass", "no reference") for g in gates.values())
    print(f"[cap_counts] {oid} capped={capped} frags={total_frag} kept_lines={n_cap} "
          f"gates={json.dumps(gates)} wall_s={prov['wall_s']}", flush=True)
    return 0 if ok else 1


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    s = p.add_subparsers(dest="cmd", required=True)
    r = s.add_parser("run")
    r.add_argument("--measurement", required=True)
    r.add_argument("--measurements", required=True)
    r.add_argument("--ext-table", required=True)
    r.add_argument("--ext-store", default=None, help="store with the uncapped extended counts")
    r.add_argument("--assay-class", required=True)
    r.add_argument("--cap", type=int, default=50_000_000)
    r.add_argument("--seed", type=int, default=0)
    r.add_argument("--tmp", required=True)
    r.add_argument("--out", required=True)
    a = p.parse_args(argv)
    return run(a)


if __name__ == "__main__":
    sys.exit(main())
