"""t406 F3: re-inference arms of the conversion study (kit venv; inference only, chr21 by default).

Per sparse validation ChIP-seq target, one window pass of the fair-protocol model with these arms
(T = the target channel's c_out row, C = the control channel's c_out row, as `fair_protocol`'s
second pass asks it):

  base     T = fair C' (class-typical, 50 M); C = T                   (must equal FP pred on chr21)
  d20      T = fair C' at log2(20 M); C = T                            (depth linearity, low)
  d100     T = fair C' at log2(100 M); C = T                           (depth linearity, high)
  d250     T = fair C' at log2(250 M); C = T                           (the blind depth, F2)
  pe250    T = fair C' at log2(250 M), paired-end, 100 bp reads; C = T  (the blind setup, F2)
  ctltyp   T = fair C'; C = the control class-typical C' (median / mode over in_eic == train rows
           of assay class `control`, as fair_protocol.typical_meta), log2(50 M)
  ctlown   T = fair C'; C = fair C' at log2(the target's own observed control depth)

Writes <out>/<track>.h5 with groups T/<arm>/<chrom> (arms base, d20, d100) and C/<arm>/<chrom>
(all arms), float32. pe250 changes run_type_pe and read_length, raw values as the encoder stores them (fair echo: read_length 36, run_type_pe 0); and <out>/<track>.json (fed rows, seconds).

    python pconv_infer.py --kit K --run R --tables T --stats-tables S --evalset E --s1-cov S1
           --task-id i --out O [--chroms chr21]
"""
from __future__ import annotations

import argparse
import json
import math
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from tools.t406 import fair_protocol as FP  # noqa: E402

T_ARMS = {"base": 50e6, "d20": 20e6, "d100": 100e6, "d250": 250e6}
PE = {"run_type_pe": 1.0, "read_length": 100.0}   # the blind setup (covshift: paired-end, 100 bp)


def control_typical(stats_tables, kit) -> list[float]:
    from tools.t406 import cf_predict as CF
    CF._tools(kit)
    from minicandi import contract as K
    from minicandi.covariates import NUMERIC, CovariateEncoder, load_covariates_json
    enc = CovariateEncoder(load_covariates_json(Path(stats_tables) / "covariates.json"))
    rows = FP.read_tsv(Path(stats_tables) / "measurements.tsv")
    tr = [r for r in rows if r.get("in_eic") == "train" and r.get("assay_class") == "control"]
    return FP.typical_meta([enc.meta(r) for r in tr], K.META_COLUMNS, set(NUMERIC)), len(tr)


def main(argv=None):
    ap = argparse.ArgumentParser()
    for k in ("kit", "run", "tables", "stats-tables", "evalset", "s1-cov", "out"):
        ap.add_argument(f"--{k}", required=True)
    ap.add_argument("--task-id", type=int, required=True)
    ap.add_argument("--chroms", default="chr21")
    a = ap.parse_args(argv)
    import h5py
    import numpy as np
    out = Path(a.out)
    chroms = a.chroms.split(",")
    P = FP.fair_class(a.kit)
    from minicandi import contract as K
    from minicandi.predict import tiles
    p = P(a.run, a.tables, a.evalset, split="val", out=out, device="cpu", chroms=chroms, log=FP.log)
    s1 = {r["track"]: r for r in FP.read_tsv(a.s1_cov) if r["route"] == "chip"}
    jobs = sorted([j for j in p.jobs if j["track"] in s1], key=lambda j: j["track"])
    job = jobs[a.task_id]
    tr = job["track"]
    dst = out / f"{tr}.h5"
    if dst.is_file():
        FP.log(f"skip: {dst} exists")
        return 0
    row = p.ds.rows[job["target"]]
    cls = row["assay_class"]
    typ, _ = FP.class_typical(a.stats_tables, a.kit)
    fair = list(typ[cls])
    ctyp, n_ctl = control_typical(a.stats_tables, a.kit)
    di = list(K.META_COLUMNS).index("log2_depth")

    def at(vals, depth):
        v = list(vals)
        v[di] = math.log2(depth)
        return v
    own_cdepth = float(s1[tr]["control_depth_reads"])
    trows = {k: at(fair, d) for k, d in T_ARMS.items()}
    pe = at(fair, 250e6)
    for col, v in PE.items():
        pe[list(K.META_COLUMNS).index(col)] = v
    trows["pe250"] = pe
    crows = {k: trows[k] for k in trows} | {"ctltyp": ctyp, "ctlown": at(fair, own_cdepth)}
    c_t = {k: k for k in trows} | {"ctltyp": "base", "ctlown": "base"}
    FP.log(f"{tr} {cls}: control-typical C' over {n_ctl} rows {dict(zip(K.META_COLUMNS, ctyp))}; "
           f"own control depth {own_cdepth:.0f}")
    t = K.TRACK_INDEX[row["assay"]]
    ci = K.TRACK_INDEX[K.CONTROL]
    t0 = time.time()
    res = {("T", k): {} for k in trows} | {("C", k): {} for k in crows}
    from tools.t406 import cf_predict as CF
    for c in chroms:
        nb = p.ds.n_bins[c]
        arr = {k: np.empty(nb) for k in res}
        tl = tiles(nb, p.L, p.stride)
        for b0 in range(0, len(tl), p.bs):
            part = tl[b0:b0 + p.bs]
            with p._hidden_target(job):
                batch = K.collate([p.ds.window(c, w, job["inputs"], [job["target"]])
                                   for w, _, _ in part])
            for k, vals in trows.items():
                b = CF.apply_override(batch, t, dict(enumerate(vals)))
                mu = p._forward(b)["mu"]
                for i, (w, lo, hi) in enumerate(part):
                    arr[("T", k)][lo:hi] = mu[i, lo - w:hi - w, t]
            for k, vals in crows.items():
                b = CF.apply_override(batch, t, dict(enumerate(trows[c_t[k]])))
                b2 = {kk: (v.clone() if hasattr(v, "clone") else v) for kk, v in b.items()}
                for j, v in enumerate(vals):
                    b2["c_out"][:, ci, j] = v
                b2["y_avail"][:, ci] = True
                b2["y_kind"][:, ci] = K.KIND_IMPUTE
                mu = p._forward(b2)["mu"]
                for i, (w, lo, hi) in enumerate(part):
                    arr[("C", k)][lo:hi] = mu[i, lo - w:hi - w, ci]
        for k, v in arr.items():
            res[k][c] = v
        FP.log(f"{tr} {c}: {nb} bins, {len(res)} passes, {time.time() - t0:.0f} s")
    out.mkdir(parents=True, exist_ok=True)
    tmp = dst.with_name(dst.name + ".part")
    with h5py.File(tmp, "w") as f:
        for (side, k), per in res.items():
            for c, v in per.items():
                f.create_dataset(f"{side}/{k}/{c}", data=v.astype(np.float32))
    tmp.replace(dst)
    (out / f"{tr}.json").write_text(json.dumps(
        {"track": tr, "assay_class": cls, "seconds": time.time() - t0, "T": trows, "C": crows,
         "own_control_depth": own_cdepth, "n_control_rows": n_ctl}) + "\n")
    FP.log(f"{tr} done in {time.time() - t0:.0f} s")
    return 0


if __name__ == "__main__":
    sys.exit(main())
