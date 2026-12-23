"""Zero-shot baseline: direct measures of one core file against a truth track (Fir, scorer env).

    python zs_score.py --kit K --code DIR --core H5 --tables T --avg-ctl H5 --ridge RIDGE|- \
        --truth official|counts --truth-root DIR --cache DIR --chroms chr8,chr21 --out DIR

Variants of the core (as cruxvault/results/t434/leads/xcell-design/shape.py):
  model        the model's core
  blend_w      expm1(w log1p(model) + (1 - w) log1p(ridge)), model share w = 0.625, 0.25, 0
               (0 is the ridge alone)                                    tools.t434.fusion.blend_v
  mm_w         the mean-matched blend (branch exp/t434-lead-xcell-blendfix, gwboard.py): the ridge
               core multiplied by sum(model core) / sum(ridge core) over the scored chromosomes,
               then blend_w; w = 0.625, 0.25
  qm_w         the shape-only blend: the rank order of blend_w with the value distribution of
               the model (quantile matching over the scored chromosomes)
Each variant is rendered at the library's recorded processing (tools.t434.recipe.render, mixed
control, no ceiling, no shrinkage) and compared with the truth:
  official     the library's official signal track (bigWig), binned and blacklist-deleted as the
               frozen scorer does (shrink_train.official_truth)
  counts       the observed counts of the core's own target view, converted to a signal track by
               the SAME conversion and the SAME control as the rendering. Used for the two views
               (paired-end, single-end) of the same reads, which have one official track only.
               The expected counts (recipe.counts) against the observed counts are also recorded.
--depth cap renders at min(recorded tags, the official pipeline's cap by run type): 30 million
tags for single-end and mixed ChIP-seq, 60 million for paired-end ChIP-seq, 50 million for
DNase-seq and ATAC-seq (as gwboard.py: only `tags` changes). With the counts truth, the observed
counts are then multiplied by capped tags / recorded tags before the conversion (the expectation
of a subsample; not a real subsample).
Output: <out>/<track>.json with the sufficient statistics (n, sums) per chromosome and pooled,
and r, best slope, squared error over variance derived from them.
"""
import argparse
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

SHARES = (0.625, 0.25, 0.0)


def suff(x, y):
    x = np.asarray(x, np.float64); y = np.asarray(y, np.float64)
    return {"n": int(x.size), "sx": float(x.sum()), "sy": float(y.sum()), "sxx": float(np.dot(x, x)),
            "syy": float(np.dot(y, y)), "sxy": float(np.dot(x, y))}


def add(a, b):
    return {k: a[k] + b[k] for k in a}


def derive(s):
    n = s["n"]
    mx, my = s["sx"] / n, s["sy"] / n
    vx, vy = s["sxx"] / n - mx * mx, s["syy"] / n - my * my
    cxy = s["sxy"] / n - mx * my
    mse = (s["sxx"] - 2 * s["sxy"] + s["syy"]) / n
    ok = vx > 0 and vy > 0
    return {"r": cxy / math.sqrt(vx * vy) if ok else float("nan"),
            "best_slope": cxy / vx if vx > 0 else float("nan"),
            "height_ratio": math.sqrt(vx / vy) if ok else float("nan"),
            "mse_over_var": mse / vy if vy > 0 else float("nan"),
            "mean_x": mx, "mean_y": my}


def qmatch(v_model, v_other):
    order = np.lexsort((v_model, v_other))
    out = np.empty_like(v_model)
    out[order] = np.sort(v_model)
    return out


def main(argv=None):
    ap = argparse.ArgumentParser()
    for k in ("kit", "code", "core", "tables", "avg-ctl", "ridge", "truth", "truth-root", "cache", "out"):
        ap.add_argument(f"--{k}", required=True)
    ap.add_argument("--chroms", default="chr8,chr21")
    ap.add_argument("--depth", default="rec", choices=("rec", "cap"))
    a = ap.parse_args(argv)
    for p in (a.kit + "/src", a.kit, a.code):
        if p not in sys.path:
            sys.path.insert(0, p)
    import dataclasses
    import h5py
    from tools.t406 import common as C
    from tools.t434 import fusion as F
    from tools.t434 import recipe as R
    import shrink_train as ST
    _, E = C._frozen()
    if E is None:
        raise SystemExit("the frozen scorer is absent")
    S, sfc_src = R.sfc()
    t0 = time.time()
    chroms = a.chroms.split(",")
    attrs, core = R.load_core(a.core, chroms)
    track = attrs["track"]
    dst = Path(a.out) / f"{track}.json"
    if dst.is_file():
        print(f"skip {dst}")
        return 0
    req = json.loads(attrs["request_json"])
    mid = req["measurement_id"]
    row = R.target_row_by_id(a.tables, mid)
    assert "blind" not in (row["in_eic"], row.get("layer", "")), mid
    proc = R.processing_for(row, "recorded")
    rec_tags = proc.tags
    if a.depth == "cap":
        route = R.route_of(row["assay_class"])
        cap_tags = 60e6 if (route == "chip" and proc.run_type == "paired") else {"chip": 30e6, "dnase": 50e6, "atac": 50e6}[route]
        proc = dataclasses.replace(proc, tags=min(proc.tags, cap_tags))
    avg = h5py.File(a.avg_ctl, "r") if proc.control == "mixed" else None
    bl = C.blacklist()
    cell = attrs["cell"]
    rh5 = None if a.ridge == "-" else Path(a.ridge) / "pred" / "full" / "counts" / f"{track}.h5"
    have_ridge = rh5 is not None and rh5.is_file()
    if rh5 is not None and not have_ridge and not (Path(a.ridge) / "rows" / f"fail_{track}.txt").is_file():
        raise SystemExit(f"{track}: no ridge prediction and no fail record under {a.ridge}")
    n_of = [core[c][0].shape[0] for c in chroms]
    off = np.concatenate([[0], np.cumsum(n_of)])
    vm = np.concatenate([np.asarray(core[c][0], np.float64) for c in chroms])
    variants = {"model": vm}
    if have_ridge:
        d = F.target_d(dict(row, track=track))
        vr = np.concatenate([F.ridge_core(rh5, c, d, core[c][0].shape[0]) for c in chroms])
        for w in SHARES:
            b = F.blend_v(vm, vr, w).astype(np.float64)
            variants[f"blend_{w}"] = b
            if w > 0:
                variants[f"qm_{w}"] = qmatch(vm, b)
        variants["qm_0.0"] = qmatch(vm, vr)
        mm_scale = float(np.maximum(vm, 0).sum() / np.maximum(vr, 0).sum())
        for w in (0.625, 0.25):
            variants[f"mm_{w}"] = F.blend_v(vm, vr * mm_scale, w).astype(np.float64)
    if a.truth == "official":
        truth = ST.official_truth(track, a.truth_root, a.cache, chroms, E, bl)
        obs = None
    else:
        obs = {}
        with h5py.File(row["counts_path"][3:], "r") as f:
            for c, nb in zip(chroms, n_of):
                x = f[c][:].astype(np.float64)
                y = np.zeros(nb, np.float64)
                k = min(nb, x.shape[0])
                y[:k] = x[:k]
                if abs(x.shape[0] - nb) > 1:
                    raise SystemExit(f"{mid} {c}: {x.shape[0]} count bins vs the core's {nb}")
                obs[c] = y * (proc.tags / rec_tags)

    def signal(mu, ctl_v, c):
        """recipe.render after its first line, on any count track `mu` (predicted or observed)."""
        mu = np.asarray(mu, np.float64) + R.EPS
        if proc.control == "none":
            lam = S.macs2_lambda(lambda_bg=proc.frag_len * proc.tags / S.MACS2_GSIZE_HS, treat_pileup=mu)
            return S.plug_in_neglog10p(mu, 1.0, lam).astype(np.float32)
        ct = float(proc.control_tags or R.FAIR_DEPTH)
        ctl = np.asarray(ctl_v, np.float64) * ct * R.AVG_EXT / R.G_BP
        if proc.control == "mixed":
            ctl = 0.5 * (ctl + np.asarray(R._avg_ctl(avg, c, cell), np.float64) * (ct / R.FAIR_DEPTH))
        cov = {"depth_reads": proc.tags, "read_length": proc.read_length, "extsize": proc.frag_len,
               "control_depth_reads": ct, "control_extsize": R.AVG_EXT, "control_is_predicted": True}
        return S.signal_track(mu, None, "narrow_histone", ctl, cov, mode="plug_in",
                              dnase_route="macs2_no_control", counting="extended")[0]

    res = {"track": track, "measurement_id": mid, "assay": attrs["assay"], "cell": cell,
           "assay_class": row["assay_class"], "run_type": row["run_type"],
           "depth_reads": row["depth_reads"], "core": str(a.core), "truth": a.truth,
           "have_ridge": bool(have_ridge), "depth": a.depth, "recorded_tags": rec_tags,
           "mm_scale": (mm_scale if have_ridge else None), "chroms": chroms, "conversion": sfc_src,
           "inputs": req.get("inputs"), "role_in_tables": req.get("role_in_tables"),
           "training_track_of_this_model": req.get("training_track_of_this_model"),
           "processing": {k: getattr(proc, k) for k in ("run_type", "tags", "frag_len", "dedup",
                                                        "read_length", "removal_reads", "control",
                                                        "control_tags")},
           "variants": {}}
    tsig = {}
    for name, v in variants.items():
        top = np.sort(v)[-max(1, v.size // 100):]
        out = {"core_mean": float(v.mean()), "core_top1pct_mean": float(top.mean()), "by_chrom": {}}
        tot = totc = None
        for i, c in enumerate(chroms):
            vv, n, ctl = v[off[i]:off[i + 1]], core[c][1], core[c][2]
            sig = R.render(vv, n, ctl, proc, math.inf, R._avg_ctl(avg, c, cell)).astype(np.float64)
            if a.truth == "official":
                x, y = C.scorer_bins({c: sig}, {c: truth[c]}, bl=bl, chroms=[c])
                s = suff(x, y)
            else:
                if c not in tsig:
                    tsig[c] = R._scored(np.asarray(signal(obs[c], ctl, c), np.float64), bl, c)
                s = suff(R._scored(sig, bl, c), tsig[c])
                sc = suff(R._scored(R.counts(vv, n, proc), bl, c), R._scored(obs[c], bl, c))
                totc = sc if totc is None else add(totc, sc)
            out["by_chrom"][c] = s
            tot = s if tot is None else add(tot, s)
        out["pooled"] = tot
        out.update(derive(tot))
        if totc is not None:
            out["counts_pooled"] = totc
            out["counts"] = derive(totc)
        res["variants"][name] = out
    res["seconds"] = round(time.time() - t0, 1)
    Path(a.out).mkdir(parents=True, exist_ok=True)
    tmp = Path(str(dst) + ".tmp")
    tmp.write_text(json.dumps(res, indent=1) + "\n")
    tmp.rename(dst)
    m = res["variants"]["model"]
    print(f"DONE {track} {mid} truth {a.truth}: model r {m['r']:.4f} slope {m['best_slope']:.3f} "
          f"ridge {have_ridge} {res['seconds']} s", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
