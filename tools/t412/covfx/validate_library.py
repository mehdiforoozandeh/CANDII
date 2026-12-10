"""Validate and measure the library-enrichment transform (runs on Solar, under Slurm).

    validate_library.py --part score   --out DIR [--seed 0]   # pinned part `replicates`
    validate_library.py --part measure --out DIR              # spreads of log k, sigma, z
    validate_library.py --part write   --out DIR --jobs J1,J2 # result.json from both

score:   common.score on the replicate pairs, metric m_lr_signal, identity = replicate A,
         random = params, per-pair fit on chr1, scored on chr8 + chr21 (common.PINNED).
measure: on chr1 at 1 kb (40 bins), for every replicate pair (A, B), the symmetric log
         enrichment ratio d = (log k_AB - log k_BA) / 2 (the noise attenuation of a fit from a
         noisy track cancels in the difference); groups of experiments: antibody differs, donor
         differs, neither (read-length / run-type pairs dropped). Spread = RMS over experiments
         of d, 95% bootstrap over experiments. Between experiments: log k of each training pooled
         base track against its assay Average, centred per assay; sigma per assay class = pooled
         within-assay SD, 95% bootstrap over tracks. z: log SD of the 2 kb residual of B against
         the enriched A, minus the Poisson part.
"""
import argparse
import json
import math
from pathlib import Path

import numpy as np

from t412.covfx import common as C
from t412.covfx import library as L

DIFF_KEYS = ("antibody", "donor", "read_length", "run_type")


def _boot_stat(vals, fn, n_boot=2000, seed=0):
    vals = list(vals)
    if not vals:
        return [float("nan")] * 3
    rng = np.random.default_rng(seed)
    est = fn(vals)
    bs = [fn([vals[i] for i in rng.integers(0, len(vals), len(vals))]) for _ in range(n_boot)]
    lo, hi = np.nanpercentile(bs, [2.5, 97.5])
    return [float(est), float(lo), float(hi)]


def _rms(ds):
    return float(math.sqrt(np.mean(np.square(ds)))) if len(ds) else float("nan")


def _group(pairs_of_exp):
    diff = set()
    for a, b in pairs_of_exp:
        diff |= {k for k in DIFF_KEYS if (a.get(k) or "") != (b.get(k) or "")}
    if diff & {"read_length", "run_type"}:
        return "dropped"
    if "antibody" in diff:
        return "antibody"
    if "donor" in diff:
        return "donor"
    return "neither"


def part_score(out, seed):
    rows = C.load_rows()
    pairs = C.replicate_pairs(rows)
    res = C.score(L, pairs, C.m_lr_signal, per_pair_fit=True, random="params", seed=seed)
    (out / f"score_seed{seed}.json").write_text(json.dumps(C._jsonable(res)) + "\n")
    print(C.report_table(res))


def _z_logsd(a, b, ctx, lk):
    """log SD of the 2 kb (80-bin) residual of b against enriched a, minus the Poisson part."""
    v = np.asarray(ctx["valid"], bool)
    pred = L._enrich(a, L._background(a, ctx), math.exp(lk), v)
    pb, vb = L.blocks(pred, v, 80)
    ab, _ = L.blocks(a, v, 80)
    bb, _ = L.blocks(b, v, 80)
    pb, ab, bb = pb[vb], ab[vb], bb[vb]
    pb = pb * (bb.sum() / pb.sum())
    m = (pb >= 20) & (ab >= 20) & (bb > 0)
    if m.sum() < 100:
        return float("nan")
    r = np.log(bb[m] / pb[m])
    var = float(np.var(r)) - float(np.mean(1.0 / pb[m] + 1.0 / ab[m]))
    return float(math.sqrt(max(var, 0.0)))


def part_measure(out):
    rows = C.load_rows()
    pairs = C.replicate_pairs(rows)
    chrom = "chr1"
    per_pair = []
    for a, b in pairs:
        ctx = C.load_ctx(chrom, b["assay"])
        xa, xb = C.load_track(a, chrom), C.load_track(b, chrom)
        lab = L.fit_logk([xa], [xb], [ctx], block=40)
        lba = L.fit_logk([xb], [xa], [ctx], block=40)
        lk25 = L.fit_logk([xa], [xb], [ctx], block=1)
        per_pair.append({"experiment": b["experiment"], "assay": b["assay"],
                         "assay_class": b["assay_class"], "in_eic": b["in_eic"],
                         "a": a["measurement_id"], "b": b["measurement_id"],
                         "logk_ab_1kb": lab, "logk_ba_1kb": lba, "d": 0.5 * (lab - lba),
                         "logk_ab_25bp": lk25, "z_logsd": _z_logsd(xa, xb, ctx, lab),
                         "diff": [k for k in DIFF_KEYS if (a.get(k) or "") != (b.get(k) or "")]})
    by_exp = {}
    for (a, b), p in zip(pairs, per_pair):
        by_exp.setdefault(b["experiment"], {"pairs": [], "d": [], "z": []})
        by_exp[b["experiment"]]["pairs"].append((a, b))
        by_exp[b["experiment"]]["d"].append(p["d"])
        by_exp[b["experiment"]]["z"].append(p["z_logsd"])
    groups = {}
    for e, g in by_exp.items():
        groups.setdefault(_group(g["pairs"]), []).append(_rms(g["d"]))
    spread = {k: {"n_experiments": len(v), "rms_d": _boot_stat(v, _rms, seed=1)}
              for k, v in groups.items()}
    zs = [z for g in by_exp.values() for z in g["z"] if np.isfinite(z)]
    zstat = {"n_pairs": len(zs), "median": _boot_stat(zs, lambda s: float(np.median(s)), seed=2),
             "p10_p90": [float(np.percentile(zs, 10)), float(np.percentile(zs, 90))] if zs else None}

    # between experiments: pooled training base tracks against their assay Average
    base = [r for r in rows if not r.get("arm_knob") and r.get("unit") == "pooled"
            and r["in_eic"] == "train" and r["assay"] != C.CONTROL]
    between = []
    for r in base:
        ctx = C.load_ctx(chrom, r["assay"])
        if ctx["eta"] is None:
            continue
        lk = L.fit_logk([ctx["eta"]], [C.load_track(r, chrom)], [ctx], block=40)
        between.append({"experiment": r["experiment"], "assay": r["assay"],
                        "assay_class": r["assay_class"], "logk": lk})
    by_assay = {}
    for t in between:
        by_assay.setdefault(t["assay"], []).append(t)
    for a, ts in by_assay.items():
        mu = float(np.mean([t["logk"] for t in ts]))
        for t in ts:
            t["centred"] = t["logk"] - mu
            t["n_assay"] = len(ts)

    def pooled_sd(ts):
        ts = [t for t in ts if t["n_assay"] >= 2]
        if not ts:
            return float("nan")
        ss = sum(t["centred"] ** 2 for t in ts)
        dof = len(ts) - len({t["assay"] for t in ts})
        return float(math.sqrt(ss / max(dof, 1)))

    classes = sorted({t["assay_class"] for t in between})
    sigma = {c: {"n_tracks": sum(1 for t in between if t["assay_class"] == c and t["n_assay"] >= 2),
                 "sigma": _boot_stat([t for t in between if t["assay_class"] == c], pooled_sd,
                                     seed=3)}
             for c in classes}
    sigma["all"] = {"n_tracks": sum(1 for t in between if t["n_assay"] >= 2),
                    "sigma": _boot_stat(between, pooled_sd, seed=4)}
    doc = {"chrom": chrom, "block_bins": 40, "groups": spread, "z": zstat, "sigma": sigma,
           "per_pair": per_pair, "between": between}
    (out / "measure.json").write_text(json.dumps(C._jsonable(doc)) + "\n")
    print(json.dumps(C._jsonable({"groups": spread, "z": zstat, "sigma": sigma}), indent=1))


def part_write(out, jobs, result_dir):
    res = json.loads((out / "score_seed0.json").read_text())
    meas = json.loads((out / "measure.json").read_text())
    s1 = out / "score_seed1.json"
    if s1.exists():
        r1 = json.loads(s1.read_text())
        res["random_seed1"] = {"random": r1["random"], "gain_vs_random": r1["gain_vs_random"]}
    g = meas["groups"]
    nei = g["neither"]["rms_d"]
    # per-experiment RMS of d, by group (same grouping as part_measure)
    by_exp = {}
    for p in meas["per_pair"]:
        e = by_exp.setdefault(p["experiment"], {"d": [], "diff": set()})
        e["d"].append(p["d"])
        e["diff"] |= set(p["diff"])
    grp = {}
    for e in by_exp.values():
        k = ("dropped" if e["diff"] & {"read_length", "run_type"} else "antibody"
             if "antibody" in e["diff"] else "donor" if "donor" in e["diff"] else "neither")
        grp.setdefault(k, []).append(_rms(e["d"]))
    # fitted per-pair log k at 25 bp on chr1 (the estimator of the score's per-pair fit)
    lk = {s: [p["logk_ab_25bp"] for p in meas["per_pair"] if s in ("all", p["in_eic"])]
          for s in ("all", "val")}
    res["measured"] = {"groups": g, "z": meas["z"], "sigma": meas["sigma"],
                       "logk_25bp_chr1": {s: {"n": len(v), "median": float(np.median(v)),
                                              "p10": float(np.percentile(v, 10)),
                                              "p90": float(np.percentile(v, 90))}
                                          for s, v in lk.items()}}
    parts = {"replicates": res}
    rng = np.random.default_rng(5)
    for name in ("antibody", "donor"):
        st = g.get(name, {"n_experiments": 0, "rms_d": [float("nan")] * 3})
        exceeds = bool(np.isfinite(st["rms_d"][0]) and st["rms_d"][0] > nei[2])
        q = {"mode": "measured", "n_held": 0, "n_experiments": st["n_experiments"],
             "rms_d": st["rms_d"], "neither_rms_d": nei, "exceeds_neither_interval": exceeds}
        if not exceeds:
            q["verdict"] = "not testable"
        else:   # two-sample bootstrap of RMS(d) of the group minus the neither group
            a, n = np.array(grp[name]), np.array(grp["neither"])
            bs = [_rms(a[rng.integers(0, a.size, a.size)]) - _rms(n[rng.integers(0, n.size, n.size)])
                  for _ in range(2000)]
            lo, hi = np.percentile(bs, [2.5, 97.5])
            diff = [_rms(a) - _rms(n), float(lo), float(hi)]
            q.update({"rms_d_minus_neither": diff, "gain_vs_identity": diff,
                      "gain_vs_random": diff,
                      "note": "gains here are RMS(d) of this group minus the neither group "
                              "(two-sample bootstrap over experiments), not a transform score"})
        parts[name] = q
    C.write_result(parts, "library", result_dir, jobs)
    print(C.report_table({"parts": parts}))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--part", choices=("score", "measure", "write"), required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--jobs", default="")
    ap.add_argument("--result-dir", default=None)
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    if a.part == "score":
        part_score(out, a.seed)
    elif a.part == "measure":
        part_measure(out)
    else:
        part_write(out, [j for j in a.jobs.split(",") if j], a.result_dir or out)


if __name__ == "__main__":
    main()
