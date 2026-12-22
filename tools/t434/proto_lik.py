"""t434 next/proto_lik: a small proxy of the imputation and calibration columns of board 4.

Board 4 (`icc.p256.v1_7`) is `tools/onion_eval/score.py` on 256 regions. Its imputation and
calibration columns read only the imputation targets of regime `leave_one_assay_out`. This tool
computes the same columns with the same library functions (`onion_eval.metrics`,
`score.pit_curve`, `score.pooled_pit_deviation`) on arrays that the scorer's own code assembles
(`Scorer._job_arrays`), on a subset of the 256 regions. No scorer line is changed.

    python -m tools.t434.proto_lik evalset --base <evalset.json> --chroms chr1,chr8,chr21 --out <json>
        the proxy eval set: the base's regions on the given chromosomes (all regions with
        --chroms all), the leave-one-assay-out imputation targets, no pair and no control target
    python -m tools.t434.proto_lik dump --run <run dir> --evalset <json> --out <npz>
        [--pred-store <dir>]
        one forward pass per window (with --pred-store: the board's stored forwards of the run on
        the board's own eval set, no model); per target the model's NB (n, mu), the truth counts y and the
        two pseudoreplicate halves, plus the region strata, the fragment length d of each target
        (the run's `mm_track_table`; None without one) and the half shares
    python -m tools.t434.proto_lik combine --dumps a.npz,b.npz,c.npz --out <npz>
        the moment-matched seed ensemble of several dumps (the board's ensemble rule)
    python -m tools.t434.proto_lik eval --dump <npz> --out <json> [--regions-of <proxy evalset>]
        [--widen none|bin] [--blocks 8,32]
        the measures (below). --regions-of keeps only the regions of another eval set (the proxy
        cut of a 256-region dump). --widen bin applies idea C per bin before every measure.
    python -m tools.t434.proto_lik collect --evals a.json,b.json,... --base a,b --out <tsv>
        (laptop, stdlib) one row per eval file, the noise floor = 2 x SD over the --base files

Measures of `eval` (keys of the output's `macro`; each is the mean over the scorable assays of a
per-assay value, as the board's `macro`):
  count_crps, count_crps_oracle_scaled, count_crps_scale_error   mean over the assay's targets of
        `metrics.crps_split`
  pit_deviation_pooled, pit_deviation_worst_stratum   `score.pooled_pit_deviation` of the assay's
        targets, over all bins and the maximum over the region strata
  specific_variance_recovered_above_noise   `metrics.shared_specific` + `metrics.noise_floor` +
        `metrics.specific_variance_recovered` in counts_log1p, per assay
  predicted_over_replicate_variance   mean over targets of `metrics.variance_ratio` (pooled)
Not computed: r_spec and the CRPS skill (they need the training position average).

Idea C (`--widen bin`, and the block measures). A target is a pileup of reads extended to the
fragment length d, read at the bin centre, so a read adds 1 to f = d / 25 neighboring bins. For
Poisson read starts the sum of k neighboring bins has variance g(k, f) x its mean, with
g = E[c^2] / E[c], c the number of the block's bins that one read covers (`sharing_factor`):
g(1, f) = 1 and g -> f for k >> f. The formula reads only d from the metadata; nothing is fitted.
  --widen bin          the naive per-bin form: var = f mu + mu^2 / n (n' = mu^2 / (var - mu))
  block measures       per block size k, the PIT deviation and the ratio (mean predicted variance) /
                       (mean squared error) of block sums under three predicted variances:
                       `indep` sum(mu + mu^2/n); `sharing` g sum(mu) + sum(mu^2/n);
                       `sharing_comono` g sum(mu) + (sum(mu / sqrt(n)))^2 (model error fully
                       shared inside a block). Macro over the scorable assays, pooled per assay.

Diagnosis D (`diag` in the output): per assay and Haar level, the specific parts of the truth
variance V, the prediction P, the cross term C, the error E and the noise N, after the scorer's
monotone calibration of the prediction (`shared_specific(calibrated=True)`).
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import statistics
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
REGIME = "leave_one_assay_out"
SPACE = "counts_log1p"
BIN_BP = 25.0
MACRO_KEYS = ("count_crps", "count_crps_oracle_scaled", "count_crps_scale_error",
              "pit_deviation_pooled", "pit_deviation_worst_stratum",
              "specific_variance_recovered_above_noise", "predicted_over_replicate_variance")
N_MAX = 1e4


def log(msg):
    print(f"[t434.proto_lik {time.strftime('%H:%M:%S')}] {msg}", file=sys.stderr, flush=True)


def _tools_path():
    for p in (ROOT / "tools", ROOT / "src"):
        if str(p) not in sys.path:
            sys.path.insert(0, str(p))


def sharing_factor(k: int, f: float) -> float:
    """g(k, f) = E[c^2] / E[c]: c = the number of bins of a block of k bins that one read covers,
    for a read that covers f consecutive bins (f real: floor(f) and floor(f) + 1 mixed) and starts
    uniformly. g(1, f) = 1; g(k, f) -> f for k >> f."""
    def sums(m: int):
        s1 = s2 = 0
        for start in range(-m + 1, k):
            c = min(start + m, k) - max(start, 0)
            s1 += c
            s2 += c * c
        return s1, s2
    lo = max(1, int(math.floor(f)))
    w = min(max(f - lo, 0.0), 1.0)
    a1, a2 = sums(lo)
    b1, b2 = sums(lo + 1)
    return ((1 - w) * a2 + w * b2) / ((1 - w) * a1 + w * b1)


# ------------------------------------------------------------------------------------ evalset
def cmd_evalset(a) -> int:
    ev = json.loads(Path(a.base).read_text(encoding="utf-8"))
    chroms = None if a.chroms == "all" else set(a.chroms.split(","))
    ev["regions"] = [r for r in ev["regions"] if chroms is None or r[0] in chroms]
    ev["imputation_targets"] = [t for t in ev["imputation_targets"] if t["regime"] == REGIME]
    ev["control_targets"] = []
    ev["correction_pairs"] = []
    ev["replicate_pairs"] = []
    ev["_t434_proto_lik"] = f"proxy of {a.base}: chromosomes {a.chroms}, {REGIME} targets, no pairs"
    out = Path(a.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(ev, indent=1) + "\n", encoding="utf-8")
    log(f"wrote {out}: {len(ev['regions'])} regions, {len(ev['imputation_targets'])} targets")
    return 0


# ------------------------------------------------------------------------------------ dump
def cmd_dump(a) -> int:
    import numpy as np
    _tools_path()
    from minicandi.registry import load_run
    from onion_eval import score as S
    S.set_threads()
    S.tf32_off()
    if a.pred_store:           # the board's own stored forwards of the run: no model is built
        config = S.run_config(a.run)
        sc = S.Scorer(a.evalset, main="model", config=config, pred_store=a.pred_store,
                      store_run=a.run, run_tables_sha256=S.run_tables_sha256(a.run), log=log)
        sc._open_inputs()
        table = {}
        if config.get("mm_track_table"):
            from minicandi.mm_head import load_track_table
            table = load_track_table(config["mm_track_table"])
    else:
        model, config = load_run(a.run)
        sc = S.Scorer(a.evalset, main="model", model=model, config=config, device="cpu",
                      run_tables_sha256=S.run_tables_sha256(a.run), log=log)
        table = getattr(model, "mm_table", None) or {}
    sc._needs_predicted_control = lambda job: False        # count space only: no control forward
    imp, _, _, _ = sc.jobs()
    jobs = sorted((j for j in imp if j["regime"] == REGIME), key=lambda j: (j["assay"], j["target"]))
    out, meta = {}, []
    for i, job in enumerate(jobs):
        t0 = time.time()
        A = sc._job_arrays(job, ())
        row = sc._row(job["target"])
        halves = sc._halves_ok(row)
        out[f"n/{i}"] = A["main.n"].astype(np.float32)
        out[f"mu/{i}"] = A["main.mu"].astype(np.float32)
        out[f"y/{i}"] = A["y"].astype(np.int32)
        if halves:
            out[f"pr1/{i}"] = A["pr1"].astype(np.int32)
            out[f"pr2/{i}"] = A["pr2"].astype(np.int32)
        rec = table.get(job["target"])
        meta.append({"target": job["target"], "assay": job["assay"], "cell": job["cell"],
                     "has_halves": bool(halves), "shares": list(S._half_shares(row)) if halves else None,
                     "d": float(rec[0]) if rec else None})
        log(f"{i + 1}/{len(jobs)} {job['assay']} {job['target']} {time.time() - t0:.0f} s")
    names = sorted(sc.strata)
    head = {"run": str(Path(a.run).resolve()), "evalset": str(sc.evalset_path),
            "evalset_sha256": S.sha256_file(sc.evalset_path), "regions": sc.regions,
            "region_bins": sc.rb, "targets": meta, "strata": names,
            "scorable": sc.ev.get("scorable", {}).get("imputation", [])}
    if names:
        out["strata"] = np.packbits(np.stack([sc.strata[k] for k in names]), axis=1)
    p = Path(a.out)
    p.parent.mkdir(parents=True, exist_ok=True)
    tmp = p.with_name(p.name + ".tmp.npz")
    np.savez_compressed(tmp, head=np.array(json.dumps(head)), **out)
    tmp.replace(p)
    log(f"wrote {p}: {len(jobs)} targets, {len(sc.regions)} regions")
    return 0


# ------------------------------------------------------------------------------------ combine
def cmd_combine(a) -> int:
    """The moment-matched NB of several dumps of the same targets and regions (the board's seed
    ensemble rule, `onion_eval.ensemble_store.moment_match`): mean m = mean_k mu_k, variance
    mean_k (mu_k + mu_k^2 / n_k) + var_k(mu_k), n = m^2 / (variance - m)."""
    import numpy as np
    zs = [np.load(p, allow_pickle=False) for p in a.dumps.split(",")]
    heads = [json.loads(str(z["head"])) for z in zs]
    ids = [[t["target"] for t in h["targets"]] for h in heads]
    if any(i != ids[0] or h["regions"] != heads[0]["regions"] for i, h in zip(ids, heads)):
        raise SystemExit("the dumps do not hold the same targets and regions")
    out = {k: zs[0][k] for k in zs[0].files if k != "head" and not k.startswith(("n/", "mu/"))}
    for i in range(len(ids[0])):
        mu = np.stack([z[f"mu/{i}"].astype(np.float64) for z in zs])
        n = np.stack([z[f"n/{i}"].astype(np.float64) for z in zs])
        m = mu.mean(0)
        extra = (mu * mu / n).mean(0) + mu.var(0)
        out[f"mu/{i}"] = m.astype(np.float32)
        out[f"n/{i}"] = np.clip(m * m / np.maximum(extra, 1e-300), 1e-3, 1e30).astype(np.float32)
    head = dict(heads[0], run="moment-matched ensemble of " + ", ".join(h["run"] for h in heads))
    p = Path(a.out)
    tmp = p.with_name(p.name + ".tmp.npz")
    np.savez_compressed(tmp, head=np.array(json.dumps(head)), **out)
    tmp.replace(p)
    log(f"wrote {p}: {len(zs)} members")
    return 0


# ------------------------------------------------------------------------------------ eval
def widen_bin(n, mu, f: float):
    """Idea C per bin: variance f mu + mu^2 / n, as an NB size."""
    import numpy as np
    extra = (f - 1.0) * mu + mu * mu / n
    return np.clip(mu * mu / np.maximum(extra, 1e-300), 1e-3, N_MAX)


def block_stats(n, mu, y, k: int, f, rb: int) -> dict:
    """Block sums of k bins inside each region: {variant: (pit curve, count, pred var, sq err)}."""
    import numpy as np
    from onion_eval import score as S
    m = (rb // k) * k
    cut = lambda x: x.reshape(-1, rb)[:, :m].reshape(-1, k)   # noqa: E731
    mu_b, y_b = cut(mu).sum(1), cut(y).sum(1)
    ex = cut(mu * mu / n).sum(1)
    co = cut(mu / np.sqrt(n)).sum(1) ** 2
    g = 1.0 if f is None else sharing_factor(k, f)
    var = {"indep": mu_b + ex, "sharing": g * mu_b + ex, "sharing_comono": g * mu_b + co}
    out = {}
    for name, v in var.items():
        nb = np.clip(mu_b * mu_b / np.maximum(v - mu_b, 1e-300), 1e-3, 1e6)
        out[name] = (S.pit_curve(nb, mu_b, y_b), int(y_b.size), float(v.mean()),
                     float(np.mean((y_b - mu_b) ** 2)))
    return out


def cmd_eval(a) -> int:
    import numpy as np
    _tools_path()
    from onion_eval import metrics as Mx
    from onion_eval import score as S
    z = np.load(a.dump, allow_pickle=False)
    head = json.loads(str(z["head"]))
    rb, regions = int(head["region_bins"]), [tuple(r) for r in head["regions"]]
    keep = np.ones(len(regions), bool)
    if a.regions_of:
        want = {tuple(r) for r in json.loads(Path(a.regions_of).read_text())["regions"]}
        keep = np.array([r in want for r in regions])
        if int(keep.sum()) != len(want):
            raise SystemExit(f"{a.regions_of}: {len(want) - int(keep.sum())} regions are not in the dump")
    sel = np.repeat(keep, rb)
    names = head["strata"]
    strata = {}
    if names:
        bits = np.unpackbits(z["strata"], axis=1)[:, :len(regions) * rb].astype(bool)
        strata = {k: bits[i][sel] for i, k in enumerate(names)}
    blocks = [int(k) for k in a.blocks.split(",") if k]
    by_assay: dict = {}
    for i, t in enumerate(head["targets"]):
        by_assay.setdefault(t["assay"], []).append(i)
    per_target, per_assay, diag, blk = {}, {}, {}, {}
    for assay, idx in sorted(by_assay.items()):
        T, P, cells, Ns, recs = [], [], [], [], []
        pit = {k: [] for k in ("pooled", *strata)}
        bacc: dict = {}
        for i in idx:
            t = head["targets"][i]
            n = z[f"n/{i}"].astype(np.float64)[sel]
            mu = z[f"mu/{i}"].astype(np.float64)[sel]
            y = z[f"y/{i}"].astype(np.float64)[sel]
            f = None if t["d"] is None else t["d"] / BIN_BP
            if a.widen == "bin":
                if f is None:
                    raise SystemExit(f"{t['target']}: no fragment length in the dump")
                n = widen_bin(n, mu, f)
            c = Mx.crps_split(n, mu, y)
            r = {"assay": assay, "cell": t["cell"], "d": t["d"], "crps": c["crps"],
                 "oracle_scaled": c["oracle_scaled"], "scale_error": c["scale_error"],
                 "mean_y": float(y.mean()), "mean_mu": float(mu.mean())}
            pit["pooled"].append((S.pit_curve(n, mu, y), int(y.size)))
            for k, m in strata.items():
                if m.any():
                    pit[k].append((S.pit_curve(n[m], mu[m], y[m]), int(m.sum())))
            ts = Mx.to_space(y, SPACE)
            r["N"] = r["variance_ratio"] = None
            if t["has_halves"]:
                f1, f2 = t["shares"]
                p1 = z[f"pr1/{i}"].astype(np.float64)[sel]
                p2 = z[f"pr2/{i}"].astype(np.float64)[sel]
                nf = Mx.noise_floor(Mx.to_space(p1, SPACE, rescale=1.0 / f1),
                                    Mx.to_space(p2, SPACE, rescale=1.0 / f2), ts,
                                    shares=(f1, f2), return_levels=True)
                if not nf["reason"]:
                    r["N"] = float(nf["N"])
                    r["N_by_level"] = (nf["share"] * nf["energy_share"]).tolist()
                vr = Mx.variance_ratio(n, f1 * mu, p1, p2, None, depth_ratio_b=f1 / f2)
                r["variance_ratio"] = None if S._undef(vr["pooled"]) else float(vr["pooled"])
            T.append(ts)
            P.append(Mx.to_space(mu, SPACE))
            cells.append(t["cell"])
            Ns.append(np.nan if r["N"] is None else r["N"])
            for k in blocks:
                for name, (curve, cnt, pv, se) in block_stats(n, mu, y, k, f, rb).items():
                    bacc.setdefault((k, name), []).append((curve, cnt, pv, se))
            recs.append((t["target"], r))
        ss = Mx.shared_specific(np.stack(T), np.stack(P), np.array(cells), np.array(Ns))
        for j, (tid, r) in enumerate(recs):
            ok = not ss["reason"][j]
            r.update({k: (float(ss[k][j]) if ok else None) for k in ("E_sp", "V_sp", "P_sp", "C_sp")})
            r["level"] = float(ss["level"][j])
            per_target[tid] = r
        inc = [r for _, r in recs if r["N"] is not None and r["E_sp"] is not None]
        rec_v = (Mx.specific_variance_recovered([r["E_sp"] for r in inc], [r["V_sp"] for r in inc],
                                                [r["N"] for r in inc]) if inc else float("nan"))
        vrs = [r["variance_ratio"] for _, r in recs if r["variance_ratio"] is not None]
        strat_dev = {k: S.pooled_pit_deviation(v) for k, v in pit.items() if k != "pooled" and v}
        worst = max(strat_dev, key=strat_dev.get) if strat_dev else None
        per_assay[assay] = {
            "n_targets": len(recs), "n_in_headline1": len(inc),
            "count_crps": float(np.mean([r["crps"] for _, r in recs])),
            "count_crps_oracle_scaled": float(np.mean([r["oracle_scaled"] for _, r in recs])),
            "count_crps_scale_error": float(np.mean([r["scale_error"] for _, r in recs])),
            "pit_deviation_pooled": float(S.pooled_pit_deviation(pit["pooled"])),
            "pit_deviation_worst_stratum": None if worst is None else float(strat_dev[worst]),
            "worst_stratum": worst,
            "specific_variance_recovered_above_noise":
                None if (S._undef(rec_v) or not np.isfinite(rec_v)) else float(rec_v),
            "predicted_over_replicate_variance": float(np.mean(vrs)) if vrs else None}
        if len(inc) == len(recs) and inc:      # diagnosis D: specific parts by Haar level
            j_ok = list(range(len(recs)))
            d = {nm: np.nanmean(ss["by_level"][f"{nm}_sp"][:, j_ok], axis=1).tolist()
                 for nm in ("V", "P", "C", "E")}
            d["N"] = np.mean([r["N_by_level"] for _, r in recs], axis=0).tolist()
            ss_raw = Mx.shared_specific(np.stack(T), np.stack(P), np.array(cells), np.array(Ns),
                                        calibrated=False)
            d["E_uncalibrated"] = np.nanmean(ss_raw["by_level"]["E_sp"], axis=1).tolist()
            d["shared"] = {nm: np.nanmean(ss["by_level"][f"{nm}_sh"], axis=1).tolist()
                           for nm in ("V", "P", "C", "E")}
            diag[assay] = d
        blk[assay] = {f"{k}/{name}": {
            "pit_deviation": float(S.pooled_pit_deviation([(c, n_) for c, n_, _, _ in v])),
            "pred_var_over_sq_err": float(np.average([pv for _, _, pv, _ in v], weights=[n_ for _, n_, _, _ in v])
                                          / np.average([se for _, _, _, se in v], weights=[n_ for _, n_, _, _ in v]))}
            for (k, name), v in bacc.items()}
        log(f"{assay}: " + " ".join(f"{k}={v:.4f}" for k, v in per_assay[assay].items()
                                    if isinstance(v, float)))
    scorable = [x for x in head["scorable"] if x in per_assay]
    macro = {}
    for k in MACRO_KEYS:
        vals = [per_assay[x][k] for x in scorable if per_assay[x][k] is not None]
        macro[k] = {"value": float(np.mean(vals)) if vals else None, "n_assays": len(vals)}
    macro_blk = {}
    for key in sorted({k for x in scorable for k in blk[x]}):
        macro_blk[key] = {m: float(np.mean([blk[x][key][m] for x in scorable]))
                          for m in ("pit_deviation", "pred_var_over_sq_err")}
    res = {"dump": str(a.dump), "run": head["run"], "widen": a.widen, "n_regions": int(keep.sum()),
           "regions_of": a.regions_of, "scorable": scorable, "macro": macro, "blocks": macro_blk,
           "per_assay": per_assay, "per_target": per_target, "diag": diag, "blocks_per_assay": blk}
    out = Path(a.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(res, indent=1) + "\n", encoding="utf-8")
    log(f"wrote {out}: " + " ".join(f"{k}={v['value']}" for k, v in macro.items()))
    return 0


# ------------------------------------------------------------------------------------ collect
def floor_of(values: list) -> float:
    """2 x the sample standard deviation (the noise floor of a set of baseline seeds)."""
    if len(values) < 2:
        raise ValueError("the noise floor needs at least 2 baseline seeds")
    return 2.0 * statistics.stdev(values)


def cmd_collect(a) -> int:
    files = [Path(p) for p in a.evals.split(",") if p]
    base = set(a.base.split(","))
    rows = []
    for p in files:
        d = json.loads(p.read_text(encoding="utf-8"))
        rows.append({"name": p.stem, **{k: d["macro"][k]["value"] for k in MACRO_KEYS}})
    bs = [r for r in rows if r["name"] in base]
    cols = ["name", *MACRO_KEYS]
    mean = {"name": "baseline_mean", **{k: statistics.mean(r[k] for r in bs) for k in MACRO_KEYS}}
    fl = {"name": "noise_floor_2sd", **{k: floor_of([r[k] for r in bs]) for k in MACRO_KEYS}}
    out = Path(a.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    with open(out, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t")
        w.writeheader()
        for r in rows + [mean, fl]:
            w.writerow({k: (r[k] if k == "name" else f"{r[k]:.6g}") for k in cols})
    print(out.read_text())
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("evalset")
    s.add_argument("--base", required=True)
    s.add_argument("--chroms", default="chr1,chr8,chr21")
    s.add_argument("--out", required=True)
    s.set_defaults(fn=cmd_evalset)
    s = sub.add_parser("dump")
    s.add_argument("--run", required=True)
    s.add_argument("--evalset", required=True)
    s.add_argument("--out", required=True)
    s.add_argument("--pred-store", default=None)
    s.set_defaults(fn=cmd_dump)
    s = sub.add_parser("combine")
    s.add_argument("--dumps", required=True)
    s.add_argument("--out", required=True)
    s.set_defaults(fn=cmd_combine)
    s = sub.add_parser("eval")
    s.add_argument("--dump", required=True)
    s.add_argument("--out", required=True)
    s.add_argument("--regions-of", default=None)
    s.add_argument("--widen", default="none", choices=("none", "bin"))
    s.add_argument("--blocks", default="8,32")
    s.set_defaults(fn=cmd_eval)
    s = sub.add_parser("collect")
    s.add_argument("--evals", required=True)
    s.add_argument("--base", required=True)
    s.add_argument("--out", required=True)
    s.set_defaults(fn=cmd_collect)
    a = ap.parse_args(argv)
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
