"""t434 next/proto_height: tables.md from the rows in rows/ (stdlib only).

    python analyze.py            # run from this folder; writes tables.md and numbers.json

rows/final.tsv   core statistics of the three final models (sets val, expo, widen)
rows/arms.tsv    core statistics of the pilot models on the 12 fault libraries (set = arm name;
                 sources b0..b3 of set sg_base are the baseline seeds)
rows/guard.tsv   the same on the 15 validation experiments
rows/sweep.tsv   final models at a changed request (set = dm2, dm1, dp1, flip; chr21 only)
rows/ref21.tsv   final models at the unchanged request on chr21 (the sweep's reference)
tablestat.tsv    census of the count tables
"""
import csv
import json
import math
import statistics as st
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
ATAC = ("C02M01", "C20M01", "C35M01", "C45M01")
PE = ("C31M03", "C31M18", "C31M20", "C31M21")
SE = ("C12M03", "C02M18", "C02M20", "C12M21")


def rd(name):
    p = HERE / name
    if not p.is_file():
        return []
    with open(p, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def fl(r, k):
    try:
        return float(r[k])
    except (KeyError, ValueError, TypeError):
        return float("nan")


def gm(v):
    v = [x for x in v if x == x and x > 0]
    return math.exp(sum(math.log(x) for x in v) / len(v)) if v else float("nan")


def med_rng(v):
    v = sorted(x for x in v if x == x)
    return f"{st.median(v):.2f} [{v[0]:.2f}, {v[-1]:.2f}]" if v else "-"


def group_of(r):
    a = r["assay_class"]
    cls = r["assay"] if a.startswith("accessibility") else a.replace("_", " ")
    return cls, r["run_type"].replace("-ended", ""), r["in_eic"]


def table(head, rows):
    out = ["| " + " | ".join(head) + " |", "|" + "---|" * len(head)]
    out += ["| " + " | ".join(str(c) for c in r) + " |" for r in rows]
    return "\n".join(out) + "\n"


def main():
    md, num = [], {}
    # ------------------------------------------------------------------ census
    ts = rd("tablestat.tsv")
    g = defaultdict(list)
    for r in ts:
        cls = "control" if r["assay_class"] == "control" else (
            r["assay"] if r["assay_class"].startswith("acc") else r["assay_class"].replace("_", " "))
        g[(cls, r["run_type"].replace("-ended", ""), r["view"].split(".")[-1], r["in_eic"])].append(r)
    rows = []
    for k, v in sorted(g.items()):
        rows.append([*k, len(v), med_rng([fl(r, "unit_ratio") for r in v]),
                     f"{st.median(fl(r, 'depth_reads') for r in v) / 1e6:.0f}",
                     med_rng([fl(r, "core_top1") for r in v]),
                     f"{st.median(fl(r, 'core_max') for r in v):.0f}"])
    md.append("## 1. Census of the count tables (`tablestat.tsv`)\n\n"
              "unit = (count total over chr1..22, X) x 25 / (recorded reads x extension length). "
              "1 means one extended tag per recorded read. Measured core = count x 2.7e9 / "
              "(reads x extension), on chr1 + chr8 + chr21.\n\n"
              + table(["assay", "run type", "view", "role", "n", "unit, median [min, max]",
                       "median reads (M)", "top-1% mean of the measured core, median [min, max]",
                       "median of the largest core value"], rows))
    num["unit_ratio_min_max"] = [min(fl(r, "unit_ratio") for r in ts), max(fl(r, "unit_ratio") for r in ts)] if ts else None

    # ------------------------------------------------------------------ final models
    fin = rd("rows/final.tsv")
    seen, uniq = set(), []
    for r in fin:                         # a library may be in two sets; keep the first
        k = (r["track"], r["source"])
        if k not in seen:
            seen.add(k)
            uniq.append(r)
    fin = uniq
    for src in ("ens", "seed0", "seed1", "seed2"):
        g = defaultdict(list)
        for r in fin:
            if r["source"] == src:
                g[group_of(r)].append(r)
        rows = []
        for k, v in sorted(g.items()):
            rows.append([*k, len(v), med_rng([fl(r, "ratio_mean") for r in v]),
                         med_rng([fl(r, "ratio_top1") for r in v]),
                         med_rng([fl(r, "calib_pred_top1") for r in v]),
                         med_rng([fl(r, "sig_ratio_top1") for r in v]),
                         med_rng([fl(r, "sig_ratio_mean") for r in v]),
                         sum(1 for r in v if fl(r, "calib_pred_top1") > 1.5),
                         sum(1 for r in v if fl(r, "calib_pred_top1") < 0.67)])
            if src == "ens":
                num["final_ens/" + "/".join(k)] = {
                    "n": len(v), "top1_count_median": st.median(fl(r, "ratio_top1") for r in v),
                    "calib_top1_median": st.median(fl(r, "calib_pred_top1") for r in v)}
        md.append(f"## 2. Final models, source {src} (`rows/final.tsv`)\n\n"
                  "Median [min, max] over the experiments of a group. Count space: the model's count "
                  "mean at the recorded depth against the measured counts. `top 1%` = top-1% mean of "
                  "the model / top-1% mean of the data. `at the model's top 1%` = model / data, both "
                  "averaged over the bins that the model ranks in its top 1% (1 = calibrated). Signal "
                  "space: model alone, run-type tag cap, against the official track.\n\n"
                  + table(["assay", "run type", "role", "n", "whole track, count",
                           "top 1%, count", "at the model's top 1%, count", "top 1%, signal",
                           "whole track, signal", "n above 1.5 at the model's top", "n below 0.67"],
                          rows))
    rows = []
    for r in sorted(fin, key=lambda r: (group_of(r), r["track"], r["source"])):
        if r["track"] in ATAC + PE or r["assay_class"].startswith("acc"):
            rows.append([r["track"], r["assay"], r["run_type"].replace("-ended", ""), r["in_eic"],
                         f"{fl(r, 'tags') / 1e6:.0f}", r["source"], f"{fl(r, 'ratio_mean'):.2f}",
                         f"{fl(r, 'ratio_top1'):.2f}", f"{fl(r, 'calib_pred_top1'):.2f}",
                         f"{fl(r, 'sig_ratio_top1'):.2f}", f"{fl(r, 'nocap_ratio_top1'):.2f}",
                         f"{fl(r, 'v_top1'):.1f}", f"{fl(r, 'yv_top1'):.1f}", f"{fl(r, 'v_max'):.0f}",
                         f"{fl(r, 'yv_max'):.0f}"])
    md.append("## 3. Final models, accessibility and paired-end histone libraries, per seed\n\n"
              + table(["track", "assay", "run type", "role", "reads (M)", "source",
                       "whole track, count", "top 1%, count", "at the model's top 1%",
                       "top 1%, signal, tag cap", "top 1%, signal, no cap", "core top-1% mean",
                       "measured core top-1% mean", "largest core", "largest measured core"], rows))
    # depth trend, histone, ens
    pts = [(math.log2(fl(r, "tags")), math.log(fl(r, "calib_pred_top1")), r) for r in fin
           if r["source"] == "ens" and "histone" in r["assay_class"] and fl(r, "calib_pred_top1") > 0]
    if len(pts) > 3:
        for name, sel in (("all histone", pts),
                          ("single-end histone", [p for p in pts if p[2]["run_type"].startswith("single")])):
            x = [p[0] for p in sel]
            y = [p[1] for p in sel]
            mx, my = st.mean(x), st.mean(y)
            sxx = sum((a - mx) ** 2 for a in x)
            b = sum((a - mx) * (c - my) for a, c in zip(x, y)) / sxx
            res = [c - my - b * (a - mx) for a, c in zip(x, y)]
            se = math.sqrt(sum(e * e for e in res) / (len(x) - 2) / sxx)
            rr = b * math.sqrt(sxx / sum((c - my) ** 2 for c in y))
            num[f"depth_trend/{name}"] = {"n": len(x), "slope_per_doubling": b, "se": se, "r": rr}
            md.append(f"Depth trend, {name} (3-seed mean, n = {len(x)}): log(model / data at the "
                      f"model's top 1%) changes by {b:+.3f} (SE {se:.3f}) per doubling of the reads; "
                      f"r = {rr:+.2f}.\n")

    # ------------------------------------------------------------------ sweep
    sw, ref = rd("rows/sweep.tsv"), rd("rows/ref21.tsv")
    if sw and ref:
        base = {(r["track"], r["source"]): r for r in ref}
        rows = []
        for tag in ("dm2", "dm1", "dp1", "flip", "own"):
            for grp, tracks in (("ATAC-seq", ATAC), ("paired-end histone", PE), ("single-end histone", SE)):
                for src in ("seed0", "seed1", "seed2"):
                    a = [(fl(r, "v_top1") / fl(base[(r["track"], src)], "v_top1"),
                          fl(r, "calib_pred_top1"), fl(base[(r["track"], src)], "calib_pred_top1"))
                         for r in sw if r["set"] == tag and r["source"] == src and r["track"] in tracks
                         and (r["track"], src) in base]
                    if a:
                        rows.append([tag, grp, src, len(a), f"{gm([x[0] for x in a]):.2f}",
                                     f"{gm([x[2] for x in a]):.2f}", f"{gm([x[1] for x in a]):.2f}"])
                        num[f"sweep/{tag}/{grp}/{src}"] = gm([x[0] for x in a])
        md.append("## 4. Covariate sweep of the final models (chr21; `rows/sweep.tsv`)\n\n"
                  "The request was changed and nothing else: dm2 = depth / 4, dm1 = depth / 2, dp1 = "
                  "depth x 2, flip = the run-type flag inverted, own = every covariate is the record of the library itself (the standard request takes laboratory, platform and the other covariates from the typical training experiment of the assay class). The core is a density at the "
                  "requested depth, so a model with an exact depth multiplier gives ratio 1.\n\n"
                  + table(["request", "group", "seed", "n", "core top-1% mean, changed / unchanged "
                           "(geometric mean)", "at the model's top 1%, unchanged",
                           "at the model's top 1%, changed"], rows))

    # ------------------------------------------------------------------ arms
    arms, guard = rd("rows/arms.tsv"), rd("rows/guard.tsv")
    if arms:
        def meas(rows_):
            by = {r["track"]: r for r in rows_}
            def g_(tr, k):
                return gm([fl(by[t], k) for t in tr if t in by])
            return {"atac_top1_count": g_(ATAC, "ratio_top1"), "atac_top1_signal": g_(ATAC, "sig_ratio_top1"),
                    "atac_calib": g_(ATAC, "calib_pred_top1"),
                    "pe_top1_signal": g_(PE, "sig_ratio_top1"), "pe_top1_count": g_(PE, "ratio_top1"),
                    "pe_calib": g_(PE, "calib_pred_top1"), "pe_mean_signal": g_(PE, "sig_ratio_mean"),
                    "se_top1_signal": g_(SE, "sig_ratio_top1"), "se_calib": g_(SE, "calib_pred_top1"),
                    "n": len(by)}
        srcs = defaultdict(list)
        for r in arms:
            srcs[(r["set"], r["source"])].append(r)
        M = {k: meas(v) for k, v in srcs.items()}
        gm_base = defaultdict(list)
        gd = defaultdict(dict)
        for r in guard:
            gd[(r["set"], r["source"])][r["track"]] = fl(r, "sig_mse")
        bkeys = sorted(k for k in gd if k[0] == "sg_base" and k[1].startswith("b"))
        primary = {}

        def score(gd_, bk):
            out = {}
            tracks = sorted(set.intersection(*[set(gd_[k]) for k in bk]))
            bmean = {t: st.mean(gd_[k][t] for k in bk) for t in tracks}
            for k, d in gd_.items():
                tt = [t for t in tracks if t in d]
                if tt:
                    out[k] = (sum(math.log(d[t] / bmean[t]) for t in tt) / len(tt), len(tt))
            return out
        if bkeys:
            primary = score(gd, bkeys)
        # arms whose validation cores hold chr21 only: scored against the baseline on chr21 only
        g21 = defaultdict(dict)
        for r in rd("rows/guard21.tsv"):
            g21[r["source"]][r["track"]] = fl(r, "sig_mse")
        b21 = sorted(k for k in g21 if k[0] == "b" and k[1:].isdigit())
        primary21, floor21 = {}, None
        if b21:
            sc = score(g21, b21)
            primary21 = {(k, "s0"): v for k, v in sc.items() if k not in b21}
            floor21 = 2 * st.stdev([sc[k][0] for k in b21])
        keys = ["atac_top1_count", "atac_calib", "atac_top1_signal", "pe_top1_signal", "pe_calib",
                "pe_top1_count", "pe_mean_signal", "se_top1_signal", "se_calib"]
        base = [M[k] for k in sorted(M) if k[0] == "sg_base" and k[1].startswith("b") and M[k]["n"] >= 12]
        floor, bmu = {}, {}
        if len(base) >= 2:
            for key in keys:
                lv = [math.log(b[key]) for b in base if b[key] == b[key]]
                if len(lv) >= 2:
                    floor[key] = 2 * st.stdev(lv)
                    bmu[key] = st.mean(lv)
            pv = [primary[k][0] for k in bkeys if k in primary]
            if len(pv) >= 2:
                floor["guard"] = 2 * st.stdev(pv)
        rows = []
        for k in sorted(M):
            m = M[k]
            p = primary.get(k) or primary21.get(k)
            rows.append([k[0], k[1], m["n"]] + [f"{m[key]:.2f}" for key in keys]
                        + [f"{p[0]:+.3f} ({p[1]})" if p else "-"])
        rows.append(["baseline", "mean of seeds", len(base)]
                    + [f"{math.exp(bmu[key]):.2f}" if key in bmu else "-" for key in keys] + ["0"])
        rows.append(["noise floor", "2 x SD, log", len(base)]
                    + [f"{floor[key]:.3f}" if key in floor else "-" for key in keys]
                    + [f"{floor['guard']:.3f}" if "guard" in floor else "-"])
        md.append("## 5. Pilot arms on the 12 fault libraries and the guard (`rows/arms.tsv`, "
                  "`rows/guard.tsv`)\n\nGeometric means over the 4 libraries of a group. Guard: mean "
                  "log(mse / mean baseline mse) over the validation experiments (count in brackets).\n\n"
                  + table(["arm", "source", "libraries"] + keys + ["guard"], rows))
        ver = []
        for k in sorted(M):
            if k[0] == "sg_base":
                continue
            m, p = M[k], primary.get(k)
            row = [k[0], k[1]]
            for key in ("atac_top1_count", "pe_top1_signal", "pe_calib"):
                if key in bmu and m[key] == m[key]:
                    d0, d1 = abs(bmu[key]), abs(math.log(m[key]))
                    gain = d0 - d1
                    v = "pass" if gain > floor[key] else ("worse" if gain < -floor[key] else "inside the floor")
                    row += [f"{math.exp(bmu[key]):.2f} to {m[key]:.2f}", f"{gain:+.3f} (floor {floor[key]:.3f})", v]
                    num[f"arm/{k[0]}/{k[1]}/{key}"] = {"value": m[key], "gain": gain, "floor": floor[key], "verdict": v}
                else:
                    row += ["-", "-", "-"]
            if k in primary21:
                p = primary21[k]
                row += [f"{p[0]:+.3f} (chr21 only; floor {floor21:.3f})", "ok" if p[0] <= floor21 else "above the floor"]
                num[f"arm/{k[0]}/{k[1]}/guard"] = {"value": p[0], "floor": floor21, "chr21_only": True}
            elif p and "guard" in floor:
                row += [f"{p[0]:+.3f} (floor {floor['guard']:.3f})", "ok" if p[0] <= floor["guard"] else "above the floor"]
                num[f"arm/{k[0]}/{k[1]}/guard"] = {"value": p[0], "floor": floor["guard"]}
            else:
                row += ["-", "-"]
            ver.append(row)
        md.append("Verdicts by the pass rule of `PREREG.md` (gain = move of |log ratio| toward 0):\n\n"
                  + table(["arm", "source", "ATAC-seq top 1%, count", "gain", "fault 1",
                           "paired-end top 1%, signal", "gain", "fault 2", "paired-end, at the model's top 1%, count (not preregistered as primary)", "gain", "fault 2, second measure", "guard", "guard verdict"], ver))
        b0 = M.get(("sg_base", "b0"))
        if b0:
            rows = [[k[0], k[1]] + [f"{b0[key]:.2f} to {M[k][key]:.2f}" for key in
                                    ("atac_top1_count", "atac_calib", "pe_top1_signal", "pe_calib", "se_calib")]
                    for k in sorted(M) if k[0] != "sg_base" and k[1] == "s0"]
            md.append("Same-seed view (exploratory, no floor): every arm above is seed 0, so the "
                      "baseline pilot of seed 0 is its closest reference.\n\n"
                      + table(["arm", "source", "ATAC-seq top 1%, count", "ATAC-seq at the model's top 1%",
                               "paired-end top 1%, signal", "paired-end at the model's top 1%",
                               "single-end at the model's top 1%"], rows))
        num["floor"] = floor
        num["baseline"] = {k: math.exp(v) for k, v in bmu.items()}
    (HERE / "tables.md").write_text("# Height faults: tables\n\nWritten by `analyze.py`.\n\n" + "\n".join(md))
    (HERE / "numbers.json").write_text(json.dumps(num, indent=1, sort_keys=True))
    print("\n".join(md))


if __name__ == "__main__":
    main()
