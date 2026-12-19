"""Zero-shot baseline: tables from the score files (laptop, stdlib only).

    python3 zs_analyze.py            (run in this folder; reads scores/, scores2/, lists/; writes tables/)

Score folders (one <track>.json of zs_score.py per library):
  scores2/zs_rec, zs_cap              the zero-shot model on the 44 left-out libraries, official truth,
                                      at the recorded depth and at the run-type tag cap; all variants
  scores/zs_foldin, foldmodel_foldin, fullmodel_foldin        (recorded depth)
  scores2/zs_foldin_cap, foldmodel_foldin_cap, fullmodel_foldin_cap
                                      9 libraries, the library fold's inputs: zero-shot model,
                                      library-fold model, full model seed 0; model alone
  scores2/pe_view_{rec,cap}, se_view_{rec,cap}   the 6 paired-end or mixed libraries, each view
                                      against the track built from its own counts
Every difference is paired by library; SE is the standard error over libraries.
"""
import csv
import json
import math
from pathlib import Path

H = Path(__file__).resolve().parent
ORDER = ("model", "blend_0.625", "blend_0.25", "blend_0.0", "mm_0.625", "mm_0.25", "qm_0.625", "qm_0.25", "qm_0.0")
NAMES = {"model": "model alone", "blend_0.625": "plain blend, model share 0.625",
         "blend_0.25": "plain blend, model share 0.25", "blend_0.0": "ridge alone",
         "mm_0.625": "mean-matched blend, share 0.625", "mm_0.25": "mean-matched blend, share 0.25",
         "qm_0.625": "shape-only blend, share 0.625", "qm_0.25": "shape-only blend, share 0.25",
         "qm_0.0": "ridge rank order, model heights"}
CELL = {"C12": "DND-41", "C24": "K562", "C31": "NCI-H929", "C46": "trophoblast cell"}


def load(d):
    d = H / d
    return {p.stem: json.loads(p.read_text()) for p in sorted(d.glob("*.json"))} if d.is_dir() else {}


def lm(v):
    return math.log(max(v["mse_over_var"], 1e-12))


def ls(v):
    return math.log(v["best_slope"]) if v["best_slope"] > 0 else float("nan")


def stat(xs):
    xs = [x for x in xs if x == x]
    n = len(xs)
    if n == 0:
        return float("nan"), float("nan"), 0
    m = sum(xs) / n
    se = math.sqrt(sum((x - m) ** 2 for x in xs) / (n - 1) / n) if n > 1 else float("nan")
    return m, se, n


def med(xs):
    xs = sorted(xs)
    n = len(xs)
    return float("nan") if not n else (xs[n // 2] if n % 2 else 0.5 * (xs[n // 2 - 1] + xs[n // 2]))


def wr(name, rows):
    if not rows:
        return
    (H / "tables").mkdir(exist_ok=True)
    cols = list(rows[0])
    with open(H / "tables" / name, "w", encoding="utf-8") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(f"{r[c]:.4f}" if isinstance(r[c], float) else str(r[c]) for c in cols) + "\n")
    print("wrote", name, len(rows))


def arm_rows(zs, sel, label, depth, ref="model"):
    rows = []
    for a in ORDER:
        ts = [t for t in sel if a in zs[t]["variants"] and ref in zs[t]["variants"]]
        if not ts:
            continue
        V = [zs[t]["variants"][a] for t in ts]
        B = [zs[t]["variants"][ref] for t in ts]
        dr = [v["r"] - b["r"] for v, b in zip(V, B)]
        dm = [lm(v) - lm(b) for v, b in zip(V, B)]
        m, se, n = stat(dr)
        m2, se2, _ = stat(dm)
        rows.append({"depth": depth, "set": label, "variant": NAMES[a], "reference": NAMES[ref], "n": n,
                     "mean_r": stat([v["r"] for v in V])[0], "d_r": m, "se_d_r": se,
                     "n_better_r": sum(x > 0 for x in dr), "n_worse_r": sum(x < 0 for x in dr),
                     "mean_log_mse_over_var": stat([lm(v) for v in V])[0],
                     "d_log_mse_over_var": m2, "se_d_log_mse": se2, "n_better_mse": sum(x < 0 for x in dm),
                     "median_mse_over_var": med([v["mse_over_var"] for v in V]),
                     "median_best_slope": med([v["best_slope"] for v in V]),
                     "mean_abs_log_slope": stat([abs(ls(v)) for v in V])[0]})
    return rows


def main():
    libs = {r["track"]: r for r in csv.DictReader(open(H / "lists" / "libs_zs.tsv"), delimiter="\t")}
    per, arms, groups, mmrows = [], [], [], []
    for depth in ("rec", "cap"):
        zs = load(f"scores2/zs_{depth}")
        if not zs:
            continue
        for t, j in zs.items():
            for name in ORDER:
                x = j["variants"].get(name)
                if x:
                    per.append({"depth": depth, "track": t, "cell_type": CELL[j["cell"]], "assay": j["assay"],
                                "mark_group": libs[t]["mark_group"], "run_type": j["run_type"],
                                "recorded_tags": j["recorded_tags"], "rendered_tags": j["processing"]["tags"],
                                "assay_in_training": int(j["have_ridge"]), "mm_scale": j["mm_scale"] or float("nan"),
                                "variant": name, "r": x["r"], "best_slope": x["best_slope"],
                                "mse_over_var": x["mse_over_var"]})
        seen = sorted(t for t in zs if zs[t]["have_ridge"])
        new = sorted(t for t in zs if not zs[t]["have_ridge"])
        arms += arm_rows(zs, seen, "42 libraries, assay seen in training", depth)
        arms += arm_rows(zs, new, "2 libraries, assay never in training", depth)
        mmrows += arm_rows(zs, seen, "42 libraries", depth, ref="blend_0.25")
        for key in ("mark_group", "cell"):
            for val in sorted({libs[t][key] for t in seen}):
                sel = [t for t in seen if libs[t][key] == val]
                lab = f"{key}={CELL.get(val, val)}"
                groups += arm_rows(zs, sel, lab, depth)
                mmrows += arm_rows(zs, sel, lab, depth, ref="blend_0.25")
        for lab, f in (("single-end", lambda t: zs[t]["run_type"] == "single-ended"),
                       ("paired-end or mixed", lambda t: zs[t]["run_type"] != "single-ended"),
                       ("deeper than the cap", lambda t: zs[t]["recorded_tags"] > zs[t]["processing"]["tags"] or depth == "rec" and False)):
            sel = [t for t in seen if f(t)]
            if sel:
                groups += arm_rows(zs, sel, f"run={lab}", depth)
                mmrows += arm_rows(zs, sel, f"run={lab}", depth, ref="blend_0.25")
    wr("z_per_library.tsv", per)
    wr("z_arms.tsv", arms)
    wr("z_by_group.tsv", groups)
    wr("z_against_plain_blend.tsv", [r for r in mmrows if r["variant"].startswith(("mean-matched", "model alone"))])
    # ---- zero-shot cost
    crow, csum = [], []
    for depth, names in (("rec", ("scores/zs_foldin", "scores/foldmodel_foldin", "scores/fullmodel_foldin")),
                         ("cap", ("scores2/zs_foldin_cap", "scores2/foldmodel_foldin_cap", "scores2/fullmodel_foldin_cap"))):
        z, fo, fu = (load(n) for n in names)
        ts = sorted(set(z) & set(fo) & set(fu))
        if not ts:
            continue
        for t in ts:
            r = {"depth": depth, "track": t, "cell_type": CELL[z[t]["cell"]], "assay": z[t]["assay"],
                 "run_type": z[t]["run_type"], "n_inputs": len(z[t]["inputs"]),
                 "same_inputs": int(z[t]["inputs"] == fo[t]["inputs"] == fu[t]["inputs"])}
            for k, s in (("zero_shot", z), ("library_fold", fo), ("full", fu)):
                x = s[t]["variants"]["model"]
                r[f"r_{k}"] = x["r"]; r[f"slope_{k}"] = x["best_slope"]; r[f"mse_over_var_{k}"] = x["mse_over_var"]
            crow.append(r)
        for lab, sel in (("9 libraries", ts), ("8 libraries, assay seen in training", [t for t in ts if t != "C31M11"])):
            for a, b, sa, sb in (("zero-shot model", "library-fold model", z, fo), ("zero-shot model", "full model, seed 0", z, fu),
                                 ("library-fold model", "full model, seed 0", fo, fu)):
                dr = [sa[t]["variants"]["model"]["r"] - sb[t]["variants"]["model"]["r"] for t in sel]
                dm = [lm(sa[t]["variants"]["model"]) - lm(sb[t]["variants"]["model"]) for t in sel]
                m, se, n = stat(dr); m2, se2, _ = stat(dm)
                csum.append({"depth": depth, "set": lab, "comparison": f"{a} minus {b}", "n": n,
                             "mean_r_first": stat([sa[t]["variants"]["model"]["r"] for t in sel])[0],
                             "mean_r_second": stat([sb[t]["variants"]["model"]["r"] for t in sel])[0],
                             "d_r": m, "se_d_r": se, "n_first_worse_r": sum(x < 0 for x in dr),
                             "d_log_mse_over_var": m2, "se_d_log_mse": se2, "n_first_worse_mse": sum(x > 0 for x in dm)})
    wr("cost_per_library.tsv", crow)
    wr("cost.tsv", csum)
    # ---- yardstick P
    prow, psum = [], []
    for depth in ("rec", "cap"):
        pe, se_ = load(f"scores2/pe_view_{depth}"), load(f"scores2/se_view_{depth}")
        ts = sorted(set(pe) & set(se_))
        for name in ORDER:
            tt = [t for t in ts if name in pe[t]["variants"] and name in se_[t]["variants"]]
            if not tt:
                continue
            dr, dsl, dcr, dcs, dmm = [], [], [], [], []
            for t in tt:
                a, b = pe[t]["variants"][name], se_[t]["variants"][name]
                prow.append({"depth": depth, "track": t, "assay": pe[t]["assay"], "run_type": pe[t]["run_type"],
                             "variant": name, "tags_pe": pe[t]["processing"]["tags"], "tags_se": se_[t]["processing"]["tags"],
                             "r_pe": a["r"], "r_se": b["r"], "slope_pe": a["best_slope"], "slope_se": b["best_slope"],
                             "mse_over_var_pe": a["mse_over_var"], "mse_over_var_se": b["mse_over_var"],
                             "counts_r_pe": a["counts"]["r"], "counts_r_se": b["counts"]["r"],
                             "counts_slope_pe": a["counts"]["best_slope"], "counts_slope_se": b["counts"]["best_slope"]})
                dr.append(a["r"] - b["r"]); dsl.append(ls(a) - ls(b)); dmm.append(lm(a) - lm(b))
                dcr.append(a["counts"]["r"] - b["counts"]["r"])
                dcs.append(math.log(a["counts"]["best_slope"] / b["counts"]["best_slope"]))
            (m, s, n), (m2, s2, _), (m3, s3, _), (m4, s4, _), (m5, s5, _) = stat(dr), stat(dsl), stat(dcr), stat(dcs), stat(dmm)
            A = [pe[t]["variants"][name] for t in tt]; B = [se_[t]["variants"][name] for t in tt]
            psum.append({"depth": depth, "variant": NAMES[name], "n": n,
                         "mean_r_pe": stat([x["r"] for x in A])[0], "mean_r_se": stat([x["r"] for x in B])[0],
                         "d_r": m, "se_d_r": s,
                         "mean_log_slope_pe": stat([ls(x) for x in A])[0], "mean_log_slope_se": stat([ls(x) for x in B])[0],
                         "d_log_slope": m2, "se_d_log_slope": s2, "limit_log_1.25": math.log(1.25),
                         "mean_log_mse_pe": stat([lm(x) for x in A])[0], "mean_log_mse_se": stat([lm(x) for x in B])[0],
                         "d_log_mse": m5, "se_d_log_mse": s5,
                         "counts_d_r": m3, "counts_se_d_r": s3, "counts_d_log_slope": m4, "counts_se_d_log_slope": s4})
    wr("p_per_library.tsv", prow)
    wr("p.tsv", psum)
    # ---- second route: official truth against count-built truth on the paired-end views (recorded depth)
    zs, pe = load("scores2/zs_rec"), load("scores2/pe_view_rec")
    chk = []
    for t in sorted(set(zs) & set(pe)):
        for name in ORDER:
            if name in zs[t]["variants"] and name in pe[t]["variants"]:
                a, b = zs[t]["variants"][name], pe[t]["variants"][name]
                chk.append({"track": t, "variant": name, "r_official": a["r"], "r_count_built": b["r"],
                            "slope_official": a["best_slope"], "slope_count_built": b["best_slope"]})
    wr("check_truths.tsv", chk)
    # ---- second route: chr8 against chr21
    def r_of(s):
        n = s["n"]; mx, my = s["sx"] / n, s["sy"] / n
        return (s["sxy"] / n - mx * my) / math.sqrt((s["sxx"] / n - mx * mx) * (s["syy"] / n - my * my))
    cc = []
    for depth in ("rec", "cap"):
        zs = load(f"scores2/zs_{depth}")
        seen = [t for t in zs if zs[t]["have_ridge"]]
        for a in ORDER[1:]:
            for c in ("chr8", "chr21"):
                d = [r_of(zs[t]["variants"][a]["by_chrom"][c]) - r_of(zs[t]["variants"]["model"]["by_chrom"][c]) for t in seen]
                m, s, n = stat(d)
                cc.append({"depth": depth, "variant": NAMES[a], "chrom": c, "n": n, "d_r": m, "se_d_r": s,
                           "n_better": sum(x > 0 for x in d)})
    wr("check_by_chrom.tsv", cc)


if __name__ == "__main__":
    main()
