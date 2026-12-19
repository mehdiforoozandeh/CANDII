"""Paired-end fold: tables from the score files (laptop, stdlib only).

    python3 pe_analyze.py        (run in this folder; reads scores/, writes tables/)

scores/pe_cap, pe_rec          the 11 left-out libraries of the fold model (pe_score.py json)
scores/oldfold_cap, oldfold_rec  the 2 clean paired-end proxies of the existing library fold
Measures per library and form: r, height error = |ln(best slope)|, log error = ln(squared error
over variance), all without shrinkage. Differences are paired per library; SE over libraries.
"""
import csv
import json
import math
from pathlib import Path

H = Path(__file__).resolve().parent
FORMS = {"model": "model alone", "blend_0.25": "plain blend 0.25", "mm_0.25": "mean-matched blend 0.25",
         "blend_0.0": "ridge alone"}
PAIRS = (("blend_0.25", "model"), ("mm_0.25", "model"), ("mm_0.25", "blend_0.25"), ("blend_0.0", "model"),
         ("mm_0.25", "blend_0.0"))
CLS = {"narrow_histone": "histone", "broad_histone": "histone", "accessibility_atac": "ATAC-seq",
       "accessibility_dnase": "DNase-seq"}
RT = {"paired-ended": "paired-end", "mixed": "mixed", "single-ended": "single-end"}
CELLKIND = {"C25": "myeloma line A", "C31": "myeloma line B", "C20": "heart left ventricle", "C45": "testis",
            "C48": "urinary bladder"}


def load(d):
    return {p.stem: json.loads(p.read_text()) for p in sorted((H / d).glob("*.json"))}


def meas(v):
    return {"r": v["r"], "height_err": abs(math.log(v["best_slope"])), "log_slope": math.log(v["best_slope"]),
            "log_err": math.log(v["mse_over_var"]), "best_slope": v["best_slope"],
            "mse_over_var": v["mse_over_var"], "height_ratio": v["height_ratio"]}


def stat(xs):
    n = len(xs)
    m = sum(xs) / n
    se = math.sqrt(sum((x - m) ** 2 for x in xs) / (n - 1) / n) if n > 1 else float("nan")
    return m, se, n


def wr(name, rows):
    (H / "tables").mkdir(exist_ok=True)
    with open(H / "tables" / name, "w", newline="") as fh:
        w = csv.DictWriter(fh, list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def f(x, k=4):
    return "" if x != x else f"{x:.{k}f}"


def main():
    per, summ = [], []
    data = {}
    for folder, setname, depth in (("scores/pe_cap", "new fold", "cap"), ("scores/pe_rec", "new fold", "recorded"),
                                   ("scores/oldfold_cap", "existing fold", "cap"),
                                   ("scores/oldfold_rec", "existing fold", "recorded")):
        for tr, d in load(folder).items():
            assert d["have_ridge"] and d["chroms"] == ["chr1", "chr8", "chr21"], tr
            assert d["training_track_of_this_model"] is False, tr
            m = {k: meas(d["variants"][k]) for k in FORMS}
            lib = {"set": setname, "depth": depth, "track": tr, "cell": CELLKIND[d["cell"]], "assay": d["assay"],
                   "class": CLS[d["assay_class"]], "run_type": RT[d["run_type"]],
                   "recorded_tags_M": f(d["recorded_tags"] / 1e6, 1), "rendered_tags_M": f(d["processing"]["tags"] / 1e6, 1),
                   "rendered_as": d["processing"]["run_type"], "mm_scale": f(d["mm_scale"], 3)}
            data[(setname, depth, tr)] = (lib, m)
            for k, name in FORMS.items():
                per.append({**lib, "form": name, "r": f(m[k]["r"]), "best_slope": f(m[k]["best_slope"], 3),
                            "height_error": f(m[k]["height_err"], 3), "squared_error_over_variance": f(m[k]["mse_over_var"], 3),
                            "log_error": f(m[k]["log_err"], 3), "height_ratio": f(m[k]["height_ratio"], 3)})
    wr("per_library.tsv", per)

    def group(setname, depth, pred):
        return [v for (s, dp, _), v in sorted(data.items()) if s == setname and dp == depth and pred(v[0])]

    groups = [("histone, all", lambda l: l["class"] == "histone"),
              ("histone, paired-end", lambda l: l["class"] == "histone" and l["run_type"] == "paired-end"),
              ("histone, mixed", lambda l: l["class"] == "histone" and l["run_type"] == "mixed"),
              ("histone, myeloma line A", lambda l: l["class"] == "histone" and l["cell"] == "myeloma line A"),
              ("histone, myeloma line B", lambda l: l["class"] == "histone" and l["cell"] == "myeloma line B"),
              ("ATAC-seq", lambda l: l["class"] == "ATAC-seq"),
              ("all 11", lambda l: True)]
    for depth in ("cap", "recorded"):
        for gname, pred in groups:
            g = group("new fold", depth, pred)
            if not g:
                continue
            for k, name in FORMS.items():
                row = {"depth": depth, "group": gname, "n": len(g), "kind": "level", "form": name, "against": ""}
                for q in ("r", "height_err", "log_err"):
                    m_, se_, _ = stat([m[k][q] for _, m in g])
                    row[f"mean_{q}"], row[f"se_{q}"], row[f"z_{q}"], row[f"n_better_{q}"], row[f"n_worse_{q}"] = f(m_), "", "", "", ""
                summ.append(row)
            for a, b in PAIRS:
                row = {"depth": depth, "group": gname, "n": len(g), "kind": "difference", "form": FORMS[a], "against": FORMS[b]}
                for q in ("r", "height_err", "log_err"):
                    ds = [m[a][q] - m[b][q] for _, m in g]
                    m_, se_, _ = stat(ds)
                    good = (lambda x: x > 0) if q == "r" else (lambda x: x < 0)
                    row[f"mean_{q}"], row[f"se_{q}"] = f(m_), f(se_)
                    row[f"z_{q}"] = f(m_ / se_, 2) if se_ == se_ and se_ > 0 else ""
                    row[f"n_better_{q}"] = sum(good(x) for x in ds)
                    row[f"n_worse_{q}"] = sum((not good(x)) and x != 0 for x in ds)
                summ.append(row)
    wr("summary.tsv", summ)

    # the registered rule, at the cap, class histone (the only class with >= 4 libraries)
    verdict = []
    for gname in ("histone, all", "histone, paired-end", "histone, mixed"):
        for a, b in PAIRS[:3]:
            row = next(r for r in summ if r["depth"] == "cap" and r["group"] == gname and r["kind"] == "difference"
                       and r["form"] == FORMS[a] and r["against"] == FORMS[b])
            dr, sr = float(row["mean_r"]), float(row["se_r"])
            dh, sh = float(row["mean_height_err"]), float(row["se_height_err"])
            de, se = float(row["mean_log_err"]), float(row["se_log_err"])
            verdict.append({"group": gname, "n": row["n"], "form": FORMS[a], "against": FORMS[b],
                            "r_diff": f(dr), "r_se": f(sr), "r_condition_holds": dr >= -2 * sr,
                            "height_err_diff": f(dh), "height_err_se": f(sh), "height_condition_holds": dh <= 2 * sh,
                            "r_beyond_2se_good": dr > 2 * sr, "height_beyond_2se_good": dh < -2 * sh,
                            "log_err_diff": f(de), "log_err_se": f(se), "log_err_warning": de > 2 * se})
    wr("verdict.tsv", verdict)
    for r in verdict:
        print(r)


if __name__ == "__main__":
    main()
