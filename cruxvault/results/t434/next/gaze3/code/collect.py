"""gaze3: gather every quoted number into numbers.json from the small result files pulled from Solar.

    python collect.py <pulled out dir> <base.index.tsv> <meta.json> <numbers.json>

Sections "discovery" (chr1 fit; chr8 + chr21 test) and "confirmation" (chr1 fit; chr10 + chr19 test).
"""
import csv, json, sys
from pathlib import Path
import numpy as np

O = Path(sys.argv[1]); IDX = list(csv.DictReader(open(sys.argv[2]), delimiter="\t")); META = json.load(open(sys.argv[3]))
LONG = ("H3K9me3", "H3K27me3", "H3K36me3", "H3K79me1", "H3K79me2", "H4K20me1")
REN, BER = "Bing Ren, UCSD", "Bradley Bernstein, Broad"


def ms(v):
    v = np.asarray(v, float); v = v[np.isfinite(v)]
    if v.size == 0:
        return None
    return {"mean": round(float(v.mean()), 4), "se": round(float(v.std(ddof=1) / np.sqrt(v.size)), 4) if v.size > 1 else None,
            "median": round(float(np.median(v)), 4), "n": int(v.size), "n_pos": int((v > 0).sum())}


def seq_r2(tag, K):
    f = O / f"seqr2b_{K}_{tag}_ridge.json"
    if not f.exists():
        return None
    d = json.load(open(f))
    if "seq|ridge" not in d.get("r2", {}) or "single_feature_corr" not in d:
        return None
    kinds = np.array([c["kind"] for c in d["cols"]]); rows = np.array([c["row"] for c in d["cols"]])
    assay = np.array([IDX[r]["assay"] for r in rows]); lab = np.array([IDX[r]["lab"] for r in rows]); cell = np.array([IDX[r]["cell"] for r in rows])
    role = np.array([IDX[r]["in_eic"] for r in rows]); var = np.array(d["var_test"])
    out = {"n_features": d["n_features"], "r2_median": {}, "r2_by_assay_seq_ridge": {}}
    for fs, r in d["r2"].items():
        r = np.array(r); out["r2_median"][fs.split("|")[0]] = {k: {"median": round(float(np.median(r[kinds == k])), 4), "n": int((kinds == k).sum())}
                                                              for k in sorted(set(kinds))}
    r = np.array(d["r2"]["seq|ridge"])
    for a in ("DNase-seq", "H3K4me3", "H3K27ac", "H3K4me1", "H3K36me3", "H3K27me3", "H3K9me3", "H3K9ac"):
        out["r2_by_assay_seq_ridge"][a] = {k: (round(float(np.median(r[(assay == a) & (kinds == k)])), 4), int(((assay == a) & (kinds == k)).sum()))
                                           for k in ("track", "minus_mean", "minus_affine", "minus_ladder")}
    tv = {rw: v for rw, v in zip(rows[kinds == "track"], var[kinds == "track"])}
    out["var_share_of_track"] = {k: round(float(np.median([v / tv[rw] for rw, v in zip(rows[kinds == k], var[kinds == k])])), 4)
                                 for k in ("minus_mean", "minus_affine", "minus_ladder")}
    gc = np.array(d["single_feature_corr"]["gc"])
    out["gc_corr"] = {}
    for k in ("minus_affine", "minus_affine_ownctl", "control_minus_mean"):
        for L, nm in ((REN, "Ren"), (BER, "Bernstein"), ("John Stamatoyannopoulos, UW", "Stamatoyannopoulos"), ("Joseph Costello, UCSF", "Costello"), ("Michael Snyder, Stanford", "Snyder")):
            m = (kinds == k) & (lab == L)
            if m.sum():
                out["gc_corr"][f"{k}|{nm}"] = ms(gc[m])
    m = kinds == "minus_affine"; g = gc[m]; lb = lab[m]; ce = cell[m]
    bycell = {}
    for L, nm in ((REN, "Ren"), (BER, "Bernstein")):
        cm = [g[(lb == L) & (ce == c)].mean() for c in sorted(set(ce[lb == L]))]
        out["gc_corr"][f"minus_affine|{nm}|by_cell"] = ms(cm); bycell[nm] = cm
    from scipy import stats
    t = stats.ttest_ind(bycell["Ren"], bycell["Bernstein"], equal_var=False)
    out["gc_corr"]["Ren_minus_Bernstein_by_cell_welch"] = {"diff": round(float(np.mean(bycell["Ren"]) - np.mean(bycell["Bernstein"])), 3), "t": round(float(t.statistic), 2), "p": float(f"{t.pvalue:.2e}"),
                                                           "n_cells": [len(bycell["Ren"]), len(bycell["Bernstein"])]}
    both = [c for c in sorted(set(ce)) if ((lb == REN) & (ce == c)).any() and ((lb == BER) & (ce == c)).any()]
    out["gc_corr"]["cells_with_both_labs"] = {c: {"Ren": round(float(g[(lb == REN) & (ce == c)].mean()), 3), "Bernstein": round(float(g[(lb == BER) & (ce == c)].mean()), 3)} for c in both}
    two = (lb == REN) | (lb == BER); dep = np.log10(np.array([float(IDX[r]["depth_reads"]) for r in rows[m]]))
    X = np.stack([(lb[two] == REN).astype(float), dep[two] - dep[two].mean(), np.ones(two.sum())], 1)
    w = np.linalg.lstsq(X, g[two], rcond=None)[0]; se = np.sqrt(((g[two] - X @ w) ** 2).sum() / (two.sum() - 3) * np.diag(np.linalg.inv(X.T @ X)))
    out["gc_corr"]["ols_lab_given_depth"] = {"lab_coef": round(float(w[0]), 3), "lab_se": round(float(se[0]), 3), "depth_coef": round(float(w[1]), 3), "depth_se": round(float(se[1]), 3), "n": int(two.sum())}
    # transfer of the sequence-predicted component between tracks
    Z = np.load(O / f"transfer_{K}_{tag}.npz"); T, PP = Z["corr"], Z["pp"]
    out["transfer"] = {}
    for kind in ("minus_affine", "minus_affine_ownctl", "minus_ladder"):
        mm = np.flatnonzero(kinds == kind); C = T[np.ix_(mm, mm)]; P = PP[np.ix_(mm, mm)]; a, l, ce2, ro = assay[mm], lab[mm], cell[mm], role[mm]
        acc = {}
        for b in range(len(mm)):
            for name, src in (("same_lab", (l == l[b]) & (ce2 != ce2[b]) & (ro == "train")), ("other_lab", (l != l[b]) & (ce2 != ce2[b]) & (ro == "train"))):
                s = np.flatnonzero(src)
                if len(s) >= 2:
                    v = float(C[s, b].mean() / np.sqrt(P[np.ix_(s, s)].mean()))
                    for grp in ("all", "long_domain" if a[b] in LONG else "narrow_and_accessibility", a[b] if a[b] == "H3K9me3" else None, "val" if ro[b] == "val" else None):
                        if grp:
                            acc.setdefault(f"{grp}|{name}", []).append(v)
        out["transfer"][kind] = {k: ms(v) for k, v in acc.items()}
        out["transfer"][kind]["self_fit_r_median"] = round(float(np.median(np.diag(C))), 3)
    return out


def labavg(tag):
    f = O / f"labavg_{tag}.json"
    if not f.exists():
        return None
    d = json.load(open(f))["rows"]; out = {}
    for K in (40, 400):
        rr = [r for r in d if r["k"] == K]
        for grp, sel in (("all", lambda r: True), ("Ren", lambda r: r["lab"] == REN), ("Bernstein", lambda r: r["lab"] == BER), ("long_domain", lambda r: r["assay"] in LONG),
                         ("H3K9me3", lambda r: r["assay"] == "H3K9me3"), ("val", lambda r: r["role"] == "val")):
            q = [r for r in rr if sel(r)]
            if q:
                out[f"k{K}|{grp}"] = {"n": len(q), "r2_all": round(float(np.mean([r["all"] for r in q])), 4),
                                      **{w: ms([r[w] - r["all"] for r in q]) for w in ("same_lab", "other_lab", "all+gc", "all+same", "all+ctl")}}
    return out


def strat2(tag):
    f = O / f"strat2_{tag}.npz"
    if not f.exists():
        return None
    z = np.load(f); rows = sorted({int(k.split("|")[0]) for k in z.files}); out = {}
    def matched(a, ref, k):
        n = a[..., 0]; ex = (a[..., 2] - a[..., 3]) / np.maximum(n, 1)
        w = np.where((n[:, k] >= 50) & (n[:, ref] >= 50), n[:, k], 0.0)
        return (w * ex[:, k]).sum() / max((w * ex[:, ref]).sum(), 1e-9) if w.sum() > 0 else np.nan
    names = {"region4": ["island", "promoter_no_island", "shore", "other"], "gc3": ["gc_low", "gc_mid", "gc_high"], "rep3": ["no_repeat", "L1", "other_repeat"]}
    keep = {}
    for part, ref in (("region4", 3), ("gc3", 1), ("rep3", 0)):
        for pred in ("model", "ladder"):
            for k, nm in enumerate(names[part]):
                if k == ref:
                    continue
                v, sh, es = [], [], []
                for i in rows:
                    key = f"{i}|{pred}|{part}"
                    if key in z.files:
                        a = z[key]; v.append(np.log(max(matched(a, ref, k), 1e-3))); t = a.sum(0)
                        sh.append(t[k, 0] / t[:, 0].sum()); es.append((t[k, 2] - t[k, 3]) / (t[:, 2] - t[:, 3]).sum())
                v = np.array(v); keep[(part, pred, nm)] = v
                out[f"{part}|{pred}|{nm}"] = {"matched_ratio_geo_mean": round(float(np.exp(v.mean())), 3),
                                              "ci95": [round(float(np.exp(v.mean() - 1.96 * v.std(ddof=1) / np.sqrt(len(v)))), 3), round(float(np.exp(v.mean() + 1.96 * v.std(ddof=1) / np.sqrt(len(v)))), 3)],
                                              "n": int(len(v)), "n_above_1": int((v > 0).sum()), "bin_share": round(float(np.mean(sh)), 4), "excess_error_share": round(float(np.mean(es)), 4)}
    def tilt(a):                                  # level-matched log(truth counts / predicted counts), high GC minus low GC
        n = a[..., 0]; lr = np.log(np.maximum(a[..., 4], 1e-6) / np.maximum(a[..., 5], 1e-6))
        w = np.where((n[:, 0] >= 50) & (n[:, 2] >= 50), np.minimum(n[:, 0], n[:, 2]), 0.0)
        return (w * (lr[:, 2] - lr[:, 0])).sum() / w.sum()
    for pred in ("model", "ladder"):
        for L, nm in ((REN, "Ren"), (BER, "Bernstein")):
            out[f"gc_tilt_by_lab|{pred}|{nm}"] = ms([tilt(z[f"{i}|{pred}|gc3"]) for i in rows if IDX[i]["lab"] == L and f"{i}|{pred}|gc3" in z.files])
    for nm in ("island", "promoter_no_island", "shore"):
        dlt = keep[("region4", "model", nm)] - keep[("region4", "ladder", nm)]
        out[f"region4|model_over_ladder|{nm}"] = {"ratio_geo_mean": round(float(np.exp(dlt.mean())), 3), "se_log": round(float(dlt.std(ddof=1) / np.sqrt(len(dlt))), 3), "n_model_worse": int((dlt > 0).sum()), "n": int(len(dlt))}
    return out


def abl(name):
    f = O / name
    if not f.exists():
        return None
    d = [r for r in json.load(open(f))["rows"] if r["seed"] == "seed0"]; out = {}
    mse = lambda r, k: np.array(r[k])[:, 1].sum() / np.array(r[k])[:, 0].sum()
    for grp, sel in (("all", lambda r: True), ("long_domain", lambda r: r["assay"] in LONG), ("narrow_and_accessibility", lambda r: r["assay"] not in LONG)):
        rr = [r for r in d if sel(r)]
        for k in ("dnaN", "dnaSwap"):
            rel = np.array([mse(r, k) / mse(r, "intact") - 1 for r in rr])
            if len(rel) == 0:
                continue
            out[f"{grp}|{k}"] = {**ms(rel), "n_worse": int((rel > 0).sum()), "max": round(float(rel.max()), 3), "min": round(float(rel.min()), 3)}
            for g, nm in enumerate(("island", "promoter_no_island", "shore", "other")):
                out[f"{grp}|{k}"][f"mean_in_{nm}"] = round(float(np.mean([np.array(r[k])[g, 1] / np.array(r[k])[g, 0] / (np.array(r["intact"])[g, 1] / np.array(r["intact"])[g, 0]) - 1 for r in rr])), 4)
    out["mean_abs_dlog_mu_dnaN"] = round(float(np.mean([np.array(r["dnaN"])[:, 2].sum() / np.array(r["dnaN"])[:, 0].sum() for r in d])), 3)
    return out


def thin(tag):
    f = O / f"thin_{tag}.json"
    if not f.exists():
        return None
    d = [r for r in json.load(open(f))["rows"] if r["seed"] == "seed0"]; out = {"n": len(d)}
    def tilt(r, k):
        a = np.array(r[k]); return float(np.log(a[2, 2] / a[2, 3]) - np.log(a[0, 2] / a[0, 3]))
    mse = lambda r, k: np.array(r[k])[:, 1].sum() / np.array(r[k])[:, 0].sum()
    for k in ("full", "noinputs", "noinputs_dnaN"):
        out[f"mse|{k}"] = ms([mse(r, k) for r in d])
        for L, nm in ((REN, "Ren"), (BER, "Bernstein")):
            out[f"gc_tilt|{k}|{nm}"] = ms([tilt(r, k) for r in d if IDX[r["row"]]["lab"] == L])
        a = [tilt(r, k) for r in d if IDX[r["row"]]["lab"] == REN]; b = [tilt(r, k) for r in d if IDX[r["row"]]["lab"] == BER]
        if len(a) > 1 and len(b) > 1:
            out[f"gc_tilt|{k}|Ren_minus_Bernstein"] = {"diff": round(float(np.mean(a) - np.mean(b)), 3), "se": round(float(np.sqrt(np.var(a, ddof=1) / len(a) + np.var(b, ddof=1) / len(b))), 3)}
    out["mse_rel|noinputs_dnaN_vs_noinputs"] = ms([mse(r, "noinputs_dnaN") / mse(r, "noinputs") - 1 for r in d])
    out["mse_rel|noinputs_vs_full"] = ms([mse(r, "noinputs") / mse(r, "full") - 1 for r in d])
    return out


def inter(name):
    f = O / name
    if not f.exists():
        return None
    j = json.load(open(f))["targets"]
    g = O / name.replace(".json", "_b.json")          # the reverse-order job, if any
    if g.exists():
        seen = {t["track"] for t in j}; j = j + [t for t in json.load(open(g))["targets"] if t["track"] not in seen]
    out = {"n": len(j)}
    for pn in j[0]["parts"]:
        g = [(t["parts"][pn]["mse_global_icpt"] - t["parts"][pn]["mse_by_class"]) / t["mse_global"] for t in j]
        w = [(t["parts"][pn]["class_mse_global"][0] - t["parts"][pn]["class_mse_by_class"][0]) / max(t["parts"][pn]["class_mse_global"][0], 1e-9) for t in j]
        out[pn] = {"rel_mse_gain": ms(g), "first_class_bin_share": round(float(np.mean([t["parts"][pn]["n"][0] / sum(t["parts"][pn]["n"]) for t in j])), 4), "first_class_rel_gain": ms(w)}
    return out


def artifact(tag):
    f = O / f"artifact_{tag}.json"
    if not f.exists():
        return None
    d = json.load(open(f)); out = {"labels": d["labels"], "block_share": [round(x, 4) for x in d["block_share"]], "n_blocks": d["n_blocks"]}
    for ac in sorted({t["assay_class"] for t in d["tracks"]}):
        rr = [t for t in d["tracks"] if t["assay_class"] == ac]
        out[ac] = {"n": len(rr), "median_fold": np.round(np.median([t["mean_fold"] for t in rr], 0), 3).tolist(), "median_top1_share": np.round(np.median([t["top1_share"] for t in rr], 0), 4).tolist(),
                   "median_mapq_removed": np.round(np.median([t["mapq_removed"] for t in rr if t["has_mapq0"]], 0), 3).tolist()}
    nc = [1 - t["top1_share"][0] for t in d["tracks"]]
    out["top1_share_outside_clean"] = ms(nc); out["block_share_outside_clean"] = round(1 - d["block_share"][0], 4)
    return out


def ladder(name):
    f = O / name
    if not f.exists():
        return None
    t = json.load(open(f))["targets"]; out = {}
    for role in ("val", "train"):
        rr = [r for r in t if r["role"] == role]
        for c in rr[0]["pearson"]:
            out[f"{role}|{c}"] = {"n": len(rr), "ladder_median_pearson": round(float(np.median([r["pearson"][c] for r in rr])), 4),
                                  "cross_cell_mean_median_pearson": round(float(np.median([r["pearson_xmean"][c] for r in rr])), 4)}
    return out


def seqres(tag):
    f = O / f"seqres_{tag}.json"
    if not f.exists():
        return None
    d = json.load(open(f)); out = {"n": len(d["targets"])}
    for k, v in d["fits"].items():
        out[k] = {"r2_median": round(float(np.median(v["r2"])), 4), "r2_mean": round(float(np.mean(v["r2"])), 4), "r2_noise_corrected_median": round(float(np.median(v["r2nf"])), 4),
                  "n_above_0.01": int((np.array(v["r2"]) > 0.01).sum())}
    if "model_mse" in d:
        out["mse_median"] = {k: round(float(np.median(v)), 4) for k, v in d["model_mse"].items()}
    return out


def seqlvl(tag):
    f = O / f"seqres_lvl_{tag}.json"
    if not f.exists():
        return None
    d = json.load(open(f))["rows"]; out = {"n": len(d)}
    for p in ("model", "ladder"):
        for k in ("level", "seq", "gain", "mse"):
            out[f"{p}|{k}"] = ms([r[p][k] for r in d])
    out["model_gain_minus_ladder_gain"] = ms([r["model"]["gain"] - r["ladder"]["gain"] for r in d])
    out["error_explained_abs"] = {p: round(float(np.mean([r[p]["gain"] * r[p]["mse"] for r in d])), 4) for p in ("model", "ladder")}
    return out


def featgroups():
    """median R2 per feature group, parsed from the seqr2b job logs (the json keeps only the full sequence set)"""
    import ast
    f = O / "feature_groups_log.txt"
    if not f.exists():
        return None
    job = {"532524": "discovery_10kb", "532565": "confirmation_10kb", "532528": "discovery_1kb", "532569": "confirmation_1kb"}
    names = {"gcmap": "gc_and_mappability", "seq": "all_sequence", "seq+ann": "sequence_and_annotation", "gcmap+repeats": "gc_mappability_repeats",
             "gcmap+kmers": "gc_mappability_kmers", "gcmap+motifs": "gc_mappability_motifs"}
    out = {}
    for line in open(f):
        head, rest = line.split(":", 1); j = head.rsplit("-", 1)[1].split(".")[0]
        if j in job:
            g = rest.split(" ridge ")[0]; out.setdefault(job[j], {})[names[g]] = ast.literal_eval(rest[rest.index("{"):rest.index("}") + 1])
    return out


def seqmean(K):
    f = O / f"seqr2_{K}.json"
    if not f.exists():
        return None
    d = json.load(open(f)); out = {}
    for a, r in d["assays"].items():
        out[a] = {"n_cells": r["n_cells"], **{k.replace("/", "_"): round(r[k]["r2_mean"], 3) for k in ("seq/ridge", "seq/mlp", "seq+ann/ridge", "seq+ann/mlp") if k in r}}
    return out


N = {"feature_groups_median_r2": featgroups(), "meta": {"chroms": META["chroms"], "n_rows": META["n_rows"], "roles": {k: sum(r["in_eic"] == k for r in IDX) for k in ("train", "val")},
              "controls": sum(r["assay_class"] == "control" for r in IDX), "labs_non_control": {}},
     "discovery": {"ladder": ladder("ladder.json"), "seq_r2_10kb": seq_r2("disc", 400), "seq_r2_1kb": seq_r2("disc", 40), "cross_cell_mean_from_sequence_10kb": seqmean(400),
                   "cross_cell_mean_from_sequence_1kb": seqmean(40), "lab_average": labavg("disc"), "level_matched": strat2("disc"), "dna_ablation": abl("dna_abl_disc.json"),
                   "dna_ablation_training_chromosome": abl("dna_abl_chr1.json"), "input_thinning": thin("disc"), "interaction": inter("inter.json"),
                   "artifact_classes": artifact("disc"), "seq_on_residual_25bp": seqres("disc"),
                   "seq_on_error_level_controlled": seqlvl("disc")},
     "confirmation": {"ladder": ladder("ladder_conf.json"), "seq_r2_10kb": seq_r2("conf", 400), "seq_r2_1kb": seq_r2("conf", 40), "lab_average": labavg("conf"), "level_matched": strat2("conf"),
                      "dna_ablation": abl("dna_abl_conf.json"), "input_thinning": thin("conf"), "interaction": inter("inter_conf.json"), "artifact_classes": artifact("conf"),
                      "seq_on_residual_25bp": seqres("conf"), "seq_on_error_level_controlled": seqlvl("conf")}}
for r in IDX:
    if r["assay_class"] != "control":
        N["meta"]["labs_non_control"][r["lab"]] = N["meta"]["labs_non_control"].get(r["lab"], 0) + 1
N["meta"]["cells"] = len({r["cell"] for r in IDX}); N["meta"]["assays_non_control"] = len({r["assay"] for r in IDX if r["assay_class"] != "control"})
json.dump(N, open(sys.argv[4], "w"), indent=1)
print("written", sys.argv[4], Path(sys.argv[4]).stat().st_size)
