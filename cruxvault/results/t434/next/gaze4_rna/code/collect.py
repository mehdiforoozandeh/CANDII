"""gaze4: build numbers.json (under 1 MB) from out/*.json, and JOBS.tsv from sacct.   python collect.py
Each value keeps the key path of the script output it came from. Medians over cell types carry a bootstrap 95% interval of the median."""
import json, subprocess
import numpy as np
import g4

O = g4.OUT4
rng = np.random.default_rng(0)
DET = {}


def L(name):
    f = O / name
    return json.loads(f.read_text()) if f.exists() else None


def rd(x, nd=4):
    if isinstance(x, float):
        return None if x != x else round(x, nd)
    if isinstance(x, dict):
        return {k: rd(v, nd) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [rd(v, nd) for v in x]
    return x


def med(vals, cells=None):
    """median over cell types (median within a cell type first) with a bootstrap interval, sign-test style Wilcoxon p"""
    d = {}
    for i, v in enumerate(vals):
        if v is not None and np.isfinite(v):
            d.setdefault(cells[i] if cells else i, []).append(v)
    m = np.array([np.median(v) for v in d.values()])
    if len(m) == 0:
        return {"n_cells": 0}
    b = np.median(m[rng.integers(0, len(m), (4000, len(m)))], 1)
    out = {"median": float(np.median(m)), "ci95": [float(np.quantile(b, .025)), float(np.quantile(b, .975))], "mean": float(m.mean()),
           "n_cells": int(len(m)), "n_units": int(sum(len(v) for v in d.values())), "n_pos": int((m > 0).sum())}
    if len(m) >= 6:
        from scipy.stats import wilcoxon
        try:
            out["p_wilcoxon"] = float(wilcoxon(m).pvalue)
        except Exception:
            pass
    return out


N = {"census": L("census.json")}
for tag in ("", "_conf"):
    a = L(f"a_forward{tag}.json")
    if a:
        C = a["cells"]; cl = [c["cell"] for c in C]
        keys = [k for k in C[0] if "|" in k]
        A = {"test": a["test"], "panel": a["panel"], "base_r2": med([c["base_r2"] for c in C], cl)}
        for k in keys:
            A[k] = {m: med([c[k][m] for c in C], cl) for m in ("r2", "skill_vs_other_cells_mean", "r_specific", "r")}
        for lo, hi in ((1, 3), (4, 9), (10, 99)):
            cc = [c for c in C if lo <= c["n_inputs"] + 0 <= hi]
            A[f"inputs_{lo}_{hi}"] = {"n_cells": len(cc), **{k: med([c[k]["r_specific"] for c in cc], [c["cell"] for c in cc]) for k in ("inp|+rings|noE", "inp|+rings|E", "all|+rings|E")}}
        A["a1"] = {s: {"n_cells": v["n_cells"], **{r: {"r_specific": v[r]["r_specific"]["median"], "r_absolute": v[r]["r_absolute"]["median"]} for r in g4.REG}} for s, v in a["a1"].items()}
        N["forward" + tag] = A
    b = L(f"b_reverse{tag}.json")
    if b:
        T = b["tracks"]; B = {"test": b["test"]}
        grp = {"all": lambda r: True, "inputs_0": lambda r: r["n_inputs"] == 0, "inputs_1_3": lambda r: 1 <= r["n_inputs"] <= 3, "inputs_le3": lambda r: r["n_inputs"] <= 3,
               "inputs_4_9": lambda r: 4 <= r["n_inputs"] <= 9, "inputs_ge10": lambda r: r["n_inputs"] >= 10, "inputs_ge4": lambda r: r["n_inputs"] >= 4}
        for gn, f in grp.items():
            rr = [r for r in T if f(r)]; cl = [r["cell"] for r in rr]; B[gn] = {"n_tracks": len(rr)}
            for rn in ("prom", "body", "tes", "ring20"):
                d = {k: med([r[rn][k] for r in rr], cl) for k in ("rel", "r2_xmean", "r2_0", "r2_E")}
                for nm, x, y in (("dE", "r2_E", "r2_0"), ("dP", "r2_P", "r2_0"), ("dM", "r2_M", "r2_0"), ("dEm", "r2_Em", "r2_0"), ("E_minus_P", "r2_E", "r2_P"), ("E_minus_M", "r2_E", "r2_M")):
                    d[nm] = med([r[rn][x] - r[rn][y] for r in rr], cl)
                d["dE_share_of_gap"] = med([(r[rn]["r2_E"] - r[rn]["r2_0"]) / max(r[rn]["rel"] - r[rn]["r2_0"], 1e-3) for r in rr], cl)
                B[gn][rn] = d
        for q in ("same donor", "same term only"):
            rr = [r for r in T if r["n_inputs"] <= 3 and N["census"] is not None]
        N["reverse" + tag] = B
    d = L(f"d_cells{tag}.json")
    if d:
        Dn = {"chroms": d["chroms"], "n_genes": d["n_genes"], "d1": d["d1"], "d3": d["d3"]}
        multi = [v for v in d["d3"].values() if v["n_labs"] > 1 and v["spearman_diff_lab_pairs"] == v["spearman_diff_lab_pairs"]]
        Dn["d3_summary"] = {"n_assays_multi_lab": len(multi), "spearman_same_lab_pairs": med([v["spearman_same_lab_pairs"] for v in multi]),
                            "spearman_diff_lab_pairs": med([v["spearman_diff_lab_pairs"] for v in multi]),
                            "same_minus_diff": med([v["spearman_same_lab_pairs"] - v["spearman_diff_lab_pairs"] for v in multi]),
                            "r2_same_lab": med([v["r2_same_lab"] for v in multi]), "r2_expr": med([v["r2_expr"] for v in multi]),
                            **({"gainfit_same": med([v["gainfit_same"] for v in multi]), "gainfit_diff": med([v["gainfit_diff"] for v in multi]),
                                "gainfit_diff_minus_plain_diff": med([v["gainfit_diff"] - v["spearman_diff_lab_pairs"] for v in multi]),
                                "gainfit_all_minus_plain_all": med([v["gainfit_all"] - v["plain_all"] for v in d["d3"].values()]),
                                "gainfit_all": med([v["gainfit_all"] for v in d["d3"].values()]), "plain_all": med([v["plain_all"] for v in d["d3"].values()]),
                                "gainfit_r2_same_lab": med([v["gainfit_r2_same_lab"] for v in multi])} if "gainfit_diff" in multi[0] else {}),
                            "sim_same_minus_diff_lab": med([v["mean_sim_same_lab"] - v["mean_sim_diff_lab"] for v in multi])}
        T = d["targets"]
        P_ = [t for t in T if t.get("simdef", "plain") == "plain"]; Gf = [t for t in T if t.get("simdef") == "gainfit"]
        sets = {"all_candidates": [t for t in P_ if not t["restrict_same_lab"]], "same_lab_candidates": [t for t in P_ if t["restrict_same_lab"]],
                "all_candidates_val": [t for t in P_ if not t["restrict_same_lab"] and t["role"] == "val"],
                "gainfit_all_candidates": [t for t in Gf if not t["restrict_same_lab"]], "gainfit_all_candidates_val": [t for t in Gf if not t["restrict_same_lab"] and t["role"] == "val"]}
        for sn, tt in sets.items():
            S = {"n_targets": len(tt)}
            for nm in ("expr", "epi", "both", "lab", "epi_1", "epi_2", "epi_4", "both_1", "both_2", "both_4"):
                t2 = [t for t in tt if nm in t and t[nm]["spearman"] == t[nm]["spearman"]]
                if t2:
                    S[nm] = {"spearman": med([t[nm]["spearman"] for t in t2], [t["cell"] for t in t2]), "regret": med([t[nm]["regret"] for t in t2], [t["cell"] for t in t2])}
            for x, y in (("expr", "epi"), ("both", "epi"), ("expr", "epi_1"), ("both_1", "epi_1"), ("both_2", "epi_2"), ("both_4", "epi_4"), ("expr", "lab")):
                t2 = [t for t in tt if x in t and y in t and t[x]["spearman"] == t[x]["spearman"] and t[y]["spearman"] == t[y]["spearman"]]
                if t2:
                    S[f"{x}_minus_{y}"] = {"spearman": med([t[x]["spearman"] - t[y]["spearman"] for t in t2], [t["cell"] for t in t2]),
                                           "regret": med([t[x]["regret"] - t[y]["regret"] for t in t2], [t["cell"] for t in t2])}
            Dn[sn] = S
        N["cells" + tag] = Dn
    c = L(f"c_resid{tag}.json")
    if c:
        Cn = {}
        for src in c:
            T = c[src]["tracks"]; S = {"n_tracks": len(T), "n_cells": len({t["cell"] for t in T})}
            cls = {"all": lambda t: True, "narrow_histone": lambda t: t["class"] == "narrow_histone", "broad_histone": lambda t: t["class"] == "broad_histone",
                   "accessibility": lambda t: t["class"] not in ("narrow_histone", "broad_histone"), "active_marks_and_accessibility": lambda t: t["class"] != "broad_histone"}
            for a_ in ("H3K4me3", "H3K27ac", "H3K36me3", "H3K27me3", "DNase-seq", "H3K4me1", "H3K9me3"):
                cls["assay:" + a_] = (lambda t, a_=a_: t["assay"] == a_)
            for gn, f in cls.items():
                tt = [t for t in T if f(t)]; cl = [t["cell"] for t in tt]
                if len(tt) < 3:
                    continue
                G = {"n_tracks": len(tt)}
                for rn in ("prom", "body", "tes"):
                    ks = [k for k in tt[0][rn] if k != "n_genes"]
                    G[rn] = {k: med([t[rn][k] for t in tt], cl) for k in ks}
                    if src == "ps":
                        for k in ("all", "spec", "specP", "expr"):
                            rel = [(t[rn][f"mse_{k}_p"] - t[rn][f"mse_{k}_l"]) / t[rn][f"mse_{k}_l"] for t in tt]
                            G[rn][f"rel_p_vs_l_{k}"] = med(rel, cl); G[rn][f"n_pilot_better_{k}"] = int(sum(1 for x in rel if x < 0))
                        ra = np.array([(t[rn]["mse_all_p"] - t[rn]["mse_all_l"]) / t[rn]["mse_all_l"] for t in tt])
                        for k in ("spec", "specP", "expr"):
                            rk = np.array([(t[rn][f"mse_{k}_p"] - t[rn][f"mse_{k}_l"]) / t[rn][f"mse_{k}_l"] for t in tt]); ok = np.isfinite(ra) & np.isfinite(rk)
                            G[rn][f"n_winner_flips_{k}"] = int((np.sign(ra[ok]) != np.sign(rk[ok])).sum()); G[rn][f"n_compared_{k}"] = int(ok.sum())
                            G[rn][f"rel_shift_{k}"] = med(list(rk - ra), cl)
                            from scipy.stats import spearmanr
                            G[rn][f"spearman_rel_all_vs_{k}"] = float(spearmanr(ra[ok], rk[ok]).correlation) if ok.sum() > 3 else None
                        for x, y in (("r_resp_dE", "r_resl_dE"), ("pr_resp_dE", "pr_resl_dE"), ("r_resp_dP", "r_resl_dP"), ("excess_ratio_spec_p", "excess_ratio_spec_l"), ("slope_p", "slope_l")):
                            G[rn][f"{x}_minus_{y}"] = med([t[rn][x] - t[rn][y] for t in tt], cl)
                for gsn in ("all", "topP", "lowP", "topP_unidir", "topE"):
                    sh = {}
                    for k in tt[0]["shape_" + gsn]:
                        if k.startswith(("asym_", "grad_", "r_asym_")):
                            sh[k] = med([t["shape_" + gsn][k] for t in tt], cl)
                    for nm in ("pilot", "lad", "xmean"):
                        if f"asym_{nm}" in tt[0]["shape_" + gsn]:
                            sh[f"asym_gap_{nm}"] = med([t["shape_" + gsn][f"asym_{nm}"] - t["shape_" + gsn]["asym_y"] for t in tt], cl)
                            sh[f"grad_gap_{nm}"] = med([t["shape_" + gsn][f"grad_{nm}"] - t["shape_" + gsn]["grad_y"] for t in tt], cl)
                            t2 = [t for t in tt if abs(t["shape_" + gsn]["asym_y"]) > 0.05]
                            sh[f"asym_share_{nm}"] = med([t["shape_" + gsn][f"asym_{nm}"] / t["shape_" + gsn]["asym_y"] for t in t2], [t["cell"] for t in t2])
                            t2 = [t for t in tt if abs(t["shape_" + gsn]["grad_y"]) > 0.05]
                            sh[f"grad_share_{nm}"] = med([t["shape_" + gsn][f"grad_{nm}"] / t["shape_" + gsn]["grad_y"] for t in t2], [t["cell"] for t in t2])
                    if gn in ("all", "narrow_histone", "assay:H3K4me3", "assay:H3K36me3") and gsn in ("topP",):
                        for pk in ("tssprof", "bodyprof"):
                            for nm in ("y", "pilot", "lad", "xmean"):
                                v = [t["shape_" + gsn].get(f"{pk}_{nm}") for t in tt]; v = [x for x in v if x is not None]
                                if v:
                                    sh[f"{pk}_{nm}"] = np.nanmean(np.array(v, float), 0).tolist()
                    G["shape_" + gsn] = sh
                S[gn] = G
            Cn[src] = S
        N["resid" + tag] = Cn
        N["attack_counts" + tag] = {"n_assays_same_lab_above_diff_lab": int(sum(1 for v in N["cells" + tag]["d3"].values() if v["spearman_diff_lab_pairs"] is not None and v["spearman_diff_lab_pairs"] == v["spearman_diff_lab_pairs"] and v["spearman_same_lab_pairs"] > v["spearman_diff_lab_pairs"])),
                                   "n_multi_lab_assays": int(sum(1 for v in N["cells" + tag]["d3"].values() if v["spearman_diff_lab_pairs"] is not None and v["spearman_diff_lab_pairs"] == v["spearman_diff_lab_pairs"]))} if "cells" + tag in N else {}
    x = L(f"x_extra{tag}.json")
    if x:
        N["extra" + tag] = x
        V = x["summary"]["variants_on_tracks_with_a_lab_matched_average"] if "summary" in x else x["variants_on_tracks_with_a_lab_matched_average"]
        from scipy.stats import wilcoxon as _w
        dd = [V["_fit"]["per_cell_frac_rank1"][c] - V["_plain"]["per_cell_frac_rank1"][c] for c in V["_plain"]["per_cell_frac_rank1"]]
        N["identity_per_cell" + tag] = {"mean_rank1_fraction_fit_minus_plain": float(np.mean(dd)), "n_cells_up": int(sum(v > 0 for v in dd)), "n_cells_down": int(sum(v < 0 for v in dd)),
                                        "n_cells": len(dd), "p_wilcoxon": float(_w(dd).pvalue)}
    y = L(f"y_gain{tag}.json")
    if y:
        N["gain" + tag] = y["summary"]; DET.setdefault("numbers_tracks" + tag, {})["gain_targets"] = y["targets"]
for nm in ("predsum_chr8_chr21.json", "predsum_chr12_chr17.json"):
    p = L(nm)
    if p:
        ok = [r["res"] for r in p if isinstance(r["res"], dict)]
        N[nm[:-5]] = {"n": len(ok), "n_missing": len(p) - len(ok), "lad_check_max_abs": max([r["lad_check_max_abs"] for r in ok if r["lad_check_max_abs"] != ""], default=None),
                      "median_mse_pilot": float(np.median([r["e2p"] for r in ok])), "median_mse_linear": float(np.median([r["e2l"] for r in ok])),
                      "median_mse_xmean": float(np.median([r["e2x"] for r in ok])), "median_noise": float(np.median([r["nz"] for r in ok])),
                      "n_pilot_better_than_linear": int(sum(1 for r in ok if r["e2p"] < r["e2l"])), "bins_per_target_median": float(np.median([r["n_bins"] for r in ok]))}
N["looks"] = {"n_looks": 13, "n_tests_estimated": 2700, "bonferroni_discovery": 0.05 / 2700, "n_confirmation_predictions": 10, "bonferroni_confirmation": 0.005}
wins = json.loads((g4.CACHE4 / "wins.json").read_text()); N["windows"] = wins["stats"]
N["cache_meta"] = json.loads((g4.CACHE4 / "meta4.json").read_text())
# detail files: per-assay residual groups and per-track lists, so that every file stays under 1 MB
for tag in ("", "_conf"):
    if "resid" + tag in N:
        for src in N["resid" + tag]:
            S = N["resid" + tag][src]
            for gn in [g for g in S if g.startswith("assay:")]:
                DET.setdefault(f"numbers_resid_by_assay_{src}{tag}", {})[gn] = S.pop(gn)
        if "ls" in N["resid" + tag]:
            DET["numbers_resid_linear_baseline_all_tracks" + tag] = N["resid" + tag].pop("ls")
    if "extra" + tag in N:
        for k in ("tracks", "flagged_rank_gt5", "no_rna_tracks"):
            if k in N["extra" + tag]:
                DET.setdefault("numbers_tracks" + tag, {})[k] = N["extra" + tag].pop(k)
for nm, d in [("numbers", N)] + sorted(DET.items()):
    s = json.dumps(rd(d), separators=(",", ":")).replace("},", "},\n")
    (O / f"{nm}.json").write_text(s); print(nm + ".json bytes", len(s))
sa = subprocess.run("sacct -u $USER -S 2026-12-25T20:00 -X -n -P -o JobID,JobName,State,Elapsed,AllocCPUS,ReqMem,CPUTimeRAW,Start", shell=True, capture_output=True, text=True).stdout
rows = [l.split("|") for l in sa.strip().split("\n") if "|g4_" in l]
with open(O / "JOBS.tsv", "w") as fh:
    fh.write("job_id\tname\tstate\telapsed\tcpus\tmem\tcpu_seconds\tstart\n")
    for r in rows:
        fh.write("\t".join(r) + "\n")
print("jobs", len(rows), "cpu-hours", round(sum(int(r[6]) for r in rows) / 3600, 1))
