"""gaze4: print the headline numbers of each lead from numbers.json, for discovery ('') or confirmation ('_conf').  python leadnums.py [_conf]"""
import json, sys
import g4
N = json.loads((g4.OUT4 / "numbers.json").read_text()); tag = sys.argv[1] if len(sys.argv) > 1 else ""
X = json.loads((g4.OUT4 / f"x_extra{tag}.json").read_text())["summary"] if (g4.OUT4 / f"x_extra{tag}.json").exists() else None
Y = json.loads((g4.OUT4 / f"y_gain{tag}.json").read_text())["summary"] if (g4.OUT4 / f"y_gain{tag}.json").exists() else None


def m(x):
    if not x or x.get("median") is None:
        return "na"
    return "%.3f [%.3f, %.3f] n=%d p=%s" % (x["median"], x["ci95"][0], x["ci95"][1], x.get("n_cells", x.get("n", 0)), ("%.1e" % x["p_wilcoxon"]) if x.get("p_wilcoxon") is not None else "na")


if "reverse" + tag in N:
    r = N["reverse" + tag]; print("== L1 reverse: R2 gain from expression beyond the baseline (dE), mismatched control (dM), E minus mismatched")
    for g in ("inputs_0", "inputs_1_3", "inputs_ge4"):
        for rn in ("prom", "body", "ring20"):
            d = r[g][rn]; print(f"  {g} {rn} tracks={r[g]['n_tracks']} r2_0={d['r2_0']['median']} rel={d['rel']['median']} dE={m(d['dE'])} dM={d['dM']['median']} E-M={m(d['E_minus_M'])} share={m(d['dE_share_of_gap'])}")
if X:
    print("== L2 identity"); V = X["variants_on_tracks_with_a_lab_matched_average"]
    print("  all tracks plain: rank1", X["frac_rank1"], "top3", X["frac_top3"], "n", X["n_tracks"], X["n_cells"], "chance", X["chance_rank1"])
    for vn in ("_plain", "_fit", "_lab"):
        print("  ", vn, {k: v for k, v in V[vn].items() if k != "per_cell_frac_rank1"}, "n", V["n_tracks"])
    import numpy as np
    from scipy.stats import wilcoxon
    d = [V["_fit"]["per_cell_frac_rank1"][c] - V["_plain"]["per_cell_frac_rank1"][c] for c in V["_plain"]["per_cell_frac_rank1"]]
    print("   per-cell rank-1 fraction, fit minus plain: mean %.3f, cells up %d down %d of %d, wilcoxon p %.2e" % (np.mean(d), sum(x > 0 for x in d), sum(x < 0 for x in d), len(d), wilcoxon(d).pvalue))
    print("  gain:", json.dumps(X["gain"])[:900]); print("  tertiles:", X["identity_gain_by_nuisance_tertile"])
if Y:
    print("== L2 gain of validation targets"); print("  ", {k: Y[k] for k in ("lg_pilot", "lg_mates", "lg_lab_assay", "lg_lad", "mean_of_pilot_and_mates", "sd_log_gain_truth", "mae_log_if_gain_is_one", "pilot_gain_error_vs_mates_minus_pilot") if k in Y})
    print("  ", {k: Y[k] for k in Y if k.startswith("by_class")})
    for k in ("share_removed_pilot", "share_removed_offset_only_pilot", "share_removed_slope_given_offset_pilot", "share_removed_lad", "abs_err_pilot_minus_mates"):
        print("  ", k, m(Y[k]))
if "cells" + tag in N:
    c = N["cells" + tag]; print("== L3 similarity"); print("  d3 summary", {k: m(v) for k, v in c["d3_summary"].items() if isinstance(v, dict)})
    for a, v in c["d3"].items():
        print("   ", a, "labs", v["n_labs"], "same", v["spearman_same_lab_pairs"], "diff", v["spearman_diff_lab_pairs"], "p_same", v.get("p_same"), "p_diff", v.get("p_diff"), "r2lab", v["r2_same_lab"], "simgap", None if v["mean_sim_diff_lab"] is None else round(v["mean_sim_same_lab"] - v["mean_sim_diff_lab"], 3))
    for sn in ("all_candidates", "all_candidates_val", "same_lab_candidates", "gainfit_all_candidates"):
        S = c[sn]; print("  ", sn, S["n_targets"], {k: m(S[k]["spearman"]) for k in ("expr", "epi", "lab", "epi_1", "both_1", "both_1_minus_epi_1", "expr_minus_epi_1", "both_minus_epi", "expr_minus_epi", "both_2_minus_epi_2") if k in S})
if "resid" + tag in N and "ps" in N["resid" + tag]:
    P = N["resid" + tag]["ps"]; print("== L4/L5/L6 pilot residuals")
    for g in ("all", "active_marks_and_accessibility", "broad_histone"):
        for rn in ("prom", "body"):
            x = P[g][rn]
            print(f"  {g} {rn} tracks={P[g]['n_tracks']} excess_ratio_spec pilot {m(x['excess_ratio_spec_p'])} | linear {m(x['excess_ratio_spec_l'])} | share {m(x['excess_share_spec_p'])}")
            print(f"      partial r(res,dE) pilot {m(x['pr_resp_dE'])} | r(res,dE) pilot {m(x['r_resp_dE'])} linear {m(x['r_resl_dE'])} | r(res,dP) pilot {m(x['r_resp_dP'])}")
            print(f"      rel pilot vs linear all {m(x['rel_p_vs_l_all'])} spec {m(x['rel_p_vs_l_spec'])} expr {m(x['rel_p_vs_l_expr'])} | flips spec {x['n_winner_flips_spec']}/{x['n_compared_spec']} specP {x['n_winner_flips_specP']} expr {x['n_winner_flips_expr']} | spearman all vs spec {x['spearman_rel_all_vs_spec']} expr {x['spearman_rel_all_vs_expr']} | shift spec {m(x['rel_shift_spec'])}")
        for gs in ("all", "topP"):
            x = P[g]["shape_" + gs]
            print(f"  {g} shape {gs}: asym truth {m(x['asym_y'])} | gap pilot {m(x['asym_gap_pilot'])} | gap linear {m(x['asym_gap_lad'])} | share pilot {m(x.get('asym_share_pilot'))} linear {m(x.get('asym_share_lad'))} | r_asym pilot {x['r_asym_pilot']['median']} linear {x['r_asym_lad']['median']} xmean {x['r_asym_xmean']['median']}")
            print(f"      grad truth {m(x['grad_y'])} | gap pilot {m(x['grad_gap_pilot'])} | gap linear {m(x['grad_gap_lad'])}")
        x = P[g]["prom"]; print("   classes pilot", {k: m(x[f"excess_ratio_{k}_p"]) for k in ("bidir", "cgi", "long", "dense", "multitss")})
    print("  predsum", N.get("predsum_chr12_chr17" if tag else "predsum_chr8_chr21"))
if "forward" + tag in N:
    f = N["forward" + tag]; print("== forward"); print("  base", m(f["base_r2"]))
    for k in ("all|+rings|noE", "xm|+rings|noE", "all|+rings|E", "inp|+rings|E", "xm|+rings|E", "all|prom|noE"):
        print("  ", k, "r2", m(f[k]["r2"]), "| skill", m(f[k]["skill_vs_other_cells_mean"]), "| r_spec", m(f[k]["r_specific"]))
