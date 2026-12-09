"""t408 summary: per-seed headline values of both arms, from the six scores.json files.

    python summarize.py            # reads scores/<arm>_seed<k>.json and runs/<arm>_seed<k>.json,
                                   # writes summary.json beside this file

Arms: minicandi (t401 rcp_combo_w2x_unet_ext) and mm_head (t408 rcp_combo_w2x_unet_ext_mm), seeds
0-2, the 256-region same-view confirmation set (p256_sv). Each value is the scorer's `macro`
(specific variance and r_spec: the counts_log1p block's macro). The correction CRPS scale error is
derived as macro(correction_crps_model) - macro(correction_crps_model_oracle_scaled), as
arm_report does.
"""
import json
import pathlib

HERE = pathlib.Path(__file__).resolve().parent
ARMS = ("minicandi", "mm_head")
SEEDS = (0, 1, 2)
METRICS = {  # key: (axis, direction); direction: up, down, or ge1 (lower-bound check, >= 1)
    "specific_variance_recovered_above_noise": ("imputation", "up"),
    "r_spec": ("imputation", "up"),
    "count_crps": ("imputation", "down"),
    "count_crps_oracle_scaled": ("imputation", "down"),
    "count_crps_scale_error": ("imputation", "down"),
    "count_crps_skill_vs_position_average": ("imputation", "up"),
    "correction_gap_closed_vs_depth_only_never_trained": ("correction", "up"),
    "correction_crps_model": ("correction", "down"),
    "correction_crps_model_oracle_scaled": ("correction", "down"),
    "correction_crps_model_scale_error": ("correction", "down"),
    "subset_pairs_gap_closed": ("correction", "up"),
    "depth_law_abs_log2_error_never_trained": ("correction", "down"),
    "pit_deviation_pooled": ("calibration", "down"),
    "pit_deviation_worst_stratum": ("calibration", "down"),
    "predicted_over_replicate_variance": ("calibration", "ge1"),
}
REFS = ("correction_crps_depth_only", "correction_crps_pseudoreplicate_floor")


def macro(d, k):
    if k == "correction_crps_model_scale_error":
        return macro(d, "correction_crps_model") - macro(d, "correction_crps_model_oracle_scaled")
    v = d[k]
    if "counts_log1p" in v:
        v = v["counts_log1p"]
    return float(v["macro"])


def main():
    out = {"arms": list(ARMS), "seeds": list(SEEDS), "metrics": {}, "refs": {}, "design": {}}
    S = {(a, s): json.loads((HERE / f"scores/{a}_seed{s}.json").read_text()) for a in ARMS for s in SEEDS}
    R = {(a, s): json.loads((HERE / f"runs/{a}_seed{s}.json").read_text()) for a in ARMS for s in SEEDS}
    sha = {S[k]["evalset_sha256"] for k in S}
    assert len(sha) == 1, f"mixed evalsets: {sha}"
    for k, (axis, direction) in METRICS.items():
        out["metrics"][k] = {"axis": axis, "direction": direction,
                             **{a: [macro(S[(a, s)], k) for s in SEEDS] for a in ARMS}}
    for k in REFS:
        vals = {macro(S[key], k) for key in S}
        assert len(vals) == 1, f"{k} differs across runs: {vals}"
        out["refs"][k] = vals.pop()
    d0 = S[("minicandi", 0)]
    out["design"] = {
        "n_regions": d0["n_regions"], "n_targets": d0["n_targets"],
        "n_correction_pairs": d0["correction_crps_model"]["n"],
        "n_imputation_targets": d0["count_crps"]["n"],
        "param_count": {a: [R[(a, s)]["param_count"] for s in SEEDS] for a in ARMS},
        "steps": {a: [R[(a, s)]["steps"] for s in SEEDS] for a in ARMS},
        "windows_seen": {a: [R[(a, s)]["windows_seen"] for s in SEEDS] for a in ARMS},
    }
    (HERE / "summary.json").write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")
    print(f"summary.json: {len(out['metrics'])} metrics x {len(ARMS)} arms x {len(SEEDS)} seeds")


if __name__ == "__main__":
    main()
