"""Rescore stored QC v2 outputs under the D37 floor (t412, chunk C13g; the bar changed after one
scoring: q 0.95 first, D36, ../t412_qc2_floor; then this D37 quantile). QC only: reads each
set's committed qc2.json, applies `realism2.apply_gate` with the floor of qc2_calibration.json
(this folder), and writes rescore.json, with the D36 (q 0.95) verdict of each set beside it.
The count-model and covariate-effects verdicts are taken
unchanged from the stored qc2.json (effects scorer v1). Sanity: with every floor at 0 the stored
failing assays are reproduced.

    python rescore.py      (cwd = this folder; needs numpy, h5py)
"""
import copy
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "tools"))
from t412 import realism2 as R2  # noqa: E402

RES = HERE.parent
SETS = {"v4_small": "t412_qc2_sets/v4_small", "v5_small": "t412_qc2_sets/v5_small"}
for r, names in ((4, ("v6_r4", "v6_r4_s6", "v6_r4_ctrllv")),
                 (5, ("v6_r5", "v6_r5_s6", "v6_r5_s11")),
                 (6, ("v6_r6", "v6_r6_s6", "v6_r6_s11"))):
    for n in names:
        SETS[n] = f"t412_v6_r{r}/{n}"


def stored_verdicts(q):
    cm = {"assays": {a: {"status": e["layers"]["count_model"]["status"]}
                     for a, e in q["assays"].items()},
          "calibration": {"status": q["calibration"]["count_model"]}}
    ef = {"covariates": {k: {"status": v} for k, v in q["effects"].items()},
          "calibration": {"status": q["calibration"]["effects"]}}
    return cm, ef


def main():
    calp = HERE / "qc2_calibration.json"
    fb = R2.floor_ref(json.loads(calp.read_text()), calp)
    fb["file"] = "cruxvault/results/t412_qc2_floor2/qc2_calibration.json"
    d36 = json.loads((RES / "t412_qc2_floor" / "rescore.json").read_text())["sets"]
    out = {"floor_sha256": fb["sha256"], "quantile": fb["quantile"],
           "d36_rescore": "cruxvault/results/t412_qc2_floor/rescore.json",
           "floors": {k: v["floor"] for k, v in fb["stats"].items()},
           "sets": {}}
    for name, rel in SETS.items():
        q0 = json.loads((RES / rel / "qc2.json").read_text())
        cm, ef = stored_verdicts(q0)
        un = q0["gate"].get("unwired", [])
        zero = dict(fb, stats={k: {"floor": 0.0} for k in R2.GATE_STATS})
        z = R2.apply_gate(copy.deepcopy(q0), cm, ef, un, zero)["gate"]
        assert z["failing_assays"] == q0["gate"]["failing_assays"], (name, z, q0["gate"])
        q = R2.apply_gate(copy.deepcopy(q0), cm, ef, un, fb)
        g, hw = q["gate"], q["high_weight"]
        sig_only = {a: q["assays"][a].get("fail_sig_only", []) for a in hw if a in q["assays"]}
        old_fail_stats = sum(
            1 for a in hw if a in q0["assays"] for k, s in
            dict(q0["assays"][a]["layers"]["marginals"]["stats"],
                 **{R2.CORR: q0["assays"][a]["layers"]["correlation"]}).items()
            if k in R2.GATE_STATS and s.get("status") == "fail")
        out["sets"][name] = {
            "source": f"cruxvault/results/{rel}/qc2.json",
            "old_status": q0["gate"]["status"], "old_failing": q0["gate"]["failing_assays"],
            "status": g["status"], "assay_bar": g["assay_bar"], "n_hw_fail": g["n_hw_fail"],
            "failing": g["failing_assays"],
            "fail_layers": {a: [k for k in ("validity", "marginals", "correlation",
                                            "count_model")
                                if q["assays"][a]["layers"][k]["status"] == "fail"]
                            for a in g["failing_assays"]},
            "fail_stats": {a: [k for k in R2.GATE_STATS
                               if dict(q["assays"][a]["layers"]["marginals"]["stats"],
                                       **{R2.CORR: q["assays"][a]["layers"]["correlation"]}
                                       ).get(k, {}).get("status") == "fail"]
                           for a in g["failing_assays"]},
            "old_fail_stats_hw": old_fail_stats,
            "sig_under_floor_stats_hw": sum(len(v) for v in sig_only.values()),
            "sig_under_floor": {a: v for a, v in sig_only.items() if v},
            "failed_components": g["failed_components"],
            "missing_high_weight": g["missing_high_weight"],
            "d36": {k: d36[name][k] for k in ("status", "assay_bar", "n_hw_fail", "failing")}}
    (HERE / "rescore.json").write_text(json.dumps(R2.CM._jsonable(out), indent=1) + "\n")
    for n, s in out["sets"].items():
        print(f"{n}: {s['status']} bar {s['assay_bar']} n_hw_fail {s['n_hw_fail']} "
              f"{s['failing']} sig<floor {s['sig_under_floor_stats_hw']}/{s['old_fail_stats_hw']}"
              f" comps {s['failed_components']}"
              f" | d36 {s['d36']['n_hw_fail']} {s['d36']['failing']}")


if __name__ == "__main__":
    main()
