"""Write EFFECTS_TESTABLE.md (t412 plan v6, chunk C13t, D35) from this folder's outputs:
ref/effects_ref.json (calibration), min_real_curve.json, <set>/effects.json (new scorer) and
../t412_v6_r4/<set>/effects.json (old scorer, round 4). Laptop, stdlib only.
"""
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
SETS = (("v6_r4", "default, seed 1"), ("v6_r4_s6", "default, seed 6"),
        ("v6_r4_ctrllv", "control library-variation test arm, seed 1"))
KEYS = ("depth0.50", "depth0.25", "depth0.125", "nodedup", "mapq0", "readlen", "runtype")
TARGET = 0.90


def load(p):
    return json.loads(Path(p).read_text())


def nfail(e):
    return sum(x["status"] == "fail" for x in e.get("stats", {}).values())


def main():
    ref = load(HERE / "ref/effects_ref.json")
    cal = ref["calibration"]
    curve = load(HERE / "min_real_curve.json")
    mr = ref["min_real_pairs"]
    held = load(HERE / "ref/effects_heldout.json")
    L = ["# QC v2 covariate effects: testable strata only (D35)", "",
         "## Rule", "",
         "Every real and synthetic pair carries a run-type stratum: the parent's `run_type`. "
         "The real 5-95 % ranges are built per (effect, assay class, run type) stratum from the "
         "real training pairs. A synthetic pair is compared only with real pairs of its own "
         f"stratum. A stratum with fewer than {mr} real training pairs, or fewer than 3 synthetic "
         "pairs, is \"not testable\": its pairs never pass or fail. An effect passes when every "
         "testable stratum passes, fails when one fails, and is \"not testable\" when no stratum "
         "is testable. Read length is not a stratum: the scorer does not stratify by it.", "",
         f"Minimum count: {mr} real training pairs. Reason: the calibration curve "
         "(`min_real_curve.py`, `min_real_curve.json`). It subsamples n training pairs of each "
         f"stratum with at least 3 val pairs ({len(curve['strata'])} strata), {curve['draws']} "
         "draws per n, builds the ranges from the subset and scores the val pairs as if "
         f"synthetic. {mr} is the smallest n from which the mean held-out pass rate stays at or "
         f"above {TARGET} (D30):", "",
         "| n real pairs | strata | held-out pass rate |", "|---|---|---|"]
    for c in curve["curve"]:
        if c["n"] in (3, 5, 8, 10, 12, 13, 14, 15, 16, 20, 30, 40, 66, 119):
            L.append(f"| {c['n']} | {c['n_strata']} | {c['pass_rate']:.3f} |")
    L += ["", "The strata in the curve change above n = 10 and n = 15 (the two read-length "
          "strata drop out), so the curve above 15 reflects the histone depth, nodedup and mapq0 "
          "strata only.", "",
          "## Calibration (held-out real pairs, Slurm job "
          f"{', '.join(ref['slurm_job_ids']) or 'none'})", "",
          f"The val pairs scored as a synthetic set pass {cal['heldout_real_pass_rate']:.3f} of "
          f"{cal['n_heldout_cells']} testable (effect, class, run type) strata "
          f"({cal['n_heldout_pairs']} val pairs). Band A1 [0.80, 0.97] status: {cal['status']}. "
          f"Single val pair values fall inside their stratum's range at rate "
          f"{cal['per_pair_coverage']:.3f} (nominal 0.90). The old scorer (C15, one stratum per "
          "class, minimum 3) passed 0.917 of 12 cells. Its one failing cell (readlen, "
          "narrow_histone, 10 training pairs) is below the minimum and is now not testable. "
          f"The final line uses D30's target ({TARGET}); against band A1 the rate is "
          f"{cal['status']}. With {cal['n_heldout_cells']} strata, one failing stratum moves "
          f"the rate by {1 / max(cal['n_heldout_cells'], 1):.2f}, so the rate is coarse; the "
          "per-pair rate above is the finer check.", "",
          "| effect | class | run type | train pairs | val pairs | held-out |", "|---|---|---|---|---|---|"]
    for key in KEYS:
        for cls, c in held["covariates"][key]["classes"].items():
            for rt, e in c["run_types"].items():
                L.append(f"| {key} | {cls} | {rt} | {e['n_real_pairs']} | {e['n_syn_pairs']} | "
                         f"{e['status']} |")
    L += ["", "## Round-4 sets rescored (chr21)", "",
          "Old = round-4 `qc2_effects.py score` (`../t412_v6_r4/<set>/effects.json`). New = this "
          "scorer. Coverage = testable synthetic pairs / all synthetic pairs. Failing statistics "
          "are summed over the testable strata (34 statistics per stratum).", ""]
    new = {s: load(HERE / s / "effects.json") for s, _ in SETS}
    old = {s: load(HERE.parent / "t412_v6_r4" / s / "effects.json") for s, _ in SETS}
    L += ["| effect | " + " | ".join(f"{s} old | {s} new | {s} coverage" for s, _ in SETS) + " |",
          "|---|" + "---|---|---|" * len(SETS)]
    for key in KEYS:
        cells = []
        for s, _ in SETS:
            k = new[s]["covariates"][key]
            nf = sum(nfail(e) for c in k["classes"].values() for e in c["run_types"].values())
            cells += [old[s]["covariates"][key]["status"],
                      k["status"] + (f" ({nf} stats)" if k["status"] == "fail" else ""),
                      k["coverage"]]
        L.append(f"| {key} | " + " | ".join(cells) + " |")
    L += ["", "Sets: " + "; ".join(f"`{s}` = {d}" for s, d in SETS) + ".", "",
          "### Per stratum (default set v6_r4, seed 1; seed 6 in brackets)", "",
          "| effect | class | run type | real pairs | syn pairs | status | failing stats |",
          "|---|---|---|---|---|---|---|"]
    for key in KEYS:
        for cls, c in new["v6_r4"]["covariates"][key]["classes"].items():
            for rt, e in c["run_types"].items():
                e6 = new["v6_r4_s6"]["covariates"][key]["classes"].get(cls, {}).get(
                    "run_types", {}).get(rt, {})
                L.append(f"| {key} | {cls} | {rt} | {e['n_real_pairs']} | {e['n_syn_pairs']} | "
                         f"{e['status']} [{e6.get('status', '-')}] | {nfail(e)} [{nfail(e6)}] |")
    rate = cal["heldout_real_pass_rate"]
    st = "calibrated" if rate >= TARGET else "uncalibrated"
    L += ["", f"Calibration: {st} ({rate:.3f})"]
    (HERE / "EFFECTS_TESTABLE.md").write_text("\n".join(L) + "\n")


if __name__ == "__main__":
    main()
