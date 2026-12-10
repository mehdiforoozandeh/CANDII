"""t406 E1: the fixed arm rules of corrfix on synthetic rows (no cluster data)."""
import numpy as np

from tools.t406 import corrfix as F


def _rows():
    """Two sets; pefold has 3 training broad tracks and 1 validation narrow track."""
    rows = []
    spec = [("pefold", "C25M17", "broad_histone", "train", 0.30),
            ("pefold", "C25M18", "broad_histone", "train", 0.40),
            ("pefold", "C31M18", "broad_histone", "train", 0.50),
            ("pefold", "C25M21", "narrow_histone", "val", 0.60)]
    spec += [("sparse", f"C0{i}M17", "broad_histone", "val", 0.5) for i in range(1, 6)]
    spec += [("sparse", "C03M02", "accessibility", "val", 0.7)]
    for s, t, cls, ie, g in spec:
        for v in F.VARIANTS_OFFICIAL:
            gain = {"pow_1.5": 0.02, "clip_99.9": 0.01, "scale_4": 0.03, "scale_2": 0.01,
                    "qn": -0.01}.get(v, -0.005 if v != "base" else 0.0)
            if t == "C31M18" and v == "pow_1.5":
                gain = -0.05                  # left out of C31M18's own fit, decisive elsewhere
            rows.append({"set": s, "track": t, "cell": t[:3], "assay": "A", "assay_class": cls,
                         "in_eic": ie, "variant": v, "truth_kind": "official",
                         "gwcorr": str(g + gain), "mse": "1.0", "top1_ratio": "0.5"})
        for v, gain in (("base", 0.0), ("qn", 0.02)):
            rows.append({"set": s, "track": t, "cell": t[:3], "assay": "A", "assay_class": cls,
                         "in_eic": ie, "variant": v, "truth_kind": "normalized",
                         "gwcorr": str(g + gain), "mse": "1.0", "top1_ratio": "0.5"})
    return rows


def test_scale_k_per_class():
    assert F.scale_variant("broad_histone") == "scale_4"
    assert F.scale_variant("narrow_histone") == "scale_2"
    assert F.scale_variant("accessibility") == "base"


def test_recal_maps_monotone():
    x = np.array([0.0, 1.0, 2.0, 4.0, 100.0])
    for v in F.RECAL_GRID:
        y = F.recal(x, v)
        assert np.all(np.diff(y) >= 0), v
    assert F.recal(x, "pow_2")[3] == 16.0
    assert F.recal(x, "clip_99")[-1] < 100.0


def test_recal_selection_training_only_and_loo():
    rows = _rows()
    arms, sel = F.arm_rows(rows)
    s = {(r["set"], r["track"]): r for r in sel}
    # no fit set ever holds a validation track or the target itself
    for r in sel:
        fit = r["fit_tracks"].split(",") if r["fit_tracks"] else []
        assert r["track"] not in fit or r["set"] == "sparse"
        assert "C25M21" not in fit
    # C31M18 is left out of its own fit: the others favour pow_1.5 (median of +0.02, +0.02)
    assert s[("pefold", "C31M18")]["selected"] == "pow_1.5"
    # C25M17's fit is C25M18 (+0.02) and C31M18 (-0.05): median -0.015, so clip_99.9 wins
    assert s[("pefold", "C25M17")]["selected"] == "clip_99.9"
    # narrow and accessibility have no training fit track: identity
    assert s[("pefold", "C25M21")]["selected"] == "base"
    assert s[("sparse", "C03M02")]["selected"] == "base"
    assert s[("sparse", "C01M17")]["n_fit"] == 3


def test_arm_rows_truth_kinds():
    arms, _ = F.arm_rows(_rows())
    cand, ref = arms["qn"]
    assert {r["truth_kind"] for r in cand} == {"normalized"}
    assert {r["variant"] for r in ref} == {"base"}
    cand, ref = arms["scale"]
    assert {r["variant"] for r in cand} == {"scale_4", "scale_2", "base"}


def test_verdict_rule():
    def eff(s, lo):
        return {"set": s, "group_kind": "all", "measure": "gwcorr", "boot_lo": lo}
    assert F.verdict([eff("sparse", 0.001), eff("pefold", -0.005)])["verdict"] == "pass"
    assert F.verdict([eff("sparse", 0.0), eff("pefold", 0.01)])["verdict"] == "partial"
    assert F.verdict([eff("sparse", 0.01), eff("pefold", -0.006)])["verdict"] == "partial"
    assert F.verdict([eff("sparse", -0.01), eff("pefold", -0.02)])["verdict"] == "fail"
