"""t406 S1: the sparse-set thinning rule on a synthetic eval set (plan chunk S1)."""
import numpy as np
import pytest

from tools.t406 import sparse_set as S

CLS = {"H3K4me3": "narrow_histone", "H3K27ac": "narrow_histone", "H3K9ac": "narrow_histone",
       "H3K4me2": "narrow_histone", "H3K4me1": "broad_histone", "H3K27me3": "broad_histone",
       "H3K36me3": "broad_histone", "H3K9me3": "broad_histone", "DNase-seq": "accessibility_dnase",
       "ATAC-seq": "accessibility_atac", "chipseq-control": "control"}


def _meas(rows):
    return {m: {"measurement_id": m, "assay": a, "assay_class": CLS[a], "cell": c,
                "eic_track": t} for m, a, c, t in rows}


def _profile():
    """51 blind rows with the plan's joint counts."""
    joint = {(1, 0): 22, (2, 0): 6, (2, 1): 1, (3, 0): 11, (3, 1): 3, (5, 2): 2, (9, 0): 2,
             (9, 4): 2, (12, 0): 2}
    out = []
    for (n, k), c in joint.items():
        out += [{"track": f"B{n}_{k}_{i}", "n_inputs": n, "n_same_class_inputs": k,
                 "input_assays": "DNase-seq" if n == 1 else f"p{n}{k}"} for i in range(c)]
    return out


def _evalset(n_targets=43):
    """Every target: an H3K9ac target with 20 other assays as inputs (7 same-class, 12 of other
    classes and the control), so every slot is feasible for every target."""
    rows, targets = [], []
    for a in ("H2AFZ", "H3K18ac", "H3K14ac", "H4K8ac"):
        CLS[a] = "narrow_histone"
    for a in ("H3K79me1", "H3K79me2", "H4K20me1", "H3K9me1", "H3F3A", "H3K9me2"):
        CLS[a] = "broad_histone"
    for i in range(n_targets):
        c = f"C{i:02d}"
        tgt = f"T{i:02d}"
        rows.append((tgt, "H3K9ac", c, f"{c}M30"))
        ins = []
        for a in [x for x in CLS if x not in ("H3K9ac",)]:
            m = f"{c}_{a}"
            rows.append((m, a, c, ""))
            ins.append(m)
        targets.append({"target": tgt, "inputs": ins, "regime": "leave_one_assay_out",
                        "split": "val", "cell": c})
    targets.append({"target": "T00", "inputs": [], "regime": "accessibility_only", "split": "val"})
    return {"imputation_targets": targets, "seed": 7}, _meas(rows)


def test_slots_are_the_plans():
    slots = S.largest_remainder(S.joint_counts(_profile()), 43)
    assert slots == S.SLOTS_FIXED
    assert sum(slots.values()) == 43
    assert sum(v for k, v in slots.items() if k[1] == 0) == 36
    assert slots[(1, 0)] == 18
    sl = S.slot_list(slots)
    assert sl[:2] == [(12, 0), (12, 0)] and sl[2:4] == [(9, 4), (9, 4)] and sl[-1] == (1, 0)


def test_feasibility_order():
    # three targets; only "c" is feasible for (2,1); the seeded order decides among the others
    t = {m: {"measurement_id": m, "track": m, "assay_class": "narrow_histone",
             "inputs": {"DNase-seq": "accessibility", "chipseq-control": "control"}}
         for m in ("a", "b")}
    t["c"] = {"measurement_id": "c", "track": "c", "assay_class": "narrow_histone",
              "inputs": {"H3K4me3": "narrow_histone", "chipseq-control": "control"}}
    who = S.assign(list(t.values()), [(2, 1), (1, 0), (1, 0)])
    assert who["c"] == (2, 1)
    order = [["a", "b", "c"][i] for i in np.random.default_rng(0).permutation(3)]
    first = next(m for m in order if m != "c")
    assert who[first] == (1, 0)
    with pytest.raises(SystemExit):
        S.assign(list(t.values()), [(2, 1), (2, 1)])


def test_kept_input_priority():
    t = {"track": "x", "assay_class": "narrow_histone",
         "inputs": {"H3K27ac": "narrow_histone", "H3K4me3": "narrow_histone",
                    "H3K9ac": "narrow_histone", "ATAC-seq": "accessibility",
                    "DNase-seq": "accessibility", "H3K4me1": "broad_histone",
                    "chipseq-control": "control"}}
    assert S.kept_assays(t, (1, 0)) == ["DNase-seq"]
    assert S.kept_assays(t, (2, 1)) == ["chipseq-control", "H3K4me3"]
    assert S.kept_assays(t, (3, 0)) == ["chipseq-control", "DNase-seq", "ATAC-seq"]
    assert S.kept_assays(t, (5, 2)) == ["chipseq-control", "H3K4me3", "H3K27ac", "DNase-seq",
                                        "ATAC-seq"]
    # control taken last when n is 1 and nothing else of another class exists
    u = {"track": "u", "assay_class": "narrow_histone",
         "inputs": {"H3K4me3": "narrow_histone", "chipseq-control": "control"}}
    assert S.kept_assays(u, (1, 0)) == ["chipseq-control"]
    # rest in the seeded order over the sorted remaining names
    v = {"track": "v", "assay_class": "accessibility",
         "inputs": {"H3K36me3": "broad_histone", "H3K4me1": "broad_histone",
                    "H3K9me3": "broad_histone", "chipseq-control": "control"}}
    rest = S.seeded_order(["H3K36me3", "H3K4me1", "H3K9me3"])
    assert S.kept_assays(v, (1, 0)) == rest[:1]
    assert S.kept_assays(v, (3, 0)) == ["chipseq-control"] + rest[:2]


def test_build_counts_and_determinism():
    ev, meas = _evalset()
    prof = _profile()
    r1, s1 = S.build(ev, meas, prof)
    r2, s2 = S.build(ev, meas, prof)
    assert r1 == r2 and s1 == s2
    assert len(r1) == 43
    assert sum(int(r["n_same_sparse"]) == 0 for r in r1) == 36
    assert sum(int(r["n_inputs_sparse"]) == 1 for r in r1) == 18
    assert len(s1["imputation_targets"]) == 43 and s1["seed"] == 7
    dense = {t["target"]: set(t["inputs"]) for t in ev["imputation_targets"]
             if t["regime"] == "leave_one_assay_out"}
    for t, r in zip(sorted(s1["imputation_targets"], key=lambda t: t["target"]), r1):
        assert t["regime"] == "leave_one_assay_out" and t["split"] == "val"
        assert set(t["inputs"]) <= dense[t["target"]]
        assert len(t["inputs"]) == int(r["n_inputs_sparse"])
    assert all(r["pattern_exact"] in (0, 1) for r in r1)


@pytest.mark.parametrize("delta,want", [(-0.12, "supports"), (0.0, "refutes"), (-0.03, "partial")])
def test_verdict_on_planted_deltas(delta, want):
    rng = np.random.default_rng(1)
    rows = [{"track": f"T{i:02d}", "assay_class": "narrow_histone", "n_inputs_dense": 6,
             "n_inputs_sparse": 1 + i % 3, "n_same_sparse": 0, "pattern_exact": 1}
            for i in range(43)]
    dense = {r["track"]: 0.6 for r in rows}
    noise = rng.normal(0, 0.002, 43) if delta else rng.normal(0, 0.02, 43)
    sparse = {r["track"]: 0.6 + delta + e for r, e in zip(rows, noise)}
    pos = {"mean_combined": 5.0, "n_combined": 43, "position": 3}
    _, summ = S.compare(rows, dense, sparse, pos, n_boot=2000)
    got = {r["key"]: r["value"] for r in summ}
    assert got["verdict_h102"] == want
    assert got["drop"] == pytest.approx(S.DENSE_ENTRY - got["median_gwcorr_sparse"])


def test_verdict_rule():
    assert S.verdict(0.1, -0.12, -0.08, 0.1) == "supports"
    assert S.verdict(0.1, -0.12, 0.01, 0.1) == "refutes"
    assert S.verdict(0.05, -0.06, -0.04, 0.05) == "partial"
    assert S.verdict(0.08, -0.1, -0.07, 0.0796) == "supports"
