"""Round-8 fits (t412 plan v6, chunk C24r8), from EIC real data, made before any round-8 set.

  python3 cruxvault/results/t412_v6_r8/fit_r8.py   (worktree as cwd; reads diag_r8.json)

Inputs:
  ../t412_qc2_effects/pair_values.tsv  real per-pair values (C15, Solar job 513290): train pairs
      set the v1 effects bands; val pairs only enter the check's calibration.
  ../t412_v6_r7/fits_r7.json, diag_summary.json  the round-7 fits (train pairs) and the round-6
      synthetic MAPQ-0 GC shares they were divided by.
  ../t412_v6_r6/<set>/effects.json  round-6 synthetic lr_sig medians (the map from local rate to
      signal stratum, as in round 7).
  diag_r8.json  (Solar job 513634, diag_r8.py): real pair metadata (run type, PBC2) for train
      and val, the extra-read shares per GC decile and mappability stratum of the real train,
      real val and round-7 synthetic nodedup / mapq0 pairs, and the run-type split of the
      round-7 effects scores.
Writes fits_r8.json:
  heldout   per class: the round-7 dedup and MAPQ-0 GC fits redone on the val pairs only (the
            pairs that set no band), with the same model and the same synthetic denominators;
            "none" where the class has fewer than 3 val pairs.
  depth_pe  per class: real depth pairs per parent run type (train), and for the control the
            real paired-end pairs' values on the statistics the round-7 paired-end synthetic
            pairs fail, against the v1 band.
  dup_map   per class (ATAC, control): weight_s = real train share / round-7 synthetic share of
            the nodedup extra reads per mappability stratum (medians), clipped to [0.25, 4].
  q0_map    per class (DNase, control): the same for the mapq0 extra reads.
"""
import csv
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
RES = HERE.parent
ROOT = HERE.parents[2]
P6 = json.loads((ROOT / "tools/t412/priors_v6_r6.json").read_text())
F7 = json.loads((RES / "t412_v6_r7/fits_r7.json").read_text())
D7 = json.loads((RES / "t412_v6_r7/diag_summary.json").read_text())
D8 = json.loads((HERE / "diag_r8.json").read_text())
REF = json.loads((ROOT / "tools/t412/fits/effects_ref.json").read_text())["covariates"]
R6 = ("v6_r6", "v6_r6_s6", "v6_r6_s11")
R7 = ("v6_r7", "v6_r7_s6", "v6_r7_s11")
CLASSES = ("accessibility_atac", "accessibility_dnase", "broad_histone", "control",
           "narrow_histone")
MIN_PAIRS = 3
CLIP = (0.25, 4.0)
PV = [r for r in csv.DictReader(open(RES / "t412_qc2_effects/pair_values.tsv"), delimiter="\t")]


def _f(x):
    try:
        v = float(x)
        return v if np.isfinite(v) else np.nan
    except (TypeError, ValueError):
        return np.nan


def dup_fit(cls, split):
    """fit_r7.dup_fit with the real pairs of `split`."""
    rows = [r for r in PV if r["split"] == split and r["key"] == "nodedup"
            and r["assay_class"] == cls]
    if len(rows) < MIN_PAIRS:
        return {"n_real_pairs": len(rows), "fit": "none (fewer than 3 pairs)"}
    real = np.nanmedian(np.array([[_f(r[f"lr_sig_{k}"]) for k in range(12)] for r in rows]), 0)
    syn = np.median([[json.loads((RES / f"t412_v6_r6/{s}/effects.json").read_text())
                      ["covariates"]["nodedup"]["classes"][cls]["stats"][f"lr_sig_{k}"]
                      ["syn_median"] for k in range(12)] for s in R6], 0)
    r, e0 = P6[f"dup.{cls}.rate"], P6[f"dup.{cls}.signal_exp"]
    w0 = ((1 + r) * np.exp(syn) - 1) / r
    ok = (np.arange(12) >= 4) & (w0 > 0) & np.isfinite(real)
    best = (np.inf, e0, 1.0)
    for e in np.linspace(0, 2.5, 51):
        W = np.maximum(w0, 1e-9) ** (e / e0)
        for a in np.linspace(0, 1, 101):
            pred = np.log(1 + r * ((1 - a) + a * W)) - np.log(1 + r)
            d = (pred - real)[ok]
            d = d - d.mean()
            sse = float((d ** 2).sum())
            if sse < best[0]:
                best = (sse, float(e), float(a))
    out = {"n_real_pairs": len(rows), "signal_exp": round(best[1], 3),
           "mix": round(best[2], 3), "sse": best[0],
           "real_lr_sig": [round(float(x), 4) for x in real]}
    ids = {r["view"] for r in rows}
    meta = [m for m in D8["meta"] if m["view"] in ids]
    pbc2 = [_f(m["p_pbc2"]) for m in meta]
    pbc2 = [x for x in pbc2 if np.isfinite(x)] or [_f(m["v_pbc2"]) for m in meta]
    pbc2 = [x for x in pbc2 if np.isfinite(x)]
    rr = [_f(m["v_depth_reads"]) / _f(m["p_depth_reads"]) - 1 for m in meta]
    rr = [x for x in rr if np.isfinite(x)]
    p2 = float(np.median(pbc2)) if pbc2 else None
    r_ = float(np.median(rr)) if rr else None
    inv = (p2 - 1.0 / r_) if (p2 and r_ and r_ > 0) else None
    out.update({"pbc2_median": p2, "n_pbc2": len(pbc2), "r_pairs_median": r_, "inv_k": inv,
                "cluster_size": round(1.0 / inv, 4) if (inv is not None and inv > 0) else None,
                "weak": bool(best[1] >= 2.5 - 1e-9 or best[1] <= 1e-9)})
    return out


def q0_gc(cls, src):
    s = D8["shares"].get(src, {}).get(f"mapq0|{cls}")
    syn = D7["q0_gc_share"].get(cls, {}).get("syn")
    if not s or s["n"] < MIN_PAIRS or not syn:
        return {"n_real": s["n"] if s else 0, "weights": None}
    w = np.clip(np.array(s["gc"]) / np.maximum(np.array(syn), 1e-9), 0.1, 10.0)
    return {"n_real": s["n"], "weights": [round(float(x), 4) for x in w]}


def stratum_weights(key, cls):
    """real train share / round-7 synthetic share per mappability stratum (medians of the
    3 sets' medians), clipped, renormalized to a mean of 1 over the strata the real pairs fill."""
    real = D8["shares"]["real_train"].get(f"{key}|{cls}")
    syn = [D8["shares"][s].get(f"{key}|{cls}") for s in R7]
    syn = [x for x in syn if x]
    if not real or real["n"] < MIN_PAIRS or not syn:
        return None
    sm = np.nanmedian(np.array([x["map"] for x in syn], np.float64), 0)
    rm = np.array(real["map"], np.float64)
    ok = np.isfinite(rm) & np.isfinite(sm) & (sm > 1e-6) & (rm > 0)
    w = np.ones_like(rm)
    w[ok] = np.clip(rm[ok] / sm[ok], *CLIP)
    return {"n_real": real["n"], "n_syn": [x["n"] for x in syn],
            "real_share": [round(float(x), 4) for x in rm],
            "r7_syn_share": [round(float(x), 4) for x in sm],
            "weights": [round(float(x), 4) for x in w]}


def depth_pe():
    out = {}
    pe = {}
    for m in D8["meta"]:
        if m["split"] == "train" and m["key"].startswith("depth"):
            k = (m["class"], m["key"], m["p_run_type"] or "?")
            out[str(k)] = out.get(str(k), 0) + 1
            if m["class"] == "control" and m["p_run_type"] == "paired-ended":
                pe[m["view"]] = m["key"]
    vals = {}
    for r in PV:
        if r["view"] in pe:
            key = pe[r["view"]]
            band = REF[key]["classes"]["control"]["stats"]
            fails = sorted(s for s in band if s in r and np.isfinite(_f(r[s]))
                           and not band[s]["real_lo"] <= _f(r[s]) <= band[s]["real_hi"])
            vals.setdefault(key, []).append({"view": r["view"], "outside_band": fails})
    syn_fail = {}
    for s in R7:
        for k, v in D8["runtype_score"][s]["paired"].items():
            if k.endswith("|control") and k.startswith("depth"):
                syn_fail.setdefault(k.split("|")[0], {})[s] = v.get("fails", [])
    return {"train_pairs_by_runtype": out, "control_pe_real": vals,
            "control_pe_r7_syn_fails": syn_fail}


fits = {"heldout": {c: {"dup_train_r7": {k: F7["dup"][c].get(k) for k in
                                         ("n_real_pairs", "signal_exp", "mix", "cluster_size",
                                          "pbc2_median")},
                        "dup_val": dup_fit(c, "val"),
                        "q0_gc_train_r7": (F7["q0_gc"][c] or {}).get("weights"),
                        "q0_gc_val": q0_gc(c, "real_val")} for c in CLASSES},
        "depth_pe": depth_pe(),
        "dup_map": {c: stratum_weights("nodedup", c) for c in ("accessibility_atac", "control")},
        "q0_map": {c: stratum_weights("mapq0", c) for c in ("accessibility_dnase", "control")}}
(HERE / "fits_r8.json").write_text(json.dumps(fits, indent=1, sort_keys=True) + "\n")
for c in CLASSES:
    h = fits["heldout"][c]
    print(c, "train", h["dup_train_r7"], "| val", {k: h["dup_val"].get(k) for k in
          ("n_real_pairs", "signal_exp", "mix", "cluster_size", "pbc2_median", "fit")})
    print("   q0_gc train", h["q0_gc_train_r7"], "| val", h["q0_gc_val"])
print("dup_map", {c: v and v["weights"] for c, v in fits["dup_map"].items()})
print("q0_map", {c: v and v["weights"] for c, v in fits["q0_map"].items()})
print("depth_pe", json.dumps(fits["depth_pe"])[:1500])
