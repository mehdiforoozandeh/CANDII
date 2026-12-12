"""Round-7 fits (t412 plan v6, chunk C24r7), from EIC real data, made before any round-7 set.

  python3 cruxvault/results/t412_v6_r7/fit_r7.py   (worktree as cwd; reads diag_summary.json)

Inputs:
  cruxvault/results/t412_qc2_effects/pair_values.tsv  real per-pair values (C15, Solar job
      513290), train split only; lr_sig_<k> is the depth-null-corrected log ratio (D4).
  cruxvault/results/t412_v6_r6/<set>/effects.json  the round-6 synthetic medians: they give the
      generator's own map from local rate to signal stratum at the old exponent.
  cruxvault/results/t412_v6_r7/diag_summary.json  the small summary of Solar job 513587
      (summarize_diag.py): real nodedup PBC2 and duplicate share, real and round-6 MAPQ-0 extra
      reads per GC decile, real depth pairs per run type.
Writes fits_r7.json:
  dup     per class: signal_exp and mix, least squares of the stratum model
          lr_k = log(1 + r w_k) - log(1 + r) + c, w_k = (1 - a) + a W_k(e), on strata 4..11 of
          the real train medians (W_k(e) from the round-6 synthetic medians at the old exponent
          e0: W_k(e) = W_k(e0)^(e / e0)); r = the class's measured duplicate share (priors).
          cluster_size k: PBC2 = 1/r + 1/k for NB(r, k) copies per molecule, so
          1/k = PBC2 - 1/r with the real median PBC2 and r of the nodedup pairs; no k when
          1/k <= 0 or no PBC2 is recorded.
  q0_gc   per class: weight_b = real share_b / synthetic share_b, share_b = (extra reads per
          parent read in GC decile b) / (q - 1), medians over pairs; clipped to [0.1, 10].
  depth_pe per class: 0 when the real train depth pairs of the class hold no paired-end parent.
"""
import csv
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
P6 = json.loads((ROOT / "tools/t412/priors_v6_r6.json").read_text())
SETS = ("v6_r6", "v6_r6_s6", "v6_r6_s11")
D = json.loads((HERE / "diag_summary.json").read_text())


def dup_fit(cls):
    rows = [r for r in csv.DictReader(open(ROOT / "cruxvault/results/t412_qc2_effects/"
                                           "pair_values.tsv"), delimiter="\t")
            if r["split"] == "train" and r["key"] == "nodedup" and r["assay_class"] == cls]

    def f(x):
        try:
            return float(x)
        except ValueError:
            return np.nan
    real = np.nanmedian(np.array([[f(r[f"lr_sig_{k}"]) for k in range(12)] for r in rows]), 0)
    syn = np.median([[json.loads((ROOT / f"cruxvault/results/t412_v6_r6/{s}/effects.json")
                                 .read_text())["covariates"]["nodedup"]["classes"][cls]
                      ["stats"][f"lr_sig_{k}"]["syn_median"] for k in range(12)] for s in SETS], 0)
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
    out = {"n_real_pairs": len(rows), "rate": r, "signal_exp_old": e0,
           "signal_exp": round(best[1], 3), "mix": round(best[2], 3), "sse": best[0],
           "real_lr_sig": [round(float(x), 4) for x in real],
           "r6_syn_lr_sig": [round(float(x), 4) for x in syn]}
    m = D["nodedup_meta"].get(cls, {})
    pbc2 = m.get("pbc2", {}).get("median")
    rr = m.get("r", {}).get("median")
    out["pbc2_median"], out["r_pairs_median"] = pbc2, rr
    inv = (pbc2 - 1.0 / rr) if (pbc2 and rr and rr > 0) else None
    out["inv_k"] = inv
    out["weak"] = bool(best[1] >= 2.5 - 1e-9 or best[1] <= 1e-9)   # exponent at a grid edge
    out["cluster_size"] = round(1.0 / inv, 4) if (inv is not None and inv > 0) else None
    return out


def q0_gc(cls):
    g = D["q0_gc_share"].get(cls)
    if not g or g["n_real"] < 3 or g["n_syn"] < 3:
        return None
    w = np.clip(np.array(g["real"]) / np.maximum(np.array(g["syn"]), 1e-9), 0.1, 10.0)
    return {"weights": [round(float(x), 4) for x in w], **g}


classes = ("accessibility_atac", "accessibility_dnase", "broad_histone", "control",
           "narrow_histone")
fits = {"dup": {c: dup_fit(c) for c in classes},
        "q0_gc": {c: q0_gc(c) for c in classes},
        "depth_pe": {c: (0.0 if D["depth_train_pe"].get(c, 0) == 0
                         and D["depth_train_se"].get(c, 0) > 0 else 1.0) for c in classes},
        "depth_train_pe": D["depth_train_pe"], "depth_train_se": D["depth_train_se"]}
(HERE / "fits_r7.json").write_text(json.dumps(fits, indent=1, sort_keys=True) + "\n")
for c in classes:
    d = fits["dup"][c]
    print(c, "exp %.2f->%.2f mix %.2f k %s" % (d["signal_exp_old"], d["signal_exp"], d["mix"],
                                                d["cluster_size"]),
          "depth_pe", fits["depth_pe"][c], "q0_gc", None if not fits["q0_gc"][c]
          else fits["q0_gc"][c]["weights"])
