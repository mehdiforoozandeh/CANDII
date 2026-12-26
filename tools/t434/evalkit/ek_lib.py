"""t434 evalkit: the shared pieces of the pilot ruler (regions, masks, measures, the thinning rule).

Exploration only. Every number of this kit is a PILOT number: fixed regions of chr21, one
chromosome, no bootstrap groups. It is not a board number.
"""
from __future__ import annotations

import hashlib
import json
import os
import zlib
from pathlib import Path

import numpy as np

EIC = "/project/compbio-lab/mfa76/eic/eic_v1_7_acc34of34"
MIRROR = f"{EIC}/root/scratch/mforooz"
TABLES = f"{EIC}/tables_solar"
GENOME = f"{MIRROR}/t434_rebuild_v2/genome"
EVALSET = f"{MIRROR}/t434_rebuild_v2/eval/eic_v1_7_acc34of34/evalset.json"
CHALLENGE = "/project/compbio-lab/EIC"                 # the 2019 download: training_data, validation_data
KIT_HOME = os.environ.get("EVALKIT_HOME", "/project/compbio-lab/mfa76/explore/evalkit")
CACHE = Path(os.environ.get("EVALKIT_CACHE", f"{KIT_HOME}/cache"))

CHROM = "chr21"
REGION_BINS = 2048          # 51.2 kb
N_REGIONS = 200             # 409,600 bins, 22% of chr21
REGION_SEED = 20261222      # the draw of tools/t434/iter_pilot.py --region-bins 2048 --windows 200
EDGE = 8                    # bins masked at both ends of every region (box reach of d <= 400 bp)
CONDS = ("full", "thin3")

# the challenge's measures (eic_score.MEASURES9) without msevar, as the repo's validation board
SIGNAL_METRICS = ["mse", "gwcorr", "gwspear", "mseprom", "msegene", "mseenh", "mse1obs", "mse1imp"]
COUNT_METRICS = ["nll", "crps", "crps_oracle_scaled", "scale_error"]
HIGHER_IS_BETTER = {"gwcorr", "gwspear"}


def thin3(target: str, inputs: list) -> list:
    """The thinned-inputs rule of tools/t434/gaze3_arms_score.py (branch exp/t434-gaze3-arms),
    copied exactly: at most 3 of the sorted inputs, a seeded draw that depends on the target only."""
    s = sorted(inputs)
    if len(s) <= 3:
        return s
    rng = np.random.default_rng([20261225, zlib.crc32(target.encode())])
    return [s[i] for i in sorted(rng.choice(len(s), 3, replace=False))]


def draw_regions(n_bins: int, whole: bool = False) -> list:
    """Region starts on the grid of REGION_BINS. Default: the 200 seeded regions of iter_pilot.py.
    whole: every non-overlapping region of the chromosome (the tail under one region is left out)."""
    G = REGION_BINS
    if whole:
        return list(range(0, n_bins - G + 1, G))
    starts = list(range(0, n_bins - G + 1, G))
    if starts[-1] + G < n_bins:
        starts.append(n_bins - G)                       # minicandi.predict.tiles(n, G, G)
    rng = np.random.default_rng(REGION_SEED)
    return sorted(int(w) for w in rng.choice(starts, size=min(N_REGIONS, len(starts)), replace=False))


def load_regions(whole: bool = False) -> dict:
    d = json.loads((CACHE / "regions.json").read_text())
    starts = draw_regions(d["n_bins"], whole)
    if not whole and starts != d["starts"]:
        raise RuntimeError("regions.json does not hold the seeded draw")
    return {"n_bins": d["n_bins"], "starts": starts, "whole": whole}


def gather(track: np.ndarray, starts: list) -> np.ndarray:
    """[len(starts) * REGION_BINS] of a whole-chromosome array; bins past its end read 0."""
    G = REGION_BINS
    out = np.zeros((len(starts), G), np.float64)
    for i, s in enumerate(starts):
        seg = track[s:s + G]
        out[i, :len(seg)] = seg
    return out.ravel()


def load_masks(starts: list) -> dict:
    """keep (bool): not a region edge, not blacklisted. prom, gene, enh: how many annotation
    intervals cover the bin (a bin in two genes counts twice, as the challenge's code)."""
    a = np.load(CACHE / "annot_chr21.npz")
    G = REGION_BINS
    keep = np.ones((len(starts), G), bool)
    keep[:, :EDGE] = False
    keep[:, -EDGE:] = False
    keep = keep.ravel() & (gather(a["blacklist"], starts) == 0)
    return {"keep": keep, **{k: gather(a[k], starts) for k in ("prom", "gene", "enh")}}


def rank_average(x: np.ndarray) -> np.ndarray:
    from scipy.stats import rankdata
    return rankdata(x, "average")


def _top1(v: np.ndarray) -> float:
    """eic_score._top1_threshold: sort(v)[-int(0.01 N)]."""
    s = np.sort(v)
    n1 = int(len(s) * 0.01)
    return s[len(s) - n1] if n1 else s[0]


def _corr(a, b) -> float:
    a, b = a - a.mean(), b - b.mean()
    d = float(np.sqrt((a * a).sum() * (b * b).sum()))
    return float((a * b).sum() / d) if d > 0 else float("nan")


def signal_metrics(truth: np.ndarray, pred: np.ndarray, masks: dict) -> dict:
    """The challenge's measures (formulas of eic_score.score_reference) on the kept bins.
    Differences from the challenge: one chromosome's regions, not the genome; blacklisted bins are
    masked in place, so annotation intervals are not shifted by the deletion; no msevar."""
    k = masks["keep"]
    t, p = truth[k].astype(np.float64), pred[k].astype(np.float64)
    d2 = (t - p) ** 2
    out = {"mse": float(d2.mean()), "gwcorr": _corr(t, p),
           "gwspear": _corr(rank_average(t), rank_average(p))}
    for name, key in (("mseprom", "prom"), ("msegene", "gene"), ("mseenh", "enh")):
        w = masks[key][k]
        out[name] = float((w * d2).sum() / w.sum()) if w.sum() > 0 else float("nan")
    out["mse1obs"] = float(d2[t >= _top1(t)].mean())
    out["mse1imp"] = float(d2[p >= _top1(p)].mean())
    out["nmse"] = float(d2.mean() / t.var()) if t.var() > 0 else float("nan")   # reported, not ranked
    return out


def sha256_file(path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for blk in iter(lambda: fh.read(1 << 20), b""):
            h.update(blk)
    return h.hexdigest()


def summarize(rows: list) -> dict:
    out = {}
    for cond in sorted({r["cond"] for r in rows}):
        mine = [r for r in rows if r["cond"] == cond]
        out[cond] = {"targets": len(mine)}
        for m in SIGNAL_METRICS + ["nmse"] + COUNT_METRICS:
            v = [r[m] for r in mine if r.get(m) is not None and np.isfinite(r[m])]
            out[cond][m] = float(np.mean(v)) if v else None
            out[cond]["n_" + m] = len(v)
    return out


def write_json(path, obj) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".tmp")
    tmp.write_text(json.dumps(obj, indent=1))
    os.replace(tmp, path)
