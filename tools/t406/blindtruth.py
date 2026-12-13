"""t406 F1: the depth and fragment length that made a MACS2 -log10 p bigWig, read off the track itself.

Diagnostic use of the blind truth only (allowed by the brief); nothing here is fitted for a prediction.

Background (ENCODE histone pipeline: MACS2 callpeak -B --SPMR, then bdgcmp -m ppois -S <depth / 1e6>):
- At each base the value is -log10 P(X > j), X ~ Poisson(lam), j = the integer pileup of tags, each tag
  extended to d bp, and lam = max(lam_bg, control windows). lam_bg = d * N / G, N = the depth MACS2
  scales to, G = 2.7e9. Where the control is sparse lam = lam_bg, so the track takes the values of a
  ladder v_j(lam_bg) = -log10 gammainc(j + 1, lam_bg), j = 0, 1, 2, ...
- Method 1 (lam_bg): the heaviest value of the track is rung 0 (no tag, floor background); lam from it,
  refined by solving v_j(lam) = a for every heavy value a that lies near a rung.
- Method 2 (d, independent of any metadata): inside floor regions, one tag adds a step j -> j + 1 at its
  start and a step j + 1 -> j exactly d bp later. The histogram over lags L of (up step at u, down step
  at u + L) peaks at L = d. Then N = lam_bg * G / d with no assumption about d.

    python tools/t406/blindtruth.py run --list LIST --task-id I --out DIR [--chroms chr20,chr21,chr22]
        LIST lines: "<set>\t<track>\t<bigWig path>\t<known d or ->\t<known N or ->"
        -> DIR/<set>__<track>.json
    python tools/t406/blindtruth.py collect --dir DIR --out TSV
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import sys
from pathlib import Path

import numpy as np

G = 2.7e9                 # MACS2 "hs" effective genome size, as the ENCODE pipeline passes it
MAX_LAG = 600
MIN_LAG = 40
JMAX = 60


def vj(j, lam):
    """-log10 P(X > j), X ~ Poisson(lam) (MACS2's strict upper tail)."""
    from scipy.special import gammainc
    return -np.log10(np.maximum(gammainc(np.asarray(j, np.float64) + 1.0, lam), 1e-300))


def lam_from_v0(v0: float) -> float:
    """Rung 0: v0 = -log10(1 - exp(-lam))."""
    return float(-math.log(1.0 - 10.0 ** (-v0)))


def atoms(v: np.ndarray, nd: int = 5):
    """Unique values (rounded to nd decimals; bdgcmp writes %.5f) with their base count."""
    r = np.round(v[np.isfinite(v)].astype(np.float64), nd)
    u, c = np.unique(r, return_counts=True)
    return u, c.astype(np.float64)


def _tol(a):
    return 1e-5 + 2e-4 * np.abs(a)


def fit_lambda(u: np.ndarray, c: np.ndarray, jmax: int = JMAX, ntop: int = 60):
    """lam_bg from the atoms (u values, c base counts). Every (heavy atom, rung j < 25) pair proposes a
    lam; the proposal whose ladder holds the largest share of the top-ntop atoms' mass wins (ties: the
    smaller lam). It is then refined by the weighted median of the exact lam of each matched atom of value
    >= 1e-3 (two or more significant digits). Returns (lam, share of top mass on the ladder, rungs matched)."""
    from scipy.optimize import brentq
    pos = (u >= 1e-4) & (u < 8)
    u, c = u[pos], c[pos]
    o = np.argsort(-c)[:ntop]
    a, w = u[o], c[o]

    def solve(k, ai):
        f = lambda x: float(vj(k, x)) - ai
        if not (f(1e-3) > 0 > f(40.0)):          # v_j falls as lam grows
            return None
        return brentq(f, 1e-3, 40.0, xtol=1e-12)

    def on_ladder(lam):
        lad = vj(np.arange(jmax), lam)
        dist = np.abs(a[:, None] - lad[None, :])
        k = np.argmin(dist, axis=1)
        return dist[np.arange(len(a)), k] <= _tol(a), k

    best = None
    for ai in a[:20]:
        for k in range(25):
            lam = solve(k, ai)
            if lam is None:
                continue
            on, _ = on_ladder(lam)
            sc = float(w[on].sum() / w.sum())
            if best is None or sc > best[0] + 1e-9 or (abs(sc - best[0]) <= 1e-9 and lam < best[1]):
                best = (sc, lam)
    if best is None:
        return float("nan"), 0.0, 0
    lam = best[1]
    on, k = on_ladder(lam)
    sel = on & (a >= 1e-3)
    if sel.any():
        ex = np.array([solve(int(kk), float(ai)) or np.nan for kk, ai in zip(k[sel], a[sel])])
        ok = np.isfinite(ex)
        if ok.any():
            ex, ww = ex[ok], w[sel][ok]
            srt = np.argsort(ex)
            cum = np.cumsum(ww[srt])
            lam = float(ex[srt][np.searchsorted(cum, cum[-1] / 2)])
    on, k = on_ladder(lam)
    return lam, float(w[on].sum() / w.sum()), int(len(np.unique(k[on])))


def rung_index(v: np.ndarray, lam: float, jmax: int = JMAX) -> np.ndarray:
    """Rung j of each base's value under lam, or -1 off the ladder (NaN -> -1)."""
    out = np.full(v.shape, -1, np.int32)
    ok = np.isfinite(v)
    r = np.round(v[ok].astype(np.float64), 5)
    u, inv = np.unique(r, return_inverse=True)
    lad = vj(np.arange(jmax), lam)
    k = np.argmin(np.abs(u[:, None] - lad[None, :]), axis=1)
    hit = np.abs(u - lad[k]) <= _tol(u)
    ju = np.where(hit, k, -1).astype(np.int32)
    out[ok] = ju[inv]
    return out


def step_lag_hist(j: np.ndarray, max_lag: int = MAX_LAG) -> np.ndarray:
    """h[L] = number of up steps (j -> j+1, both on the ladder) at base u with a down step
    (j -> j-1, both on the ladder) at base u + L. A step 'at base i' means j[i] != j[i-1]."""
    a, b = j[:-1], j[1:]
    on = (a >= 0) & (b >= 0)
    up = np.flatnonzero(on & (b == a + 1)) + 1
    dn = np.flatnonzero(on & (b == a - 1)) + 1
    mask = np.zeros(len(j) + max_lag + 1, bool)
    mask[dn] = True
    h = np.zeros(max_lag + 1, np.int64)
    for L in range(1, max_lag + 1):
        h[L] = int(mask[up + L].sum())
    return h


def estimate_d(h: np.ndarray, min_lag: int = MIN_LAG):
    """(d, peak / median of the other lags in [min_lag, max])."""
    seg = h[min_lag:].astype(np.float64)
    k = int(np.argmax(seg))
    d = k + min_lag
    rest = np.delete(seg, k)
    med = float(np.median(rest)) if len(rest) else 0.0
    return d, float(seg[k] / med) if med > 0 else float("inf")


def analyze_values(chrom_values: dict, max_lag: int = MAX_LAG) -> dict:
    """chrom_values: chrom -> per-base float array (NaN where no data)."""
    us, cs = [], []
    for v in chrom_values.values():
        u, c = atoms(v)
        us.append(u)
        cs.append(c)
    u = np.concatenate(us)
    c = np.concatenate(cs)
    uu, inv = np.unique(u, return_inverse=True)
    cc = np.bincount(inv, weights=c)
    lam, share, nr = fit_lambda(uu, cc)
    h = np.zeros(max_lag + 1, np.int64)
    for v in chrom_values.values():
        h += step_lag_hist(rung_index(v, lam), max_lag)
    d, sharp = estimate_d(h)
    return {"lambda_bg": lam, "ladder_share": share, "n_rungs": nr, "d_step": d,
            "d_peak_ratio": sharp, "n_pairs_at_d": int(h[d]), "N_step": lam * G / d,
            "lag_hist": h.tolist()}


def read_bigwig(path: str, chroms) -> dict:
    import pyBigWig
    bw = pyBigWig.open(path)
    sizes = bw.chroms()
    out = {}
    for ch in chroms:
        if ch in sizes:
            out[ch] = np.asarray(bw.values(ch, 0, sizes[ch], numpy=True), np.float32)
    bw.close()
    return out


def cmd_run(a):
    rows = [l.rstrip("\n").split("\t") for l in open(a.list) if l.strip() and not l.startswith("#")]
    s, track, path, dk, nk = rows[a.task_id]
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    dest = out / f"{s}__{track}.json"
    if dest.exists():
        print("exists", dest)
        return 0
    res = analyze_values(read_bigwig(path, a.chroms.split(",")))
    res.update(set=s, track=track, path=path, chroms=a.chroms,
               d_known=None if dk == "-" else float(dk), N_known=None if nk == "-" else float(nk))
    dest.write_text(json.dumps(res))
    print(json.dumps({k: v for k, v in res.items() if k != "lag_hist"}))
    return 0


COLS = ("set", "track", "lambda_bg", "ladder_share", "n_rungs", "d_step", "d_peak_ratio",
        "n_pairs_at_d", "N_step", "d_known", "N_known", "N_with_d_known")


def cmd_collect(a):
    rows = []
    for f in sorted(Path(a.dir).glob("*.json")):
        r = json.loads(f.read_text())
        r["N_with_d_known"] = r["lambda_bg"] * G / r["d_known"] if r.get("d_known") else None
        rows.append(r)
    with open(a.out, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(COLS)
        for r in rows:
            w.writerow(["" if r.get(k) is None else (f"{r[k]:.6g}" if isinstance(r[k], float) else r[k])
                        for k in COLS])
    print(f"{len(rows)} rows -> {a.out}")
    return 0


# Fair protocol (cruxvault/results/t406/fair/FAIR.md, tools/t406/fair_protocol.py): depth 50 M, d per class.
FAIR_N = 50e6
FAIR_D = {"broad": 178.0, "narrow": 150.0, "dnase": 150.0, "atac": 150.0}
CLASS = {"H3K27me3": "broad", "H3K36me3": "broad", "H3K4me1": "broad", "H3K9me3": "broad",
         "H3K4me3": "narrow", "H3K27ac": "narrow", "DNase-seq": "dnase", "ATAC-seq": "atac"}
# Caps in tags (tagAlign lines) as read off the truth and the 2019 pipeline code: chip-seq-pipeline2 <= v1.3.6
# and atac-seq-pipeline v1.4-v1.5 keep `subsample` read PAIRS for paired-end data (shuf -n subsample on
# joined pair lines), so a 30 M / 50 M setting gives 60 M / 100 M tags.
CAP = {"broad": 60e6, "narrow": 60e6, "dnase": 100e6, "atac": 100e6}
GOOD_STEP = 10.0          # d_step is trusted when its lag peak is >= 10x the median lag
TCOLS = ("target", "assay", "class", "experiment", "lab", "run_type", "read_length",
         "treatment_files", "treatment_reads_reported", "treatment_fragments_reported",
         "control_experiment", "control_reads_reported", "d_xcor_encode", "lambda_bg_truth",
         "lambda_bg_truth_pi", "d_step_truth", "d_step_peak_ratio", "d_fair", "N_truth_step_d", "N_truth_xcor_d",
         "N_truth_pi", "cap_tags", "effective_depth_used", "control_depth_used", "N_se_truth_step_d",
         "lambda_fair", "lambda_ratio_truth_over_fair", "depth_ratio_truth_over_fair", "source", "confidence")


def _f(x):
    try:
        v = float(x)
        return v if math.isfinite(v) else None
    except (TypeError, ValueError):
        return None


def cmd_table(a):
    fits = {(r["set"], r["track"]): r for r in csv.DictReader(open(a.fits), delimiter="\t")}
    meta = {r["track"]: r for r in csv.DictReader(open(a.meta), delimiter="\t")}
    pi = {r["track"]: r for r in csv.DictReader(open(a.pi), delimiter="\t")}
    rows = []
    for t in sorted(meta):
        m, p, f = meta[t], pi.get(t, {}), fits.get(("moesm2", t), {})
        se = fits.get(("se_zenodo", t), {})
        cls = CLASS[m["assay_name"]]
        lam, d_step = _f(f.get("lambda_bg")), _f(f.get("d_step"))
        dx = [float(x) for x in (m.get("chip_frag_len_xcor") or "").split(",") if x.strip()]
        d_x = sum(dx) / len(dx) if dx else (150.0 if cls in ("dnase", "atac") else None)
        n_step = lam * G / d_step if lam and d_step else None
        n_x = lam * G / d_x if lam and d_x else None
        n_pi = _f(p.get("N_lad_dxcor"))
        cap = CAP[cls]
        lam_fair = FAIR_D[cls] * FAIR_N / G
        good = ((_f(f.get("d_peak_ratio")) or 0) >= GOOD_STEP        # _f maps inf (no background) to None
                and (_f(f.get("n_pairs_at_d")) or 0) >= 50 and (_f(f.get("ladder_share")) or 0) >= 0.5)
        n_eff = n_step if good else n_pi
        near = n_eff is not None and abs(math.log2(n_eff / cap)) < 0.1
        conf = "high" if good and near else ("medium" if near else "low")
        reps = (m.get("chip_filt_reps") or "").replace(";", "|")
        tr = _f(m.get("chip_filt_reads"))
        rows.append({
            "target": t, "assay": m["assay_name"], "class": cls, "experiment": m["chip_accession"],
            "lab": m["chip_lab"], "run_type": m["chip_fastq_run_type"], "read_length": m["chip_fastq_read_length"],
            "treatment_files": reps, "treatment_reads_reported": m["chip_filt_reads"],
            "treatment_fragments_reported": m["chip_filt_fragments"],
            "control_experiment": m.get("ctl_accessions") or "none",
            "control_reads_reported": m.get("ctl_filt_reads") or "",
            "d_xcor_encode": "" if d_x is None else f"{d_x:.1f}",
            "lambda_bg_truth": "" if lam is None else f"{lam:.5f}",
            "lambda_bg_truth_pi": p.get("lambda_bg", ""),
            "d_step_truth": "" if d_step is None else int(d_step),
            "d_step_peak_ratio": f.get("d_peak_ratio", ""),
            "d_fair": f"{FAIR_D[cls]:.0f}",
            "N_truth_step_d": "" if n_step is None else f"{n_step:.4g}",
            "N_truth_xcor_d": "" if n_x is None else f"{n_x:.4g}",
            "N_truth_pi": p.get("N_lad_dxcor", ""),
            "cap_tags": f"{cap:.0f}",
            "effective_depth_used": "" if n_eff is None else f"{n_eff:.4g}",
            "control_depth_used": ("none (no control)" if cls in ("dnase", "atac") else
                                   "not identifiable; lambda_bg scaled to the treatment's capped depth"),
            "N_se_truth_step_d": se.get("N_step", ""),
            "lambda_fair": f"{lam_fair:.4f}",
            "lambda_ratio_truth_over_fair": "" if lam is None else f"{lam / lam_fair:.3f}",
            "depth_ratio_truth_over_fair": "" if n_eff is None else f"{n_eff / FAIR_N:.3f}",
            "source": ("inferred from the truth: lambda_bg (ladder) and d (step-lag); " if good else
                       "inferred from the truth: lambda_bg (ladder) with ENCODE xcor d (step-lag d unreliable); ")
                      + "cap convention from 2019 pipeline code; paper/wiki state max 50 M reads",
            "confidence": conf})
    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, TCOLS, delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    print(f"{len(rows)} rows -> {a.out}")
    return 0


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = p.add_subparsers(dest="cmd", required=True)
    r = sp.add_parser("run")
    r.add_argument("--list", required=True)
    r.add_argument("--task-id", type=int, required=True)
    r.add_argument("--out", required=True)
    r.add_argument("--chroms", default="chr20,chr21,chr22")
    c = sp.add_parser("collect")
    c.add_argument("--dir", required=True)
    c.add_argument("--out", required=True)
    t = sp.add_parser("table")
    t.add_argument("--fits", required=True)
    t.add_argument("--meta", required=True)
    t.add_argument("--pi", required=True)
    t.add_argument("--out", required=True)
    a = p.parse_args(argv)
    return {"run": cmd_run, "collect": cmd_collect, "table": cmd_table}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
