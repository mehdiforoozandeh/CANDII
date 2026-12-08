"""t409 first-pass scoring on a chromosome subset (PI, 2026-12-08: chr1, chr8, chr21).

    python -m tools.t409.score3 score --pred DIR --cache DIR --tracks T [T ...] --out per_target.tsv
        [--chroms chr1 chr8 chr21]
        -> track, gwcorr_sub: Pearson r of the predicted signal (`expectation`, the headline mode)
           against the truth over the subset, with the board's own rules (tools/t406/common.py
           scorer_bins: blacklisted bins deleted, cut to a common length, float64).
           DIR is a predict.py --out run with --chroms: its parts/<track>/<chrom>.npz.
           The cache is a score cache's board directory (<entry>/score_cache/validation), whose
           truth/<track>/<chrom>.npy is blacklist-deleted already.
    python -m tools.t409.score3 score-fair --pred O --cov cov.tsv --tracks T [T ...] --out per_target.tsv
        [--chroms chr1 chr8 chr21]  (scorer env; the frozen t399 scorer)
        -> the same column for a tools/t406/fair_protocol.py predict run (O/counts, O/control) and
           its `fair_protocol cov` table: the counts are converted exactly as the validation board
           converts them (score_ext's covariates and plug-in extended counting, the predicted
           control, conversion.convert / on_grid), then scored as above. Truth from --cache.
    python -m tools.t409.score3 compare --arm A.tsv --control C.tsv [--subset S.tsv] --out D.tsv
        -> one row per target set (all; histone; and the --subset tracks): n, medians, the median
           of the paired difference arm - control and its 95% paired-bootstrap interval
           (common.paired_bootstrap, 10,000 resamples, seed 0).
"""
from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

import numpy as np

_ROOT = Path(__file__).resolve().parents[2]
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))

from tools.t406 import common as CM  # noqa: E402

CHROMS3 = ["chr1", "chr8", "chr21"]
HISTONE_PREFIXES = ("H2", "H3", "H4")


def read_tsv(path) -> list[dict]:
    with open(path, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write_tsv(path, cols, rows) -> None:
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8") as f:
        f.write("\t".join(cols) + "\n")
        for r in rows:
            f.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")


def load_parts(pred: Path, track: str, chroms) -> dict:
    out = {}
    for c in chroms:
        p = pred / "parts" / track / f"{c}.npz"
        if not p.is_file():
            raise SystemExit(f"{p}: missing (predict.py --chroms must include {c})")
        with np.load(p) as z:
            out[c] = np.asarray(z["expectation"], np.float32)
    return out


def gwcorr_sub(pred_sig: dict, truth: dict, chroms, bl=None) -> float:
    x, y = CM.scorer_bins(pred_sig, truth, bl, chroms)
    return CM.pearson(x, y)


def cmd_score(a) -> int:
    rows = []
    for t in a.tracks:
        truth = {c: np.load(Path(a.cache) / "truth" / t / f"{c}.npy") for c in a.chroms}
        r = gwcorr_sub(load_parts(Path(a.pred), t, a.chroms), truth, a.chroms)
        rows.append({"track": t, "gwcorr_sub": f"{r:.6f}"})
        print(f"{t}\t{r:.4f}", flush=True)
    write_tsv(a.out, ("track", "gwcorr_sub"), rows)
    return 0


def cmd_score_fair(a) -> int:
    from tools.t406 import conversion as CV
    SE, sfc = CV.frozen()
    LP, _ = CM._frozen()
    sizes = LP.chrom_sizes(SE.SIZES)
    bl = CM.blacklist()
    rows = []
    for t in a.tracks:
        cov_row = SE.read_cov(a.cov, t)
        route = cov_row["route"]
        label = SE._control(cov_row["control"], "chr21")[1] if route == "chip" else None
        if route == "chip" and label != "predicted_control":
            raise SystemExit(f"{t}: control {cov_row['control']} is {label}, not the predicted "
                             f"control; not the fair protocol")
        cov = CV.covariates(cov_row, label)
        mu = CM.load_counts(str(Path(a.pred) / "counts" / f"{t}.h5"), "mu", a.chroms)
        sig = {}
        for c in a.chroms:
            ctl = SE._control(cov_row["control"], c)[0] if route == "chip" else None
            sig[c] = CV.on_grid(CV.convert(mu[c] + CV.EPS, ctl, cov, route, sfc, SE.ROUTE_CLASS),
                                -(-int(sizes[c]) // 25))
        truth = {c: np.load(Path(a.cache) / "truth" / t / f"{c}.npy") for c in a.chroms}
        r = gwcorr_sub(sig, truth, a.chroms, bl)
        rows.append({"track": t, "gwcorr_sub": f"{r:.6f}"})
        print(f"{t}\t{r:.4f}", flush=True)
    write_tsv(a.out, ("track", "gwcorr_sub"), rows)
    return 0


def compare_rows(arm: dict, ctl: dict, assay: dict, subset: list | None) -> list[dict]:
    common = sorted(set(arm) & set(ctl))
    if set(arm) != set(ctl):
        raise SystemExit(f"compare: tracks differ {sorted(set(arm) ^ set(ctl))}")
    sets = {"all": common,
            "histone": [t for t in common if assay.get(t, "").startswith(HISTONE_PREFIXES)]}
    if subset:
        sets["subset"] = [t for t in common if t in set(subset)]
    out = []
    for name, ts in sets.items():
        if not ts:
            continue
        d = np.array([arm[t] - ctl[t] for t in ts])
        med, lo, hi = CM.paired_bootstrap(d)
        out.append({"set": name, "n": len(ts),
                    "median_arm": f"{np.median([arm[t] for t in ts]):.4f}",
                    "median_control": f"{np.median([ctl[t] for t in ts]):.4f}",
                    "median_delta": f"{med:.4f}", "lo95": f"{lo:.4f}", "hi95": f"{hi:.4f}",
                    "n_up": int((d > 0).sum())})
    return out


def cmd_compare(a) -> int:
    arm = {r["track"]: float(r["gwcorr_sub"]) for r in read_tsv(a.arm)}
    ctl = {r["track"]: float(r["gwcorr_sub"]) for r in read_tsv(a.control)}
    assay = {r["track"]: r.get("assay_name", r.get("assay", "")) for r in read_tsv(a.index)} \
        if a.index else {}
    subset = [r["track"] for r in read_tsv(a.subset)] if a.subset else None
    rows = compare_rows(arm, ctl, assay, subset)
    write_tsv(a.out, ("set", "n", "median_arm", "median_control", "median_delta", "lo95", "hi95",
                      "n_up"), rows)
    for r in rows:
        print("\t".join(str(v) for v in r.values()))
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sp = ap.add_subparsers(dest="cmd", required=True)
    p = sp.add_parser("score")
    p.add_argument("--pred", required=True)
    p.add_argument("--cache", required=True)
    p.add_argument("--tracks", nargs="+", required=True)
    p.add_argument("--chroms", nargs="+", default=CHROMS3)
    p.add_argument("--out", required=True)
    p.set_defaults(fn=cmd_score)
    p = sp.add_parser("score-fair")
    p.add_argument("--pred", required=True)
    p.add_argument("--cov", required=True)
    p.add_argument("--cache", required=True)
    p.add_argument("--tracks", nargs="+", required=True)
    p.add_argument("--chroms", nargs="+", default=CHROMS3)
    p.add_argument("--out", required=True)
    p.set_defaults(fn=cmd_score_fair)
    p = sp.add_parser("compare")
    p.add_argument("--arm", required=True)
    p.add_argument("--control", required=True)
    p.add_argument("--index", help="tracks.tsv (assay_name per track) for the histone set")
    p.add_argument("--subset", help="a TSV with a `track` column")
    p.add_argument("--out", required=True)
    p.set_defaults(fn=cmd_compare)
    a = ap.parse_args(argv)
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
