"""t406 B1: the input clamp diagnostic (plan, amendment "PE fold round", arm B and its clamp gate).

The pearson count transform clips its input at z = +-30 (`minicandi.components.PEARSON_CLIP`). A
bin whose input z reaches 30 loses its height above the clip. This tool measures, on the 43 sparse
validation targets under the EIC-fair prediction of t401 seed 0, how many of the truth's top-1 %
bins are clipped in at least one kept input (control excluded), and whether the fair prediction is
lower, relative to the truth, in the clipped top-1 % bins than in the unclipped ones.

z is recomputed by `minicandi.components.CountTransform("pearson")` with the checkpoint's `lam` and
`r` buffers and the input's own size factor (log2_depth from `CovariateEncoder.meta`, as the
dataset feeds it under `input_depth = native`); this file does not copy the formula. A bin is
clipped when the transform's output is at or above PEARSON_CLIP, i.e. z >= 30.

Bins: the bins gwcorr sees (`common.scorer_bins`: blacklist deleted, cut to the truth's length,
23 chromosomes). Top-1 %: `anatomy.top_idx(truth, frac=0.01)`.

Per target (`target`, one array task, sorted by track as `fair_protocol.split_targets`):
  share_clipped_all      share of all bins clipped in >= 1 kept input
  share_clipped_top1     share of the truth's top-1 % bins clipped
  ratio_top1_clipped     mean fair prediction / mean truth over the clipped top-1 % bins
  ratio_top1_unclipped   the same over the unclipped top-1 % bins
  n_top1_clipped         number of clipped top-1 % bins
and per kept input the same share and ratio with that input's own mask (json only).

Gate (pinned before the measurement): G1 = median share_clipped_top1 over the 43 targets >= 0.10;
G2 = the 95 % paired-bootstrap interval of the median of delta = ratio_top1_clipped -
ratio_top1_unclipped lies below 0 (targets with no clipped top-1 % bin carry no delta);
gate_retrain = yes when both hold.

    python tools/t406/clamp_diag.py target --task-id 0 --evalset E --tables T --ckpt CK \
        --fair-raw ROOT --truth-cache CACHE --out DIR [--chroms chr21]
    python tools/t406/clamp_diag.py summarize --rows DIR/rows --out cruxvault/results/t406/clamp
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
for _p in (ROOT, ROOT / "tools"):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

from tools.t406 import common as C  # noqa: E402
from tools.t406.anatomy import top_idx  # noqa: E402

TOP_FRAC = 0.01
G1_SHARE = 0.10
MIN_GROUP_CI = 5                      # reading rule item 3: fewer targets -> median and n only
PER_TARGET_COLS = ("track", "cell", "assay", "assay_class", "n_inputs", "share_clipped_all",
                   "share_clipped_top1", "ratio_top1_clipped", "ratio_top1_unclipped",
                   "n_top1_clipped")
SUMMARY_COLS = ("key", "median", "lo", "hi", "n")
CONTROL = "chipseq-control"


# ---------------------------------------------------------------------------- z and masks
def pearson_stats(state_dict) -> tuple[np.ndarray, np.ndarray]:
    """(lam, r) float64 [A] of the checkpoint's CountTransform; every copy must agree."""
    lams = [v for k, v in state_dict.items() if k.endswith(".lam") or k == "lam"]
    rs = [state_dict[k[: -len("lam")] + "r"] for k, v in state_dict.items()
          if k.endswith(".lam") or k == "lam"]
    if not lams:
        raise KeyError("no CountTransform lam buffer in the checkpoint")
    for a, b in zip(lams[1:], rs[1:]):
        if not (np.array_equal(a.numpy(), lams[0].numpy()) and np.array_equal(b.numpy(), rs[0].numpy())):
            raise ValueError("CountTransform copies disagree on lam or r")
    return lams[0].double().numpy(), rs[0].double().numpy()


def log2_depth(row: dict) -> float:
    """The input's log2_depth as the dataset feeds it (CovariateEncoder.meta, depth_scale 1)."""
    from minicandi.covariates import CovariateEncoder
    return float(CovariateEncoder({}).meta(row)[0])


def clip_mask(counts: np.ndarray, l2d: float, lam: float, r: float) -> np.ndarray:
    """bool [L]: the pearson transform's output is at or above PEARSON_CLIP (z >= 30)."""
    import torch
    from minicandi.components import PEARSON_CLIP, CountTransform
    ct = CountTransform("pearson", n_tracks=1)
    ct.set_pearson_stats(torch.tensor([lam]), torch.tensor([r]))
    with torch.no_grad():
        z = ct(torch.from_numpy(np.asarray(counts, np.int64))[None, :, None],
               torch.tensor([[l2d]], dtype=torch.float32))[0, :, 0]
    return (z >= PEARSON_CLIP).numpy()


def fit_len(m: np.ndarray, n: int) -> np.ndarray:
    """Cut or zero-pad a per-chromosome mask to the prediction grid; more than 1 bin apart raises."""
    if abs(m.shape[0] - n) > 1:
        raise ValueError(f"input grid {m.shape[0]} vs prediction grid {n}: different grids")
    return m[:n] if m.shape[0] >= n else np.r_[m, np.zeros(n - m.shape[0], bool)]


# ---------------------------------------------------------------------------- measures
def _ratio(p, t, sel) -> float:
    if not sel.any():
        return float("nan")
    den = t[sel].mean()
    return float(p[sel].mean() / den) if den > 0 else float("nan")


def target_measures(pred, truth, masks: dict) -> tuple[dict, dict]:
    """`pred`, `truth` float [N] and `masks` {input id: bool [N]} on the same bins. Returns the
    per-target measures and {input id: {share_clipped_all, share_clipped_top1, n_top1_clipped,
    ratio_top1_clipped}}."""
    n = truth.shape[0]
    top = np.zeros(n, bool)
    top[top_idx(np.asarray(truth, np.float64), frac=TOP_FRAC)] = True
    anyc = np.zeros(n, bool)
    for m in masks.values():
        anyc |= m
    row = {"share_clipped_all": float(anyc.mean()),
           "share_clipped_top1": float(anyc[top].mean()),
           "ratio_top1_clipped": _ratio(pred, truth, top & anyc),
           "ratio_top1_unclipped": _ratio(pred, truth, top & ~anyc),
           "n_top1_clipped": int((top & anyc).sum()),
           "n_top1": int(top.sum()),
           "top1_ratio": _ratio(pred, truth, top),
           "gwcorr": C.pearson(pred, truth)}
    per_input = {k: {"share_clipped_all": float(m.mean()),
                     "share_clipped_top1": float(m[top].mean()),
                     "n_top1_clipped": int((top & m).sum()),
                     "ratio_top1_clipped": _ratio(pred, truth, top & m)}
                 for k, m in masks.items()}
    return row, per_input


def delta(row: dict) -> float:
    a, b = row["ratio_top1_clipped"], row["ratio_top1_unclipped"]
    return float("nan") if (a is None or b is None or math.isnan(a) or math.isnan(b)) else a - b


def _group_row(key, vals) -> dict:
    v = np.asarray([x for x in vals if not math.isnan(x)], np.float64)
    if v.size == 0:
        return {"key": key, "median": float("nan"), "lo": None, "hi": None, "n": 0}
    if v.size < MIN_GROUP_CI:
        return {"key": key, "median": float(np.median(v)), "lo": None, "hi": None, "n": int(v.size)}
    med, lo, hi = C.paired_bootstrap(v)
    return {"key": key, "median": med, "lo": lo, "hi": hi, "n": int(v.size)}


def summarize(rows: list[dict]) -> list[dict]:
    """Summary rows from the per-target records (each with an `inputs` list)."""
    shares = [r["share_clipped_top1"] for r in rows]
    d_all = [delta(r) for r in rows]
    med_share = float(np.median(shares))
    g = _group_row("delta_ratio", d_all)
    g1 = med_share >= G1_SHARE
    g2 = g["hi"] is not None and g["hi"] < 0
    out = [{"key": "n_targets", "median": len(rows)},
           {"key": "median_share_top1", "median": med_share, "n": len(rows)},
           {"key": "median_share_all", "median": float(np.median([r["share_clipped_all"] for r in rows])),
            "n": len(rows)},
           g,
           {"key": "G1", "median": "pass" if g1 else "fail"},
           {"key": "G2", "median": "pass" if g2 else "fail"},
           {"key": "gate_retrain", "median": "yes" if (g1 and g2) else "no"}]
    for kind, field in (("assay_class", "assay_class"), ("cell", "cell")):
        groups: dict[str, list] = {}
        for r in rows:
            groups.setdefault(r[field], []).append(delta(r))
        for name in sorted(groups):
            out.append(_group_row(f"delta_ratio:{kind}:{name}", groups[name]))
    # per input assay: delta of that input's own clipped top-1 % bins vs the target's unclipped
    by_in: dict[str, list] = {}
    for r in rows:
        for i in r["inputs"]:
            if i["n_top1_clipped"] > 0:
                b = r["ratio_top1_unclipped"]
                a = i["ratio_top1_clipped"]
                by_in.setdefault(i["assay"], []).append(
                    float("nan") if (b is None or math.isnan(b) or math.isnan(a)) else a - b)
    for name in sorted(by_in):
        out.append(_group_row(f"delta_ratio:input_assay:{name}", by_in[name]))
    return out


# ---------------------------------------------------------------------------- io helpers
def _fmt(v) -> str:
    if v is None:
        return ""
    if isinstance(v, (bool, np.bool_)):
        return str(int(v))
    if isinstance(v, (int, np.integer)):
        return str(int(v))
    if isinstance(v, (float, np.floating)):
        return "nan" if math.isnan(v) else f"{float(v):.6g}"
    return str(v)


def write_tsv(path, cols, rows):
    tmp = Path(str(path) + ".tmp")
    with open(tmp, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(_fmt(r.get(c)) for c in cols) + "\n")
    tmp.replace(path)


def read_tsv(path) -> list[dict]:
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def targets(evalset: dict, rows_by_id: dict) -> list[tuple[dict, list[dict]]]:
    """[(target row, kept input rows)] of the val leave-one-assay-out targets, sorted by track
    (the order of fair_protocol.split_targets, so task i reads fair task i's track)."""
    out = []
    for t in evalset["imputation_targets"]:
        if t["split"] != "val" or t.get("regime", "leave_one_assay_out") != "leave_one_assay_out":
            continue
        out.append((rows_by_id[t["target"]], [rows_by_id[m] for m in t["inputs"]]))
    return sorted(out, key=lambda x: (x[0].get("eic_track") or "").strip() or x[0]["measurement_id"])


# ---------------------------------------------------------------------------- commands
def cmd_target(a):
    import torch
    t0 = time.time()
    # minicandi (and the real `candi` it pulls in) must load before the frozen scorer's
    # ladder_probe, which stubs `candi` (seen on Fir: candi.store.genome not found otherwise)
    import minicandi.components  # noqa: F401
    import minicandi.covariates  # noqa: F401
    ev = json.loads(Path(a.evalset).read_text())
    rows = {r["measurement_id"]: r for r in read_tsv(Path(a.tables) / "measurements.tsv")}
    tgt, ins = targets(ev, rows)[a.task_id]
    track = tgt["eic_track"].strip()
    ck = torch.load(a.ckpt, map_location="cpu", weights_only=False)
    sd = ck.get("model", ck.get("state_dict", ck)) if isinstance(ck, dict) else ck
    lam, r = pearson_stats(sd)
    from minicandi import contract as K
    chroms = a.chroms.split(",") if a.chroms else C.CHROMS23
    kept = [i for i in ins if i["assay"] != CONTROL]
    pred = C.load_signal(Path(a.fair_raw) / track / f"{track}.npy", chroms)
    truth = C.load_truth(a.truth_cache, track)
    meta = []
    for i in kept:
        k = K.TRACK_INDEX[i["assay"]]
        meta.append({"measurement_id": i["measurement_id"], "assay": i["assay"],
                     "log2_depth": log2_depth(i), "lam": float(lam[k]), "r": float(r[k]),
                     "path": i["counts_path"]})
    ps, ts, ms = [], [], {m["measurement_id"]: [] for m in meta}
    import h5py
    t1 = time.time()
    for c in chroms:
        n = pred[c].shape[0]
        x, y = C.scorer_bins({c: pred[c]}, {c: truth[c]}, chroms=[c])
        ps.append(x)
        ts.append(y)
        for m in meta:
            p = m["path"][3:] if m["path"].startswith("h5:") else m["path"]
            with h5py.File(p, "r") as f:
                cnt = f[c][:]
            mk = fit_len(clip_mask(cnt, m["log2_depth"], m["lam"], m["r"]), n)
            xm, _ = C.scorer_bins({c: mk.astype(np.float64)}, {c: truth[c]}, chroms=[c])
            ms[m["measurement_id"]].append(xm[: x.shape[0]] > 0.5)
    p, t = np.concatenate(ps), np.concatenate(ts)
    masks = {k: np.concatenate(v) for k, v in ms.items()}
    row, per_input = target_measures(p, t, masks)
    rec = {"track": track, "cell": tgt["cell"], "assay": tgt["assay"],
           "assay_class": tgt["assay_class"], "measurement_id": tgt["measurement_id"],
           "n_inputs": len(kept), "n_bins": int(t.shape[0]), "chroms": ",".join(chroms),
           **row,
           "inputs": [{**{k: v for k, v in m.items() if k != "path"}, **per_input[m["measurement_id"]]}
                      for m in meta],
           "setup_seconds": round(t1 - t0, 1), "loop_seconds": round(time.time() - t1, 1),
           "seconds": round(time.time() - t0, 1)}
    out = Path(a.out) / "rows"
    out.mkdir(parents=True, exist_ok=True)
    (out / f"{track}.json").write_text(json.dumps(rec, indent=1))
    print(f"{track}: {len(kept)} inputs, {rec['n_bins']} bins on {len(chroms)} chroms, "
          f"share_top1 {row['share_clipped_top1']:.4f}, clipped {row['n_top1_clipped']}, "
          f"gwcorr {row['gwcorr']:.4f} in {rec['seconds']} s", flush=True)
    return 0


def _md(rows: list[dict], summ: list[dict]) -> str:
    s = {r["key"]: r for r in summ}
    d = s["delta_ratio"]
    def ci(r):
        return (f"{_fmt(r['median'])} [{_fmt(r['lo'])}, {_fmt(r['hi'])}], n {r['n']}"
                if r.get("lo") is not None else f"{_fmt(r['median'])}, n {r['n']} (no interval)")
    by_share = sorted(rows, key=lambda r: -r["share_clipped_top1"])
    cells: dict[str, list] = {}
    inputs: dict[str, list] = {}
    for r in rows:
        cells.setdefault(r["cell"], []).append(r["share_clipped_top1"])
        for i in r["inputs"]:
            inputs.setdefault(i["assay"], []).append(i["share_clipped_top1"])
    cell_rank = sorted(cells, key=lambda c: -float(np.median(cells[c])))
    in_rank = sorted(inputs, key=lambda c: -float(np.median(inputs[c])))
    L = ["# t406 B1: input clamp diagnostic", "",
         "Rebuild: `bash runall.sh`. Tool: `tools/t406/clamp_diag.py`. Job body: "
         "`slurm/t406/submit_clamp.sh`. Unit: the 43 sparse validation targets, t401 seed 0, "
         "EIC-fair prediction (`val_t401_seed0_sparse_fair`), kept inputs with the control "
         "excluded (`n_inputs` counts those). A bin is clipped when z >= 30 in at least one kept "
         "input. The only noise estimate is the bootstrap over targets (10,000 resamples, seed 0); "
         "there is one seed.", "",
         "## Gate", "",
         "| row | value |", "|---|---|",
         f"| median share of top-1 % bins clipped (G1 needs >= 0.10) | {_fmt(s['median_share_top1']['median'])} |",
         f"| median share of all bins clipped | {_fmt(s['median_share_all']['median'])} |",
         f"| delta_ratio = ratio clipped - ratio unclipped (G2 needs hi < 0) | {ci(d)} |",
         f"| G1 | {s['G1']['median']} |", f"| G2 | {s['G2']['median']} |",
         f"| gate_retrain | {s['gate_retrain']['median']} |", "",
         "## Where clipping concentrates", "",
         "Input assays, median share of the target's top-1 % bins that this input clips "
         "(n = (target, input) pairs):", "",
         "| input assay | median share top-1 % | max | n |", "|---|---|---|---|"]
    for k in in_rank:
        v = np.asarray(inputs[k])
        L.append(f"| {k} | {_fmt(float(np.median(v)))} | {_fmt(float(v.max()))} | {v.size} |")
    L += ["", "Cells, median share_clipped_top1 over the cell's targets:", "",
          "| cell | median share top-1 % | n targets |", "|---|---|---|"]
    for c in cell_rank:
        L.append(f"| {c} | {_fmt(float(np.median(cells[c])))} | {len(cells[c])} |")
    L += ["", "## Effects by group (delta_ratio, median [95 % interval], n)", "",
          "| group | effect |", "|---|---|"]
    for r in summ:
        if r["key"].startswith("delta_ratio:"):
            L.append(f"| {r['key'][len('delta_ratio:'):]} | {ci(r)} |")
    L += ["", "## Top 5 targets by share of clipped top-1 % bins", "",
          "| track | assay | share top-1 % | ratio clipped | ratio unclipped |", "|---|---|---|---|---|"]
    for r in by_share[:5]:
        L.append(f"| {r['track']} | {r['assay']} | {_fmt(r['share_clipped_top1'])} | "
                 f"{_fmt(r['ratio_top1_clipped'])} | {_fmt(r['ratio_top1_unclipped'])} |")
    n_any = sum(1 for r in rows if r["n_top1_clipped"] > 0)
    verdict = s["gate_retrain"]["median"]
    L += ["", "## What this tells us", "",
          f"{n_any} of {len(rows)} targets have at least one clipped top-1 % bin, and the median "
          f"target has {_fmt(s['median_share_top1']['median'])} of its top-1 % bins clipped.",
          f"Clipping concentrates in the input assays {', '.join(in_rank[:3])} and the cells "
          f"{', '.join(cell_rank[:3])}.",
          f"In clipped top-1 % bins the prediction-to-truth ratio differs from the unclipped ones "
          f"by {ci(d)}; the interval reads "
          f"{'harm' if d.get('hi') is not None and d['hi'] < 0 else 'gain' if d.get('lo') is not None and d['lo'] > 0 else 'flat'}.",
          f"The gate reads gate_retrain = {verdict}, so the log1p input-channel retrain (B2) "
          f"{'opens' if verdict == 'yes' else 'stays closed'}.",
          "The next lead: " + ("B2, on the input assays named above."
                               if verdict == "yes" else
                               "the low peak height on blind is not explained by the input clamp; "
                               "look at the output side (conversion, the PE fold)."), ""]
    return "\n".join(L)


def cmd_summarize(a):
    rows = [json.loads(p.read_text()) for p in sorted(Path(a.rows).glob("*.json"))]
    if a.expected and len(rows) != a.expected:
        print(f"{len(rows)} rows, expected {a.expected}", file=sys.stderr)
        return 1
    out = Path(a.out)
    write_tsv(out / "clamp_per_target.tsv", PER_TARGET_COLS, rows)
    summ = summarize(rows)
    write_tsv(out / "clamp_summary.tsv", SUMMARY_COLS, summ)
    (out / "CLAMP.md").write_text(_md(rows, summ))
    print(f"gate_retrain {summ[6]['median']} (G1 {summ[4]['median']}, G2 {summ[5]['median']})")
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    t = sub.add_parser("target")
    t.add_argument("--task-id", type=int, required=True)
    t.add_argument("--evalset", required=True)
    t.add_argument("--tables", required=True)
    t.add_argument("--ckpt", required=True)
    t.add_argument("--fair-raw", required=True, help="<entry>/raw: <track>/<track>.npy")
    t.add_argument("--truth-cache", required=True)
    t.add_argument("--chroms", default="")
    t.add_argument("--out", required=True)
    s = sub.add_parser("summarize")
    s.add_argument("--rows", required=True)
    s.add_argument("--out", required=True)
    s.add_argument("--expected", type=int, default=0)
    a = ap.parse_args(argv)
    return cmd_target(a) if a.cmd == "target" else cmd_summarize(a)


if __name__ == "__main__":
    sys.exit(main())
