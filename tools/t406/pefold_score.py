"""t406 PF2: score raw -log10 p tracks against a truth cache, the effects table of the reading rule,
the proxy verdict of the PE fold, and the self-check on the stored fair sparse tracks (plan
amendment "PE fold round", chunk PF2; rules in cruxvault/results/t406/pefold/PASS_RULES.md).

Measures of one track (`score_row`), on the bins the scorer sees (`common.scorer_bins`: the raw
track's blacklisted bins deleted, cut to the blacklist-deleted truth per chromosome):
  gwcorr      common.pearson
  gwspear, mse, mse1obs, mse1imp
              the frozen eic_score.score_reference (via common._frozen()) on the concatenated bins,
              with no annotation intervals (its interval measures are not read); a numpy fallback
              of the same lines runs only where the frozen scorer is absent (laptop tests)
  top1_ratio  mean prediction / mean truth over the truth's top 1 % bins (anatomy.peak_measures:
              anatomy.top_idx(truth, frac=0.01))
  gwcorr_pavg, mse_pavg
              the same gwcorr and mse of the p-value Average (pavg/<assay>/<chrom>.npy sum / n, or
              with --loo 1 the leave-one-out mean (sum - y_k) / (n - 1)) against the same truth

    python -m tools.t406.pefold_score track --raw R.npy --truth-cache C --track C##M## \
        --truth-kind official|normalized [--chroms chr1,chr11,chr21] [--average pavg/<assay>] \
        [--loo 0|1] [--set S --entry E --assay A --assay-class K] --out row.tsv
    python -m tools.t406.pefold_score convert --scorer <code root> --pred P --cov cov.tsv \
        --track C##M## --out R.npy            (score_ext's count -> -log10 p, plug_in, eps 1e-6)
    python -m tools.t406.pefold_score collect --rows <dir> --members fold_members.tsv --out <dir>
        -> proxy_per_target.tsv, proxy_summary.tsv, proxy_effects.tsv, PROXY.md
    python -m tools.t406.pefold_score effects --candidate T1 --reference T2 --members M --out E.tsv
    python -m tools.t406.pefold_score selfcheck --entry-dir D --truth-cache C --board B \
        --tables T [--scores-dir S] [--pavg-root P] --out selfcheck_sparse.tsv [--rows-out rows.tsv]
"""
from __future__ import annotations

import argparse
import csv
import math
import os
import statistics
import sys
from pathlib import Path

import numpy as np

from tools.t406 import common as C
from tools.t406.anatomy import top_idx

ROW_COLS = ("set", "entry", "track", "assay", "assay_class", "truth_kind", "chroms", "gwcorr",
            "gwspear", "mse", "mse1obs", "mse1imp", "top1_ratio", "gwcorr_pavg", "mse_pavg")
EFFECT_COLS = ("set", "group_kind", "group", "n", "measure", "median_delta", "boot_lo", "boot_hi",
               "reads_as")
EFFECT_MEASURES = ("gwcorr", "gwspear", "mse", "mse1obs", "top1_ratio")
GROUP_KINDS = ("all", "assay", "assay_class", "cell")
MIN_INTERVAL_N = 5               # reading rule (3): a smaller group gets median and n, no interval
S1_MAX = 0.24                    # proxy acceptance S1: midpoint of blind 0.130 and validation 0.344
SUMMARY_COLS = ("key", "value", "boot_lo", "boot_hi", "n", "holds")
SELF_COLS = ("track", "assay", "assay_class", "n_bins", "gwcorr_ours", "gwcorr_scorer_all23",
             "gwcorr_board", "abs_diff_all23", "abs_diff_board")
SELF_TOL = 0.002
EPS = 1e-6


def log(msg):
    print(f"[pefold_score] {msg}", file=sys.stderr, flush=True)


def _g(v) -> str:
    if v is None:
        return ""
    if isinstance(v, float):
        return "" if math.isnan(v) else f"{v:.10g}"
    return str(v)


def read_tsv(path) -> list[dict]:
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_tsv(path, cols, rows):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + f".tmp{os.getpid()}")
    with open(tmp, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(cols)
        for r in rows:
            w.writerow([_g(r.get(c)) for c in cols])
    os.replace(tmp, path)


def _f(v) -> float:
    try:
        return float(v)
    except (TypeError, ValueError):
        return float("nan")


def parse_chroms(s) -> list[str]:
    if s in (None, "", "all23"):
        return list(C.CHROMS23)
    return [c.strip() for c in s.split(",") if c.strip()]


def chroms_label(chroms) -> str:
    return "all23" if list(chroms) == list(C.CHROMS23) else ",".join(chroms)


# ---------------------------------------------------------------------------- loaders
def load_truth(cache, track, chroms) -> dict:
    """{chrom: float32}, blacklist deleted. All 23: common.load_truth; else the per-chromosome
    files of the same cache layout (PF1b TRUTH.md, "Reading the out-of-fold cache")."""
    if list(chroms) == list(C.CHROMS23):
        return C.load_truth(cache, track)
    return {c: np.load(Path(cache) / "truth" / track / f"{c}.npy") for c in chroms}


def pavg_members(avg_dir) -> list[str]:
    return [ln.split("\t")[0] for ln in Path(avg_dir, "members.txt").read_text().splitlines()
            if ln.strip()]


def load_pavg(avg_dir, chroms, track=None, truth=None, loo=False) -> dict:
    """{chrom: float64} p-value Average on the scorer grid: sum / n, or with loo the mean without
    `track` ((sum - y_k) / (n - 1), y_k = its truth). loo needs `track` to be a member."""
    mem = pavg_members(avg_dir)
    n = len(mem)
    if n == 0:
        raise ValueError(f"{avg_dir}: no members")
    out = {}
    if loo:
        if track not in mem:
            raise ValueError(f"--loo 1: {track} is not a member of {avg_dir}")
        if n < 2:
            raise ValueError(f"--loo 1: {avg_dir} has one member")
    elif track is not None and track in mem:
        raise ValueError(f"--loo 0: {track} is a member of {avg_dir}; its own truth is in the Average")
    for c in chroms:
        s = np.load(Path(avg_dir) / f"{c}.npy").astype(np.float64)
        if loo:
            y = np.asarray(truth[c], np.float64)
            if abs(y.shape[0] - s.shape[0]) > 1:
                raise ValueError(f"{c}: pavg {s.shape[0]} vs truth {y.shape[0]} bins")
            L = min(y.shape[0], s.shape[0])
            out[c] = (s[:L] - y[:L]) / (n - 1)
        else:
            out[c] = s / n
    return out


def kept_lengths(raw, truth, bl, chroms) -> list[int]:
    """Per chromosome, the length scorer_bins cuts to: min(raw after blacklist deletion, truth)."""
    out = []
    for c in chroms:
        nx = len(raw[c])
        ids = bl.get(c)
        if ids is not None and len(ids):
            nx -= int(np.count_nonzero(ids < nx))
        out.append(min(nx, len(truth[c])))
    return out


def flat_cut(d, chroms, lengths) -> np.ndarray:
    parts = []
    for c, L in zip(chroms, lengths):
        a = np.asarray(d[c], np.float64)
        if a.shape[0] + 1 < L:
            raise ValueError(f"{c}: {a.shape[0]} bins, scorer grid needs {L}")
        parts.append(a[:L])
    return np.concatenate(parts)


# ---------------------------------------------------------------------------- measures
def _top1_threshold(sorted_vals):
    n = sorted_vals.shape[0]
    n1 = int(n * 0.01)
    return sorted_vals[n - n1] if n1 else sorted_vals[0]


def frozen_measures(x, y) -> dict:
    """mse, gwspear, mse1obs, mse1imp of prediction x against truth y (eic_score.score_reference
    when the frozen scorer is present; else the same lines in numpy)."""
    _, E = C._frozen()
    if E is not None:
        r = E.score_reference({"g": y}, {"g": x}, ["g"], {}, {}, {})
        return {k: float(r[k]) for k in ("mse", "gwspear", "mse1obs", "mse1imp")}
    yt = np.asarray(y, np.float64)
    yp = np.asarray(x, np.float64)
    d = yt - yp
    out = {"mse": float(np.mean(d * d)),
           "gwspear": float(np.corrcoef(C._ranks(yt), C._ranks(yp))[0, 1])}
    sel = yt >= _top1_threshold(np.sort(yt))
    out["mse1obs"] = float(np.mean(d[sel] ** 2))
    sel = yp >= _top1_threshold(np.sort(yp))
    out["mse1imp"] = float(np.mean(d[sel] ** 2))
    return out


def top1_ratio(x, y) -> float:
    idx = top_idx(np.asarray(y), frac=0.01)
    return float(np.mean(x[idx]) / np.mean(y[idx]))


def score_arrays(raw, truth, chroms, bl, pavg=None) -> dict:
    """The measures of one raw track against one truth (both {chrom: array})."""
    x, y = C.scorer_bins(raw, truth, bl=bl, chroms=chroms)
    out = {"n_bins": int(x.shape[0]), "gwcorr": C.pearson(x, y)}
    out.update(frozen_measures(x, y))
    out["top1_ratio"] = top1_ratio(x, y)
    if pavg is not None:
        a = flat_cut(pavg, chroms, kept_lengths(raw, truth, bl, chroms))
        out["gwcorr_pavg"] = C.pearson(a, y)
        out["mse_pavg"] = float(np.mean((y - a) ** 2))
    else:
        out["gwcorr_pavg"] = out["mse_pavg"] = float("nan")
    return out


def score_row(raw_path, truth_cache, track, truth_kind, chroms, average=None, loo=False,
              set_="", entry="", assay="", assay_class="", bl=None) -> dict:
    bl = C.blacklist() if bl is None else bl
    raw = C.load_signal(raw_path, chroms)
    truth = load_truth(truth_cache, track, chroms)
    pavg = load_pavg(average, chroms, track, truth, loo) if average else None
    m = score_arrays(raw, truth, chroms, bl, pavg)
    if not assay and average:
        assay = Path(average).name
    return {"set": set_, "entry": entry, "track": track, "assay": assay,
            "assay_class": assay_class, "truth_kind": truth_kind, "chroms": chroms_label(chroms),
            **{k: m[k] for k in ROW_COLS[7:]}, "n_bins": m["n_bins"]}


def cmd_track(a):
    r = score_row(a.raw, a.truth_cache, a.track, a.truth_kind, parse_chroms(a.chroms),
                  a.average, bool(a.loo), a.set, a.entry, a.assay, a.assay_class)
    write_tsv(a.out, ROW_COLS, [r])
    log(f"{a.track} {a.truth_kind}: gwcorr {r['gwcorr']:.4f} pavg {r['gwcorr_pavg']:.4f} "
        f"top1_ratio {r['top1_ratio']:.4f} over {r['n_bins']} bins -> {a.out}")
    return 0


# ---------------------------------------------------------------------------- convert
def cmd_convert(a):
    """Predicted counts -> raw -log10 p on the raw grid: score_ext's convert (extended counting),
    mode plug_in, eps 1e-6, as score_ext.py run and fair_protocol score-raw do it."""
    sys.path.insert(0, str(Path(a.scorer) / "tools" / "t399"))
    import score_ext  # noqa: F401  (patches score_entry.convert with the extended route)
    SE = score_ext.SE
    out = Path(a.out)
    if out.is_file() and Path(str(out) + ".json").is_file():
        log(f"skip: {out} exists")
        return 0
    out.parent.mkdir(parents=True, exist_ok=True)
    SE.convert(a.pred, SE.read_cov(a.cov, a.track), out, "plug_in", EPS)
    return 0


# ---------------------------------------------------------------------------- effects
def _members(path) -> dict:
    return {r["track"]: r for r in read_tsv(path)} if path else {}


def _group_of(kind, track, row, mem) -> str:
    if kind == "all":
        return "all"
    m = mem.get(track, {})
    if kind == "cell":
        return m.get("cell") or track[:3]
    return m.get(kind) or row.get(kind) or ""


def reads_as(lo, hi) -> str:
    if lo == "" or hi == "":
        return ""
    if lo > 0:
        return "gain"
    if hi < 0:
        return "harm"
    return "flat"


def effects(cand: list[dict], ref: list[dict], members: dict, measures=EFFECT_MEASURES,
            truth_kind="official") -> list[dict]:
    """Reading rule (1)-(4): per set and group, the paired median of candidate - reference per
    measure, with the paired bootstrap interval when the group has 5 or more targets."""
    def keyed(rows):
        return {(r.get("set", ""), r["track"]): r for r in rows
                if r.get("truth_kind", truth_kind) in ("", truth_kind)}
    kc, kr = keyed(cand), keyed(ref)
    pairs = sorted(set(kc) & set(kr))
    out = []
    for s in sorted({p[0] for p in pairs}):
        sp = [p for p in pairs if p[0] == s]
        for kind in GROUP_KINDS:
            groups = {}
            for p in sp:
                groups.setdefault(_group_of(kind, p[1], kc[p], members), []).append(p)
            for g in sorted(groups):
                for m in measures:
                    d = [_f(kc[p].get(m)) - _f(kr[p].get(m)) for p in groups[g]]
                    d = [x for x in d if not math.isnan(x)]
                    if not d:
                        continue
                    if len(d) >= MIN_INTERVAL_N:
                        med, lo, hi = C.paired_bootstrap(d)
                    else:
                        med, lo, hi = float(statistics.median(d)), "", ""
                    word = reads_as(lo, hi) if (kind == "all" and m == "gwcorr") else ""
                    out.append({"set": s, "group_kind": kind, "group": g, "n": len(d),
                                "measure": m, "median_delta": med, "boot_lo": lo, "boot_hi": hi,
                                "reads_as": word})
    return out


def cmd_effects(a):
    rows = effects(read_tsv(a.candidate), read_tsv(a.reference), _members(a.members),
                   truth_kind=a.truth_kind)
    write_tsv(a.out, EFFECT_COLS, rows)
    log(f"wrote {a.out}: {len(rows)} rows")
    return 0


# ---------------------------------------------------------------------------- proxy
def pavg_as_reference(rows) -> list[dict]:
    """The p-value Average as a per-target table: gwcorr and mse only, the other measures nan."""
    out = []
    for r in rows:
        q = {k: r.get(k, "") for k in ROW_COLS[:7]}
        q.update({m: float("nan") for m in ROW_COLS[7:]})
        q["gwcorr"], q["mse"] = _f(r["gwcorr_pavg"]), _f(r["mse_pavg"])
        out.append(q)
    return out


def proxy_summary(rows, expected: int) -> list[dict]:
    """S1, S2, S3 and the verdict on the official truth; the norm_ rows on the normalized truth."""
    out = []
    held = {}
    for kind, pre in (("official", ""), ("normalized", "norm_")):
        rk = [r for r in rows if r["truth_kind"] == kind]
        t1 = [_f(r["top1_ratio"]) for r in rk if not math.isnan(_f(r["top1_ratio"]))]
        d = [_f(r["gwcorr"]) - _f(r["gwcorr_pavg"]) for r in rk]
        d = [x for x in d if not math.isnan(x)]
        s1 = float(statistics.median(t1)) if t1 else float("nan")
        s1_ok = (not math.isnan(s1)) and s1 <= S1_MAX
        if len(d) >= 2:
            med, lo, hi = C.paired_bootstrap(d)
        else:
            med, lo, hi = (d[0] if d else float("nan")), float("nan"), float("nan")
        s2_ok = (not math.isnan(lo)) and lo <= 0
        out.append({"key": f"{pre}S1_top1_ratio", "value": s1, "n": len(t1),
                    "holds": "yes" if s1_ok else "no"})
        out.append({"key": f"{pre}S2_model_minus_average", "value": med, "boot_lo": lo,
                    "boot_hi": hi, "n": len(d), "holds": "yes" if s2_ok else "no"})
        held[kind] = (s1_ok, s2_ok, min(len(rk), len(d)))
    out.insert(2, {"key": "S3_dnase_pe_truth", "value": "not_testable", "n": 0, "holds": ""})
    s1_ok, s2_ok, n = held["official"]
    if n < expected:
        verdict = "incomplete"
    else:
        verdict = {2: "accepted", 1: "partial", 0: "rejected"}[int(s1_ok) + int(s2_ok)]
    out.insert(3, {"key": "verdict_proxy", "value": verdict, "n": n, "holds": ""})
    return out


def _fmt(v, nd=3) -> str:
    v = _f(v)
    return "n/a" if math.isnan(v) else f"{v:.{nd}f}"


def what_this_tells_us(summ: dict, eff: list[dict]) -> list[str]:
    v = summ["verdict_proxy"]["value"]
    s1, s2 = summ["S1_top1_ratio"], summ["S2_model_minus_average"]
    out = [f"The proxy verdict is `{v}`: the median top1_ratio was {_fmt(s1['value'])} (limit "
           f"{S1_MAX}), and the median gwcorr of the model minus the p-value Average was "
           f"{_fmt(s2['value'])} [{_fmt(s2['boot_lo'])}, {_fmt(s2['boot_hi'])}]."]
    cls = [e for e in eff if e["group_kind"] == "assay_class" and e["measure"] == "gwcorr"]
    up = [f"{e['group']} ({_fmt(e['median_delta'])}, n {e['n']})" for e in cls
          if _f(e["median_delta"]) > 0]
    dn = [f"{e['group']} ({_fmt(e['median_delta'])}, n {e['n']})" for e in cls
          if _f(e["median_delta"]) <= 0]
    if up:
        out.append("The model beat the p-value Average in " + ", ".join(up) + ".")
    if dn:
        out.append("The model did not beat the p-value Average in " + ", ".join(dn) + ".")
    n1, n2 = summ.get("norm_S1_top1_ratio", {}), summ.get("norm_S2_model_minus_average", {})
    out.append(f"On the normalized-truth analog (report only), the median top1_ratio was "
               f"{_fmt(n1.get('value'))} and the median gwcorr difference was "
               f"{_fmt(n2.get('value'))}.")
    lead = {"accepted": "The PE fold holds the blind signatures; chunk A1 can submit the pf1 to "
                        "pf4 trainings and read the stack on this fold.",
            "partial": "The PE fold holds one blind signature; the round continues, and every "
                       "fold result carries the label proxy_partial.",
            "rejected": "The PE fold holds neither blind signature, so it selects nothing; the "
                        "pf1 to pf4 trainings stay unsubmitted and the PI decides the next step.",
            "incomplete": "Some targets are not scored yet; rerun runall.sh."}[v]
    out.append(lead)
    return out[:5]


def proxy_md(rows, summary, eff, selfcheck_line: str) -> str:
    S = {r["key"]: r for r in summary}
    off = sorted((r for r in rows if r["truth_kind"] == "official"), key=lambda r: r["track"])
    nrm = {r["track"]: r for r in rows if r["truth_kind"] == "normalized"}
    L = ["# t406 PF2: fold-0 model on the PE fold, and the proxy acceptance", "",
         "Rules: `../pefold/PASS_RULES.md`, sections \"Proxy acceptance\" and \"Reading rule\". "
         "Model: the t401 recipe, seed 0, trained on the fold-0 tables `eic_v1_3_2_pf0` "
         "(config `tools/minicandi/configs/t406/combo_w2x_ext_pf0.json`). Prediction: the fair "
         "protocol (`fair/FAIR.md`) with the class statistics of the fold-0 tables, genome-wide. "
         "Scoring: `tools/t406/pefold_score.py` against the official EIC bigWig (`official`, "
         "decides) and the normalized-truth analog (`normalized`, report only), truth caches of "
         "PF1b. The reference is the p-value Average of the 236-experiment pool (no fold "
         "experiment is a member). Jobs: `JOBS.txt`. Rebuild: `bash runall.sh`.", "",
         "## Proxy summary", "", "| key | value | interval | n | holds |", "|---|---|---|---|---|"]
    for r in summary:
        iv = (f"[{_fmt(r.get('boot_lo'))}, {_fmt(r.get('boot_hi'))}]"
              if r.get("boot_lo") not in (None, "") else "")
        val = r["value"] if isinstance(r["value"], str) else _fmt(r["value"], 4)
        L.append(f"| {r['key']} | {val} | {iv} | {r.get('n', '')} | {r.get('holds', '')} |")
    L += ["", "S1 holds when the median top1_ratio is at most 0.24. S2 holds when the lower bound "
          "of the 95 % paired-bootstrap interval (10,000 resamples, seed 0) of the median gwcorr "
          "difference is at or below 0. The interval covers the sampling of targets only. The "
          "fold model has one seed, so seed noise on this fold is not measured.", "",
          "## Per target (official truth)", "",
          "| track | assay | gwcorr | gwcorr_pavg | difference | top1_ratio | top1_ratio (normalized) |",
          "|---|---|---|---|---|---|---|"]
    for r in off:
        d = _f(r["gwcorr"]) - _f(r["gwcorr_pavg"])
        L.append(f"| {r['track']} | {r['assay']} | {_fmt(r['gwcorr'])} | "
                 f"{_fmt(r['gwcorr_pavg'])} | {_fmt(d)} | {_fmt(r['top1_ratio'])} | "
                 f"{_fmt(nrm.get(r['track'], {}).get('top1_ratio'))} |")
    L += ["", "## Effects of model - p-value Average (gwcorr)", "",
          "The full table is `proxy_effects.tsv` (gwcorr and mse; the Average has no other "
          "measure).", "", "| group kind | group | n | median | interval | reads as |",
          "|---|---|---|---|---|---|"]
    for e in eff:
        if e["measure"] != "gwcorr":
            continue
        iv = f"[{_fmt(e['boot_lo'])}, {_fmt(e['boot_hi'])}]" if e["boot_lo"] != "" else ""
        L.append(f"| {e['group_kind']} | {e['group']} | {e['n']} | {_fmt(e['median_delta'])} | "
                 f"{iv} | {e['reads_as']} |")
    L += ["", "## Self-check", "", selfcheck_line, "", "## What this tells us", ""]
    L.append(" ".join(what_this_tells_us(S, eff)))
    return "\n".join(L) + "\n"


def selfcheck_line(path) -> str:
    p = Path(path)
    if not p.is_file():
        return "The self-check table `selfcheck_sparse.tsv` is not pulled yet."
    rows = read_tsv(p)
    d = [_f(r["abs_diff_board"]) for r in rows]
    bad = sum(1 for x in d if not x <= SELF_TOL)
    return (f"`selfcheck_sparse.tsv`: this scorer's gwcorr on {len(rows)} stored fair sparse "
            f"tracks against the board's; the largest absolute difference was "
            f"{max(d) if d else float('nan'):.2e}, and {bad} tracks exceeded {SELF_TOL}.")


def cmd_collect(a):
    rows = []
    for p in sorted(Path(a.rows).glob("*.tsv")):
        rows += read_tsv(p)
    rows.sort(key=lambda r: (r["truth_kind"] != "official", r["track"]))
    out = Path(a.out)
    write_tsv(out / "proxy_per_target.tsv", ROW_COLS, rows)
    summary = proxy_summary(rows, a.expected)
    write_tsv(out / "proxy_summary.tsv", SUMMARY_COLS, summary)
    off = [r for r in rows if r["truth_kind"] == "official"]
    eff = effects(off, pavg_as_reference(off), _members(a.members))
    write_tsv(out / "proxy_effects.tsv", EFFECT_COLS, eff)
    (out / "PROXY.md").write_text(proxy_md(rows, summary, eff,
                                           selfcheck_line(out / "selfcheck_sparse.tsv")))
    v = next(r["value"] for r in summary if r["key"] == "verdict_proxy")
    log(f"{len(rows)} rows ({len(off)} official); verdict_proxy {v}")
    return 0 if v != "incomplete" else 1


# ---------------------------------------------------------------------------- selfcheck
def board_gwcorr(path) -> dict:
    return {r["experiment"]: float(r["value"]) for r in read_tsv(path)
            if r["measure"] == "gwcorr" and r["experiment"] != "all"}


def scorer_all23(scores_dir, track):
    """The scorer's own all23 gwcorr of a track (scores/<key>/<track>.tsv), or nan."""
    if not scores_dir:
        return float("nan")
    for p in Path(scores_dir).glob(f"*/{track}.tsv"):
        for r in read_tsv(p):
            if r["chrom_set"] == "all23":
                return float(r["gwcorr"])
    return float("nan")


def track_meta(tables) -> dict:
    """eic_track -> (assay, assay_class) from a measurements.tsv (any row of the track)."""
    out = {}
    for r in read_tsv(Path(tables) / "measurements.tsv"):
        t = (r.get("eic_track") or "").strip()
        if t and t not in out:
            out[t] = (r["assay"], r["assay_class"])
    return out


def cmd_selfcheck(a):
    board = board_gwcorr(a.board)
    meta = track_meta(a.tables)
    bl = C.blacklist()
    rows, full = [], []
    for t in sorted(board):
        raw = Path(a.entry_dir) / "raw" / t / f"{t}.npy"
        if not raw.is_file():
            log(f"{t}: no stored raw track, skipped")
            continue
        assay, cls = meta.get(t, ("", ""))
        avg = Path(a.pavg_root) / assay if a.pavg_root and assay else None
        avg = avg if avg is not None and (avg / "DONE").is_file() else None
        r = score_row(raw, a.truth_cache, t, "official", list(C.CHROMS23), avg, False, "sparse",
                      a.entry, assay, cls, bl=bl)
        full.append(r)
        s23 = scorer_all23(a.scores_dir, t)
        rows.append({"track": t, "assay": assay, "assay_class": cls, "n_bins": r["n_bins"],
                     "gwcorr_ours": r["gwcorr"], "gwcorr_scorer_all23": s23,
                     "gwcorr_board": board[t], "abs_diff_all23": abs(r["gwcorr"] - s23),
                     "abs_diff_board": abs(r["gwcorr"] - board[t])})
        log(f"{t}: ours {r['gwcorr']:.6f} board {board[t]:.6f} all23 {s23:.6f}")
        write_tsv(a.out, SELF_COLS, rows)                    # partial progress is readable
        if a.rows_out:
            write_tsv(a.rows_out, ROW_COLS, full)
    write_tsv(a.out, SELF_COLS, rows)
    bad = [r["track"] for r in rows if not r["abs_diff_board"] <= SELF_TOL]
    log(f"self-check: {len(rows)} of {len(board)} board tracks scored; {len(bad)} over "
        f"{SELF_TOL}: {bad}")
    return 0 if not bad else 1


# ---------------------------------------------------------------------------- CLI
def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sp = ap.add_subparsers(dest="cmd", required=True)
    p = sp.add_parser("track")
    for k in ("raw", "truth-cache", "track", "out"):
        p.add_argument(f"--{k}", required=True)
    p.add_argument("--truth-kind", required=True, choices=("official", "normalized"))
    p.add_argument("--chroms", default=None)
    p.add_argument("--average", default=None)
    p.add_argument("--loo", type=int, choices=(0, 1), default=0)
    for k in ("set", "entry", "assay", "assay-class"):
        p.add_argument(f"--{k}", default="")
    p.set_defaults(fn=cmd_track)
    p = sp.add_parser("convert")
    for k in ("scorer", "pred", "cov", "track", "out"):
        p.add_argument(f"--{k}", required=True)
    p.set_defaults(fn=cmd_convert)
    p = sp.add_parser("collect")
    for k in ("rows", "members", "out"):
        p.add_argument(f"--{k}", required=True)
    p.add_argument("--expected", type=int, default=14)
    p.set_defaults(fn=cmd_collect)
    p = sp.add_parser("effects")
    for k in ("candidate", "reference", "members", "out"):
        p.add_argument(f"--{k}", required=True)
    p.add_argument("--truth-kind", default="official")
    p.set_defaults(fn=cmd_effects)
    p = sp.add_parser("selfcheck")
    for k in ("entry-dir", "truth-cache", "board", "tables", "out"):
        p.add_argument(f"--{k}", required=True)
    for k in ("scores-dir", "pavg-root", "rows-out"):
        p.add_argument(f"--{k}", default=None)
    p.add_argument("--entry", default="val_t401_seed0_sparse_fair")
    p.set_defaults(fn=cmd_selfcheck)
    a = ap.parse_args(argv)
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
