"""t434 next/single: can ONE model match the 3-seed ensemble? The proxy scorer.

A source is one model or the arithmetic mean of several models' cores (as `tools.t434.core mean`:
v, n and ctl_v are averaged). Each source is rendered by the recipe's own code
(`tools.t434.recipe.render`) at recipe v2's processing of a validation target: the recorded
processing, the run-type tag cap, the mixed control, no ceiling, no shrinkage. The cross-cell blend
is left out (model alone), so a difference between models is not diluted by the ridge share 0.75.
Chromosomes chr1, chr8, chr21 (whole chromosomes). Truth: the validation truth cache.

    python -m tools.t434.single score --store S --sources sources.tsv --targets targets.tsv
        --task-id i --tables T --truth-cache C --avg-ctl A --out DIR [--chroms chr1,chr8,chr21]
        [--no-tag-cap] [--anchor-root PAVG]
    python -m tools.t434.single collect --rows DIR --reference NAME --singles a,b,c --out DIR2

sources.tsv: columns `source`, `members`; members is a comma list of `<run>/seed<k>` folders of
the store. A source whose members are not all finished for the target is skipped (logged); a
source already in the output file is kept, so the job can be run again as more models finish.

score writes DIR/<track>.tsv, one row per source (COLS): the sums of x, y, x^2, y^2, xy on the
scorer bins and on the truth's top 1 % bins (`tools.t434.proxy.add_sums`), mse, var_y, r, s,
r2_raw, mse1obs, `mse20obs`, `bias1obs`, `bias20obs` (`band_errors`), `height` (mean of the top 1 % of the core v), `logv_sd` (sd of log(v + 1e-3)),
and, for a source with several members: `member_r` (mean pairwise Pearson r of the members'
rendered tracks), `member_r_logv` (the same on log(v + 1e-3)), `height_cv` (sd / mean of the
members' heights), `member_mse_mean` (mean of the members' own mse).

Height anchor (`--anchor-root`, a zero-training-cost stand-in for the ensemble's height
averaging). The reference is `<PAVG>/<assay>/qref.npy`: the mean, over the TRAINING experiments
of the assay, of their sorted signal values (t406 PF1b; no validation or blind track is a member).
Each source then also gets two rows, named `<source>+qn` and `<source>+top`:
  +qn   the rendered track is quantile-normalized to the reference (`tools.t406.pe_truth.qnorm`):
        the order of the bins is the model's, every value comes from the training reference
  +top  x' = m + b (x - m), m the track mean, b set so that (mean of the top 1 % of x') - m equals
        the same contrast of the reference (`top_anchor`): one number per track
Nothing is fitted on a scored experiment. `x_top` is the mean of the top 1 % of the rendered track.

collect (laptop, stdlib): per source, the paired comparison with the reference source over the
targets both have. PRIMARY = mean over targets of log(mse_source / mse_reference) (0 = tie, below
0 = the source is better). Also the mean difference of r (gwcorr), the mean of
log((1 - r^2)_source / (1 - r^2)_reference) (the height-matched squared error), the median nMSE,
the median r, and the mean of log(height / reference height). The noise floor is 2 x the standard
deviation of the PRIMARY over the sources named by --singles (the unchanged baseline's seeds).
"""
from __future__ import annotations

import argparse
import csv
import dataclasses
import math
import statistics
import sys
import time
from pathlib import Path

CHROMS = ("chr1", "chr8", "chr21")
SUM_KEYS = ("n", "sx", "sy", "sxx", "syy", "sxy", "nt", "sx_t", "sy_t", "sxx_t", "syy_t", "sxy_t")
COLS = ("track", "cell", "assay", "assay_class", "source", "n_members", "tags", "recorded_tags",
        *SUM_KEYS, "mse", "var_y", "r", "s", "r2_raw", "mse1obs", "height", "logv_sd", "member_r",
        "member_r_logv", "height_cv", "member_mse_mean", "x_top", "anchor", "seconds",
        "mse20obs", "bias1obs", "bias20obs")
SUMMARY_COLS = ("source", "n_targets", "log_mse_ratio", "log_mse_ratio_se", "d_r", "d_r_se",
                "log_matched_ratio", "log_height_ratio", "nmse_median", "r_median", "r_mean",
                "better_mse_targets", "verdict")
LOGV_EPS = 1e-3


def log(msg):
    print(f"[t434.single {time.strftime('%H:%M:%S')}] {msg}", file=sys.stderr, flush=True)


def read_tsv(path) -> list[dict]:
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_tsv(path, cols, rows) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".tmp")
    with open(tmp, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({c: ("" if r.get(c) is None else r[c]) for c in cols})
    tmp.replace(path)


def read_sources(path) -> dict:
    out = {}
    for r in read_tsv(path):
        members = [m.strip().strip("/") for m in r["members"].split(",") if m.strip()]
        if not members or r["source"] in out:
            raise ValueError(f"{path}: source {r['source']!r} is empty or repeated")
        out[r["source"]] = members
    return out


def pool(cores: list[dict]) -> dict:
    """The arithmetic mean of the members' cores, per chromosome: {chrom: (v, n, ctl_v or None)}."""
    import numpy as np
    out = {}
    for c in cores[0]:
        parts = [m[c] for m in cores]
        ctl = None if parts[0][2] is None else np.mean([np.asarray(p[2], np.float64) for p in parts], 0)
        out[c] = (np.mean([np.asarray(p[0], np.float64) for p in parts], 0),
                  np.mean([np.asarray(p[1], np.float64) for p in parts], 0), ctl)
    return out


def height(v) -> float:
    """Mean of the top 1 % of the core values."""
    import numpy as np
    v = np.asarray(v, np.float64)
    k = max(1, v.size // 100)
    return float(np.partition(v, v.size - k)[v.size - k:].mean())


def top_anchor(x, ref):
    """m + b (x - m): the contrast (mean of the top 1 % minus the mean) of x set to that of the
    sorted reference `ref`. A flat track is returned unchanged."""
    import numpy as np
    x = np.asarray(x, np.float64)
    ref = np.asarray(ref, np.float64)
    m = float(x.mean())
    cx = height(x) - m
    cr = height(ref) - float(ref.mean())
    return x if cx <= 0 else m + (cr / cx) * (x - m)


def band_errors(x, y, top, top20) -> dict:
    """Squared error on the truth's top 20 % bins (`mse20obs`) and the mean of prediction minus
    truth on the truth's top 1 % and top 20 % bins (`bias1obs`, `bias20obs`; t434 proto_train)."""
    import numpy as np
    d = np.asarray(x, np.float64) - np.asarray(y, np.float64)
    return {"mse20obs": float(np.mean(d[top20] ** 2)), "bias1obs": float(d[top].mean()),
            "bias20obs": float(d[top20].mean())}


def pearson(a, b) -> float:
    import numpy as np
    a = np.asarray(a, np.float64)
    b = np.asarray(b, np.float64)
    a = a - a.mean()
    b = b - b.mean()
    d = math.sqrt(float(np.dot(a, a)) * float(np.dot(b, b)))
    return float(np.dot(a, b)) / d if d > 0 else float("nan")


def mean_pairs(xs: list, f) -> float:
    vals = [f(xs[i], xs[j]) for i in range(len(xs)) for j in range(i + 1, len(xs))]
    return sum(vals) / len(vals)


def cmd_score(a) -> int:
    import h5py
    import numpy as np
    from tools.t406 import common as C
    from tools.t434 import proxy as PX
    from tools.t434 import recipe as RC
    trow = read_tsv(a.targets)[a.task_id]
    tgt = trow["track"]
    chroms = a.chroms.split(",")
    sources = read_sources(a.sources)
    out = Path(a.out) / f"{tgt}.tsv"
    done = {r["source"]: r for r in read_tsv(out)} if out.is_file() else {}
    row = RC.target_row_by_id(a.tables, trow["measurement_id"])
    cls = row["assay_class"]
    proc = RC.processing_for(row, "recorded")
    recorded = proc.tags
    if not a.no_tag_cap:
        proc = RC.apply_tag_cap(proc, cls)
    avg = h5py.File(a.avg_ctl, "r") if proc.control == "mixed" else None
    bl = C.blacklist()
    truth = C.load_truth(a.truth_cache, tgt)
    truth = {c: truth[c] for c in chroms}
    cell = row.get("cell", "") or trow.get("cell", "")
    avg_ctl = {c: RC._avg_ctl(avg, c, cell) for c in chroms}
    cache: dict = {}
    qref = top = top20 = None
    if a.anchor_root:
        from tools.t406.pe_truth import qnorm
        qp = Path(a.anchor_root) / row["assay"] / "qref.npy"
        if qp.is_file():
            qref = np.load(qp)
        else:
            log(f"{tgt}: no training reference {qp}; no anchored rows")

    def member(m: str):
        """(core, rendered x on the scorer bins, y, log v flat, height, mse) of one member, or None."""
        if m not in cache:
            p = Path(a.store) / m / "val" / f"{tgt}.h5"
            try:
                _, core = RC.load_core(p, chroms)
            except (FileNotFoundError, KeyError, OSError) as e:
                log(f"{tgt}: member {m} not ready ({e})")
                cache[m] = None
            else:
                cache[m] = (core, *measure(core))
        return cache[m]

    def measure(core):
        raw = {c: RC.render(*core[c], proc, math.inf, avg_ctl[c]) for c in chroms}
        x, y = C.scorer_bins(raw, truth, bl=bl, chroms=chroms)
        v = np.concatenate([np.asarray(core[c][0], np.float64) for c in chroms])
        return x, y, np.log(v + LOGV_EPS), height(v), float(np.mean((x - y) ** 2))

    rows = dict(done)
    uses: dict = {}                       # how many pending sources still need each member
    for name, members in sources.items():
        if name not in done:
            for m in members:
                uses[m] = uses.get(m, 0) + 1
    for name, members in sources.items():
        if name in done:
            continue
        t0 = time.time()
        got = [member(m) for m in members]
        for m in members:                 # a member no later source needs is dropped (memory)
            uses[m] -= 1
            if uses[m] == 0:
                cache.pop(m, None)
        if any(g is None for g in got):
            log(f"{tgt}: source {name} skipped (members missing)")
            continue
        if len(got) == 1:
            _, x, y, lv, h, _ = got[0]
            extra = {}
        else:
            x, y, lv, h, _ = measure(pool([g[0] for g in got]))
            hs = [g[4] for g in got]
            extra = {"member_r": mean_pairs([g[1] for g in got], pearson),
                     "member_r_logv": mean_pairs([g[3] for g in got], pearson),
                     "height_cv": statistics.stdev(hs) / statistics.mean(hs),
                     "member_mse_mean": statistics.mean(g[5] for g in got)}
        if top is None:
            top = y >= PX.top1_threshold(y)
            top20 = y >= float(np.quantile(y, 0.8))
        variants = [(name, "", x)]
        if qref is not None:
            variants += [(f"{name}+qn", "qn", qnorm(x, qref)), (f"{name}+top", "top", top_anchor(x, qref))]
        for vname, anchor, xv in variants:
            acc = dict.fromkeys(SUM_KEYS, 0.0)
            PX.add_sums(acc, xv, y, top)
            m = PX.measures(acc)
            var_y = acc["syy"] / acc["n"] - (acc["sy"] / acc["n"]) ** 2
            rows[vname] = {"track": tgt, "cell": cell, "assay": row["assay"], "assay_class": cls,
                           "source": vname, "n_members": len(members), "tags": proc.tags,
                           "recorded_tags": recorded, **{k: repr(acc[k]) for k in SUM_KEYS},
                           "mse": m["mse"], "var_y": var_y, "r": m["r"], "s": m["s"],
                           "r2_raw": m["r2_raw"], "mse1obs": m.get("mse1obs"), "height": h,
                           "logv_sd": float(lv.std()), **extra, "x_top": height(xv),
                           "anchor": anchor, "seconds": round(time.time() - t0, 1),
                           **band_errors(xv, y, top, top20)}
            log(f"{tgt}: {vname} mse/var {m['mse'] / var_y:.4f} r {m['r']:.4f} height {h:.2f}")
        write_tsv(out, COLS, rows.values())
    write_tsv(out, COLS, rows.values())
    log(f"wrote {out}: {len(rows)} sources")
    return 0


# ---------------------------------------------------------------------------- collect (stdlib)
def _mean_se(v: list) -> tuple:
    if not v:
        return float("nan"), float("nan")
    return (statistics.mean(v),
            statistics.stdev(v) / math.sqrt(len(v)) if len(v) > 1 else float("nan"))


def compare(rows: list[dict], reference: str) -> list[dict]:
    """One summary row per source: the paired comparison with `reference` (module docstring)."""
    by: dict = {}
    for r in rows:
        by.setdefault(r["source"], {})[r["track"]] = r
    if reference not in by:
        raise KeyError(f"reference source {reference!r} has no row")
    ref = by[reference]
    out = []
    for name, tr in by.items():
        common = sorted(set(tr) & set(ref))
        if not common:
            continue

        def f(t, k, d=tr):
            return float(d[t][k])

        lm = [math.log(f(t, "mse") / f(t, "mse", ref)) for t in common]
        dr = [f(t, "r") - f(t, "r", ref) for t in common]
        la = [math.log((1 - f(t, "r") ** 2) / (1 - f(t, "r", ref) ** 2)) for t in common]
        lh = [math.log(f(t, "height") / f(t, "height", ref)) for t in common]
        m, se = _mean_se(lm)
        d, dse = _mean_se(dr)
        out.append({"source": name, "n_targets": len(common), "log_mse_ratio": m,
                    "log_mse_ratio_se": se, "d_r": d, "d_r_se": dse,
                    "log_matched_ratio": statistics.mean(la), "log_height_ratio": statistics.mean(lh),
                    "nmse_median": statistics.median(f(t, "mse") / f(t, "var_y") for t in common),
                    "r_median": statistics.median(f(t, "r") for t in common),
                    "r_mean": statistics.mean(f(t, "r") for t in common),
                    "better_mse_targets": sum(1 for x in lm if x < 0)})
    return out


def noise_floor(summary: list[dict], singles: list[str], key: str = "log_mse_ratio") -> float:
    """2 x the standard deviation of `key` over the baseline's single seeds."""
    vals = [r[key] for r in summary if r["source"] in singles]
    if len(vals) < 2:
        raise ValueError(f"the noise floor needs at least 2 of {singles}; found {len(vals)}")
    return 2.0 * statistics.stdev(vals)


def verdict(delta: float, floor: float) -> str:
    """Against the reference (lower is better): tie inside the floor, else better or worse."""
    if abs(delta) <= floor:
        return "tie"
    return "better" if delta < 0 else "worse"


def cmd_collect(a) -> int:
    rows = []
    for p in sorted(Path(a.rows).glob("*.tsv")):
        rows += read_tsv(p)
    summary = compare(rows, a.reference)
    singles = [s for s in a.singles.split(",") if s]
    floor = noise_floor(summary, singles)
    floor_r = noise_floor(summary, singles, "d_r")
    for r in summary:
        r["verdict"] = verdict(r["log_mse_ratio"], floor)
    out = Path(a.out)
    write_tsv(out / "summary.tsv", SUMMARY_COLS, summary)
    write_tsv(out / "rows.tsv", COLS, rows)
    (out / "noise_floor.tsv").write_text(
        "measure\tfloor\tsingles\nlog_mse_ratio\t%r\t%s\nd_r\t%r\t%s\n"
        % (floor, ",".join(singles), floor_r, ",".join(singles)), encoding="utf-8")
    for r in sorted(summary, key=lambda r: r["log_mse_ratio"]):
        print(f"{r['source']:28s} n={r['n_targets']:2d} log mse ratio {r['log_mse_ratio']:+.4f} "
              f"d_r {r['d_r']:+.4f} matched {r['log_matched_ratio']:+.4f} "
              f"height {r['log_height_ratio']:+.3f} {r['verdict']}")
    print(f"noise floor (2 x seed SD): log mse ratio {floor:.4f}, d_r {floor_r:.4f}")
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("score")
    s.add_argument("--store", required=True)
    s.add_argument("--sources", required=True)
    s.add_argument("--targets", required=True)
    s.add_argument("--task-id", type=int, required=True)
    s.add_argument("--tables", required=True)
    s.add_argument("--truth-cache", required=True)
    s.add_argument("--avg-ctl", required=True)
    s.add_argument("--chroms", default=",".join(CHROMS))
    s.add_argument("--no-tag-cap", action="store_true")
    s.add_argument("--anchor-root", default=None)
    s.add_argument("--out", required=True)
    s.set_defaults(fn=cmd_score)
    c = sub.add_parser("collect")
    c.add_argument("--rows", required=True)
    c.add_argument("--reference", required=True)
    c.add_argument("--singles", required=True)
    c.add_argument("--out", required=True)
    c.set_defaults(fn=cmd_collect)
    a = ap.parse_args(argv)
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
