"""t434 evalkit: a rank table across score files (pilot runs and references).

    python rank.py [--cond full|thin3|both] [--no-refs] [--out TABLE.md] A.json B.json ...

Entries: every given file, plus the kit's references in <kit>/refs/ (unless --no-refs).
Per condition and target, on the targets that every ranked entry scored:
  rank per measure   1 = best among the entries (ties share the average rank)
  combined rank      the challenge's rule (eic_score.combined_ranks): the sum over the 8 measures
                     of log(rank / (entries + 1)), ranked again
Aggregate, per entry: the mean over targets of each measure's rank and of the combined rank.
Position = the order of the mean combined rank. The challenge's own aggregate is also shown:
squashed score = mean over targets of min(0.5, combined rank / (entries + 1))
(eic_score.global_ranks; the challenge takes the second-best of ten bootstrap draws, which this
pilot does not have). With fewer than about 10 entries the squashed score saturates at 0.5 for
every rank in the lower half of the field, so the position does not use it.
An entry marked "ranked": false (the observed-count ceiling) is shown and never ranked.
Standard library and numpy/scipy only: it runs on a login node or a laptop.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import ek_lib as K  # noqa: E402


def load(path) -> dict:
    d = json.loads(Path(path).read_text())
    d["file"] = str(path)
    d.setdefault("name", Path(path).stem)
    return d


def table(entries: list, cond: str) -> tuple:
    from scipy.stats import rankdata
    ranked = [e for e in entries if e.get("ranked", True)]
    by = [{r["track"]: r for r in e["rows"] if r["cond"] == cond
           and all(r.get(m) is not None and np.isfinite(r[m]) for m in K.SIGNAL_METRICS)}
          for e in ranked]
    tracks = sorted(set.intersection(*[set(b) for b in by])) if by else []
    n = len(ranked)
    per = {m: np.zeros((len(tracks), n)) for m in K.SIGNAL_METRICS}
    comb = np.zeros((len(tracks), n))
    for i, t in enumerate(tracks):
        tot = np.zeros(n)
        for m in K.SIGNAL_METRICS:
            v = np.array([b[t][m] for b in by])
            rk = rankdata(-v if m in K.HIGHER_IS_BETTER else v, "average")
            per[m][i] = rk
            tot += np.log(rk / (n + 1.0))
        comb[i] = rankdata(tot, "average")
    out = []
    for j, e in enumerate(ranked):
        out.append({"name": e["name"], "targets": len(tracks),
                    **{m: float(per[m][:, j].mean()) for m in K.SIGNAL_METRICS},
                    "combined": float(comb[:, j].mean()),
                    "squashed": float(np.minimum(0.5, comb[:, j] / (n + 1.0)).mean()),
                    "first": int((comb[:, j] == 1).sum())})
    order = sorted(range(n), key=lambda j: (out[j]["combined"], out[j]["squashed"]))
    for pos, j in enumerate(order):
        out[j]["position"] = pos + 1
    return [out[j] for j in order], tracks


def values(entries: list, cond: str, tracks: list) -> list:
    out = []
    for e in entries:
        rows = [r for r in e["rows"] if r["cond"] == cond and (not tracks or r["track"] in tracks)]
        d = {"name": e["name"], "targets": len(rows)}
        for m in K.SIGNAL_METRICS + ["nmse"] + K.COUNT_METRICS:
            v = [r[m] for r in rows if r.get(m) is not None and np.isfinite(r[m])]
            d[m] = float(np.mean(v)) if v else None
        out.append(d)
    return out


def fmt(v, nd=4) -> str:
    return "-" if v is None else (f"{v:.{nd}f}" if isinstance(v, float) else str(v))


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("files", nargs="+")
    ap.add_argument("--cond", default="both", choices=("full", "thin3", "both"))
    ap.add_argument("--no-refs", action="store_true")
    ap.add_argument("--out", default="")
    a = ap.parse_args(argv)
    entries = [load(f) for f in a.files]
    if not a.no_refs:
        entries += [load(f) for f in sorted((Path(K.KIT_HOME) / "refs").glob("*.json"))]
    rulers = {json.dumps(e["ruler"], sort_keys=True) for e in entries if e.get("ruler")}
    shapes = {(e.get("regions"), e.get("region_bins"), e.get("kept_bins")) for e in entries}
    lines = []
    if len(rulers) > 1:
        lines.append("WARNING: the score files were made with different versions of the ruler.")
    if len(shapes) > 1:
        lines.append(f"WARNING: the score files do not share one set of bins: {sorted(map(str, shapes))}.")
    for e in entries:
        if not e.get("complete", True):
            lines.append(f"WARNING: {e['name']} is not complete.")
    for cond in (("full", "thin3") if a.cond == "both" else (a.cond,)):
        tab, tracks = table(entries, cond)
        lines += ["", f"## Inputs: {cond}. Ranks among {len(tab)} entries on {len(tracks)} targets (1 = best)", "",
                  "| position | entry | mean combined rank | squashed score | targets ranked first | "
                  + " | ".join(K.SIGNAL_METRICS) + " |",
                  "|---|---|---|---|---|" + "---|" * len(K.SIGNAL_METRICS)]
        for r in tab:
            lines.append(f"| {r['position']} | {r['name']} | {r['combined']:.2f} | {r['squashed']:.4f} | "
                         f"{r['first']} | " + " | ".join(f"{r[m]:.2f}" for m in K.SIGNAL_METRICS) + " |")
        cols = K.SIGNAL_METRICS + ["nmse"] + K.COUNT_METRICS
        lines += ["", f"Mean values over the same {len(tracks)} targets (signal: -log10 p; counts: per 25 bp bin)", "",
                  "| entry | targets | " + " | ".join(cols) + " |", "|---|---|" + "---|" * len(cols)]
        for r in values(entries, cond, tracks):
            lines.append(f"| {r['name']} | {r['targets']} | " + " | ".join(fmt(r[m]) for m in cols) + " |")
    text = "\n".join(lines) + "\n"
    print(text)
    if a.out:
        Path(a.out).write_text(text)
    return 0


if __name__ == "__main__":
    sys.exit(main())
