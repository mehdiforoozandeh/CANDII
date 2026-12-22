"""t434 next/single: tables of RESULT.md from the proxy rows (`tools.t434.single collect` output).

    python analyze.py <rows.tsv> <reference source> <family>=<source,source,...> ...

For each family (a set of sources that differ only by seed) against the reference source:
  mean      mean over the family's sources of the PRIMARY (mean over targets of
            log(mse / mse_reference)); also each source's own value
  d_r       mean difference of the Pearson correlation
  matched   mean of log((1 - r^2) / (1 - r^2)_reference): squared error after the best linear map
  spread    root mean square, over targets, of the standard deviation across the family's sources
            of log(mse) (and of log(height)); needs 2 or more sources. This is the seed lottery.
  worst     mean over targets of log(worst source's mse / mse_reference)
Stdlib only. Writes nothing; prints a markdown table.
"""
from __future__ import annotations

import csv
import math
import statistics as st
import sys


def rms(v):
    return math.sqrt(st.mean(x * x for x in v))


def main(argv) -> int:
    rows_path, ref = argv[0], argv[1]
    fams = dict(a.split("=", 1) for a in argv[2:])
    by: dict = {}
    with open(rows_path, newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            by.setdefault(r["source"], {})[r["track"]] = r
    print("| family | sources | targets | log mse ratio, mean (each) | d_r | matched | spread log mse "
          "| spread log height | worst |")
    print("|---|---|---|---|---|---|---|---|---|")
    for name, members in fams.items():
        ms = [m for m in members.split(",") if m in by]
        if not ms:
            print(f"| {name} | 0 | | not scored | | | | | |")
            continue
        tr = sorted(set(by[ref]).intersection(*(set(by[m]) for m in ms)))

        def f(s, t, k):
            return float(by[s][t][k])

        each = [st.mean(math.log(f(m, t, "mse") / f(ref, t, "mse")) for t in tr) for m in ms]
        dr = st.mean(f(m, t, "r") - f(ref, t, "r") for m in ms for t in tr)
        la = st.mean(math.log((1 - f(m, t, "r") ** 2) / (1 - f(ref, t, "r") ** 2))
                     for m in ms for t in tr)
        worst = st.mean(math.log(max(f(m, t, "mse") for m in ms) / f(ref, t, "mse")) for t in tr)
        if len(ms) > 1:
            sp = f"{rms([st.stdev(math.log(f(m, t, 'mse')) for m in ms) for t in tr]):.3f}"
            sh = f"{rms([st.stdev(math.log(f(m, t, 'height')) for m in ms) for t in tr]):.3f}"
        else:
            sp = sh = "n/a"
        print(f"| {name} | {len(ms)} | {len(tr)} | {st.mean(each):+.4f} "
              f"({', '.join(f'{e:+.3f}' for e in each)}) | {dr:+.4f} | {la:+.4f} | {sp} | {sh} "
              f"| {worst:+.3f} |")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
