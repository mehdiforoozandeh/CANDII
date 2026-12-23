"""Stage 7 (deep dive): how often is an enriched window shared between cells?

200 bp windows; a window is "enriched" in an experiment when it is in that experiment's top 5%
by count (a fixed quota, so depth does not change how many windows are called). Training tracks
only. Per assay with at least 8 cells:
  - for each cell, the spread of its enriched windows over "share of the OTHER cells that are
    enriched there" (constitutive against cell-specific signal)
  - P(enriched in this cell | share of other cells enriched), and the same split by whether the
    cell's own DNase-seq is enriched there (does accessibility decide which shared sites are on?)
Writes out/occ.json.
"""
from __future__ import annotations

import sys

import numpy as np

from . import common as C
from .deep import tracks

K, TOP = 8, 0.05
EDGES = np.array([0, 1e-9, 0.1, 0.25, 0.5, 0.75, 0.9, 1.0 + 1e-9])


def main():
    T, _ = tracks()
    T = [r for r in T if r["in_eic"] == "train"]
    v = C.valid()
    B = C.mat("base")
    E, ok = {}, None
    for r in T:
        s, ok = C.pool(np.asarray(B[int(r["row"])]), v, K)
        s = s + np.random.default_rng(int(r["row"])).random(s.size) * 0.5   # break ties
        thr = np.quantile(s[ok], 1 - TOP)
        E[r["eic_track"]] = (s >= thr) & ok
    dn = {r["cell"]: E[r["eic_track"]] for r in T if r["assay"] == "DNase-seq"}
    out = {"edges": EDGES.tolist(), "window_bp": K * 25, "top": TOP, "assays": {}}
    by = {}
    for r in T:
        by.setdefault(r["assay"], []).append(r)
    for a, rs in by.items():
        if len(rs) < 8:
            continue
        M = np.vstack([E[r["eic_track"]] for r in rs])[:, ok]
        tot = M.sum(0)
        n = len(rs)
        spread, pen, gate, uniq = [], [], [], []
        for i, r in enumerate(rs):
            share = (tot - M[i]) / (n - 1)
            b = np.digitize(share, EDGES) - 1
            cnt_all = np.bincount(b, minlength=len(EDGES) - 1).astype(float)
            cnt_on = np.bincount(b[M[i]], minlength=len(EDGES) - 1).astype(float)
            spread.append((cnt_on / cnt_on.sum()).tolist())
            pen.append((cnt_on / np.maximum(cnt_all, 1)).tolist())
            uniq.append(float(cnt_on[0] / cnt_on.sum()))
            if r["cell"] in dn and a != "DNase-seq":
                g = dn[r["cell"]][ok]
                row = []
                for gv in (False, True):
                    m = g == gv
                    ca = np.bincount(b[m], minlength=len(EDGES) - 1).astype(float)
                    co = np.bincount(b[m & M[i]], minlength=len(EDGES) - 1).astype(float)
                    row.append([(co / np.maximum(ca, 1)).tolist(), ca.tolist()])
                gate.append(row)
        # how well does "share of other cells" alone rank this cell's enriched windows
        out["assays"][a] = {"n": n, "spread": np.median(spread, 0).tolist(),
                            "p_enriched": np.median(pen, 0).tolist(), "unique": float(np.median(uniq)),
                            "n_gate": len(gate),
                            "gate_off": np.median([g[0][0] for g in gate], 0).tolist() if gate else None,
                            "gate_on": np.median([g[1][0] for g in gate], 0).tolist() if gate else None,
                            "gate_off_n": np.median([g[0][1] for g in gate], 0).tolist() if gate else None,
                            "gate_on_n": np.median([g[1][1] for g in gate], 0).tolist() if gate else None,
                            "occupancy_hist": np.bincount(tot, minlength=n + 1).tolist()}
        print(a, n, np.round(out["assays"][a]["spread"], 2), flush=True)
    C.dump("occ.json", out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
