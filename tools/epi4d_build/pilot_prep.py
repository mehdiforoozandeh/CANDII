"""Pilot step P, preparation (run on a login node with network): resolve d and the pipeline check of every pilot
track, then write one job list per conversion cluster.

usage: pilot_prep.py PILOT_DRAW.tsv BUILD_LIST.tsv OUTDIR [--d-table PATH]

d: the d table row of the track (d_recipe, d_route, d_reason) when present; else route C now, with d_reason
"pilot: no route B result yet". A control takes the d of its ChIP experiment (ruling 30; column d_from_chip_srx),
from the d table or by route C of that experiment. Pipeline check (agent row aw): the ChIP-Atlas log of the track
names bwa-mem2 or MACS3 -> the track is listed, not converted. Tracks alternate Fir, Solar in draw order."""
import argparse
import os
import re
import sys

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import route_c as RC  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("draw"); ap.add_argument("build_list"); ap.add_argument("outdir"); ap.add_argument("--d-table", default="")
a = ap.parse_args()
P = pd.read_csv(a.draw, sep="\t")
B = pd.read_csv(a.build_list, sep="\t").set_index("srx")
DT = pd.read_csv(a.d_table, sep="\t", dtype={"srx": str}).drop_duplicates("srx").set_index("srx") if a.d_table and os.path.exists(a.d_table) else None
lay = {"SINGLE": "SE", "PAIRED": "PE"}


def d_of(srx):
    dcol = "d" if DT is not None and "d" in DT.columns else "d_recipe"     # streams table: d; check tables: d_recipe
    if DT is not None and srx in DT.index and pd.notna(DT.loc[srx].get(dcol)) and str(DT.loc[srx].get(dcol)) != "":
        r = DT.loc[srx]
        return int(round(float(r[dcol]))), str(r.get("d_route", "B")), str(r.get("d_reason", ""))
    b = B.loc[srx]
    c = RC.route_c(srx, b.assay, b.layout, int(b.read_length_listed))
    return c["d"], "C", f"pilot: no route B result yet ({c['d_rule']}, MACS2 d {c['macs_d']})"


rows = []
for i, r in enumerate(P.itertuples()):
    txt, err = RC._get(RC.LOG.format(s=r.srx))
    v2 = bool(txt and re.search(r"bwa-mem2|macs3", txt, re.I))
    src = r.srx
    if r.assay == "control":
        src = r.d_from_chip_srx if isinstance(r.d_from_chip_srx, str) and r.d_from_chip_srx else None
    if src is None:
        d, route, reason = 0, "none", "control without a ChIP experiment"
    else:
        d, route, reason = d_of(src)
    rows.append(dict(srx=r.srx, assay=r.assay, layout=lay[r.layout], read_length=int(r.read_length_listed), d=d,
                     d_route=route, d_reason=reason, d_source_srx=src or "", log_ok=int(txt is not None), v2=int(v2),
                     cluster=("fir", "solar")[i % 2]))
O = pd.DataFrame(rows)
os.makedirs(a.outdir, exist_ok=True)
O.to_csv(f"{a.outdir}/pilot_jobs_all.tsv", sep="\t", index=False)
for c in ("fir", "solar"):
    g = O[(O.cluster == c) & (O.v2 == 0) & (O.d > 0)]
    g[["srx", "assay", "layout", "read_length", "d", "d_route"]].to_csv(f"{a.outdir}/pilot_jobs_{c}.txt", sep=" ",
                                                                      index=False, header=False)
    print(c, len(g), "tracks")
print(O.d_route.value_counts().to_dict(), "v2:", int(O.v2.sum()), "log missing:", int((O.log_ok == 0).sum()))
