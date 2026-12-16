"""Reduce Max's per-experiment date tables to the small counts the deck draws.

Reads (outside the repo; never copied in):
  <R3DATA>/dates_measurement_dates.tsv      one row per experiment of the pool before the cap
  <R3DATA>/chipatlas_states.tsv             one row per ChIP-Atlas cell state
  <R3DATA>/time_by_assay_year.tsv           ChIP-Atlas experiments per assay and year
  <R3DATA>/time_by_assay_year_states.tsv    ChIP-Atlas states (2+ marks) per assay and year
Writes:
  data/split_reduction.json                 every count the split figures use (under 200 KB)

The logic repeats evidence/scripts/vision_check.py (ENCODE + EpiATLAS) and
evidence/scripts/time_split_chipatlas.py (ChIP-Atlas). build_deck.py asserts that this
reduction reproduces the VISION.md tables.

    python reduce.py [R3DATA]
"""
import json, pathlib, sys
import pandas as pd

HERE = pathlib.Path(__file__).resolve().parent
D = pathlib.Path(sys.argv[1] if len(sys.argv) > 1 else
                 "/private/tmp/claude-501/s/873877945596/scratchpad/findings/R3/data")
T1, T2 = pd.Timestamp("2018-07-12"), pd.Timestamp("2020-01-01")
ASSAYS = ["DNase-seq", "ATAC-seq", "H3K4me1", "H3K4me3", "H3K27ac", "H3K27me3", "H3K36me3",
          "H3K9me3", "CTCF", "H3K4me2", "H3K9ac", "H4K20me1", "H3K79me2", "H2AFZ", "POLR2A",
          "control"]
BANDS = ["train", "validation", "test"]

m = pd.read_csv(D / "dates_measurement_dates.tsv", sep="\t", low_memory=False)
assert set(m.assay) == set(ASSAYS)
out = {"pool_rows": int(len(m)), "pool_dated": int(m.date.notna().sum()),
       "pool_undated": int(m.date.isna().sum()),
       "capped_flagged": int(m.in_epi4d.sum()),
       "capped_dated": int((m.in_epi4d & m.date.notna()).sum())}
m["depth_reads"] = pd.to_numeric(m.depth_reads, errors="coerce")
m["read_length"] = pd.to_numeric(m.read_length, errors="coerce")
d = m[m.date.notna()].copy()
d["date"] = pd.to_datetime(d.date)
d["band"] = "train"
d.loc[d.date >= T1, "band"] = "validation"
d.loc[d.date >= T2, "band"] = "test"
out["last_date"] = {s: str(x.date.max().date()) for s, x in d.groupby("source")}


def cam(x):
    return {"c": int(x.cell_key.nunique()), "a": int(x[x.assay != "control"].assay.nunique()),
            "m": int(len(x))}


def reduce_set(s):
    r = {"n": int(len(s)), "size": {}, "assay": {}, "shift": {}, "strata": {}}
    parts = {b: s[s.band == b] for b in BANDS}
    for b, x in parts.items():
        r["size"][b] = cam(x)
        r["shift"][b] = {
            "pe": round(100 * float((x.layout == "PE").mean()), 1),
            "short": round(100 * float((x.read_length.dropna() <= 36).mean()), 1),
            "depth": round(float(x.depth_reads.median()) / 1e6, 1),
            "encode": int((x.source == "ENCODE").sum()),
            "epiatlas": int((x.source == "EpiATLAS").sum())}
    r["assay"] = {a: [int((parts[b].assay == a).sum()) for b in BANDS] for a in ASSAYS}
    tr = parts["train"]
    trc, trp = set(tr.cell_key), set(zip(tr.cell_key, tr.assay))
    for b in ("validation", "test"):
        nc = parts[b][parts[b].assay != "control"]
        new = nc[~nc.cell_key.isin(trc)]
        kn = nc[nc.cell_key.isin(trc)]
        rep = kn[[p in trp for p in zip(kn.cell_key, kn.assay)]]
        r["strata"][b] = {"tracks": int(len(nc)), "new_cell": int(len(new)),
                          "new_cell_types": int(new.cell_key.nunique()),
                          "new_assay": int(len(kn) - len(rep)), "repeat": int(len(rep)),
                          "controls": int(len(parts[b]) - len(nc))}
    # cell types on each side of each boundary
    r["boundary"] = {}
    for name, t in (("t1", T1), ("t2", T2)):
        pre, post = set(s[s.date < t].cell_key), set(s[s.date >= t].cell_key)
        both = pre & post
        r["boundary"][name] = {"before_only": len(pre - post), "both": len(both),
                               "after_only": len(post - pre),
                               "both_meas_after": int(((s.date >= t) & s.cell_key.isin(both)).sum()),
                               "meas_after": int((s.date >= t).sum())}
    # which bands each cell type has tracks in
    pat = s.groupby("cell_key").band.agg(lambda v: "".join(
        "1" if b in set(v) else "0" for b in BANDS)).value_counts()
    r["membership"] = {k: int(v) for k, v in pat.items()}
    r["cell_types"] = int(s.cell_key.nunique())
    # measurements per year and source
    yr = s.assign(y=s.date.dt.year).groupby(["y", "source"]).size().unstack(fill_value=0)
    r["by_year"] = [{"y": int(y), "encode": int(row.get("ENCODE", 0)),
                     "epiatlas": int(row.get("EpiATLAS", 0))} for y, row in yr.iterrows()]
    # the two partial years, cut at the boundary
    y18 = s[s.date.dt.year == 2018]
    r["y2018_before"] = int((y18.date < T1).sum())
    r["y2018_after"] = int((y18.date >= T1).sum())
    return r


out["pool"] = reduce_set(d)
out["capped"] = reduce_set(d[d.in_epi4d])

# ---- ChIP-Atlas ------------------------------------------------------------------
OL = "ChIP-Atlas: other labs (GEO, ENA/DDBJ)"
ca = {"assay_2020": {}}
for f, key in (("time_by_assay_year.tsv", "exp"), ("time_by_assay_year_states.tsv", "states")):
    b = pd.read_csv(D / f, sep="\t")
    g = b[b.year >= 2020].groupby("assay")[OL].sum()
    for a in ASSAYS:
        ca["assay_2020"].setdefault(a, {})[key] = int(g.get(a, 0))
s = pd.read_csv(D / "chipatlas_states.tsv", sep="\t", low_memory=False)
enc = {"PRJNA63443", "PRJNA34535", "PRJNA63447", "PRJNA30709", "PRJNA63441"}
s["first"] = pd.to_datetime(s["first"])
nb = s[(~s.single_cell) & (~s.study.isin(enc)) & (s.assays >= 3)]
ca["states3_total"] = int(len(nb))
ca["states3_undated"] = int(nb["first"].isna().sum())
x = nb[nb["first"].notna()]
band = pd.Series("train", index=x.index)
band[x["first"] >= T1] = "validation"
band[x["first"] >= T2] = "test"
ca["bands"] = {b: {"states": int((band == b).sum()),
                   "experiments": int(x[band == b].experiments.sum())} for b in BANDS}
yr = x.assign(y=x["first"].dt.year).groupby("y").agg(states=("state", "size"),
                                                     experiments=("experiments", "sum"))
ca["by_year"] = [{"y": int(y), "states": int(r.states), "experiments": int(r.experiments)}
                 for y, r in yr.iterrows()]
y18 = x[x["first"].dt.year == 2018]
ca["y2018_before"] = int((y18["first"] < T1).sum())
ca["y2018_after"] = int((y18["first"] >= T1).sum())
out["chipatlas"] = ca

(HERE / "data").mkdir(exist_ok=True)
p = HERE / "data" / "split_reduction.json"
p.write_text(json.dumps(out, indent=1, sort_keys=True) + "\n", encoding="utf-8")
print(f"wrote {p} ({p.stat().st_size} bytes)")
