"""Rebuild index.html from deck_src.html (the paper-arc build pattern of the prezit skill).

The EIC dataset deck: what we built, how we processed it, how it differs from the challenge's
published tracks, why we did not use those tracks, and how we know the job is good and fair.
Every number on a slide is read here from a result file and embedded as DATA; none is typed into
the deck. The build records the sha256 of every file it read in the deck-sources manifest, so
`crux deck --verify index.html` proves the deck is current.

Inputs (vault-relative):
  results/t434/eic_dataset/dataset_size.json          size of the tables (size.py on Fir)
  results/t434/eic_complete/CENSUS.tsv                 the challenge's 363 tracks and what we hold
  results/t434/eic_complete/ALLOWED_CHANGES.tsv        status of the rows still building
  results/t434/eic_audit/chip_readset_vs_encode.tsv    our usable fragments against ENCODE4's (ChIP)
  results/t434/eic_audit/accessibility_readset_vs_encode.tsv   the same, DNase-seq and ATAC-seq
  results/t434/eic_audit/fraglen_vs_encode.tsv         our fragment length against ENCODE4 and ENCODE3
  results/t434/dnase_recovery/STATE.md                 the read-for-read table of 2026-12-21
  results/t434/eic_verify/full_pass_final.tsv          one row per track on the final tables, our counts against the published track
  results/t434/eic_encode3/verify_e3_vs_e4.tsv         the 92 histone tracks with ENCODE4 and with ENCODE3 fragment lengths
  results/t434/eic_dataset/drop_arms.txt               the 45 ablation rows not in the final tables
  results/t434/eic_verify/pilot.decoy.tsv              the decoy control of the identity test
  results/t434/eic_verify/pilot.nibi_blind_se.tsv      blind rows against the organizers' single-end truth

    python build_deck.py        (any Python 3; no third-party package)
"""
import csv, hashlib, io, json, pathlib, re, statistics

HERE = pathlib.Path(__file__).resolve().parent
VAULT = HERE.parents[1]
READ = []
R = "results/t434/"


def text(rel):
    p = VAULT / rel
    if p not in READ:
        READ.append(p)
    return p.read_bytes().decode("utf-8")


def tsv(rel):
    lines = [ln for ln in text(rel).splitlines() if not ln.startswith("#")]
    return list(csv.DictReader(io.StringIO("\n".join(lines)), delimiter="\t"))


def num(x):
    return float(x) if x not in (None, "", "nan", "NaN") else None


def first_int(x):
    """'[123]' or '123' -> 123; '' -> None."""
    m = re.findall(r"\d+", x or "")
    return int(m[0]) if m else None


data = {}

# ---- size of the dataset (CAM terms) and the challenge grid --------------------------------
size = json.loads(text(R + "eic_dataset/dataset_size.json"))
data["size"] = {k: size["by_split"][k] for k in ("train", "val", "blind", "all")}
data["size"]["rows"] = size["rows"]
data["size"]["classes"] = size["assay_types_by_class"]
data["size"]["layers"] = size["rows_by_layer"]
data["size"]["tables"] = size["tables"]
data["size"]["primary_views"] = size["primary_views"]
data["size"]["primary_reads"] = size["primary_view_reads"]
data["size"]["acc"] = size["accessibility_primary"]
data["size"]["evalset"] = size["evalset"]
held = set(size["challenge_tracks_present"])

census = tsv(R + "eic_complete/CENSUS.tsv")
grid = [{"t": r["track"], "s": r["split"], "p": r["pooled_base_present"] == "True" or r["track"] in held,
         "a": r["assay"]} for r in census]
data["grid"] = grid
data["challenge"] = {
    "tracks": len(census),
    "cells": len({r["track"][:3] for r in census}),
    "assays": len({r["track"][3:] for r in census}),
    "by_split": {s: sum(r["split"] == s for r in census) for s in ("train", "val", "blind")},
    "present": sum(g["p"] for g in grid),
}
# ablation rows not in the final tables: 25 restoring from the Nibi tape archive (coordinator
# ruling 2026-12-21, dnase_recovery/STATE.md), 20 recoverable from the same archive, not started
TAPE = {"ENCSR000ENI", "ENCSR000EQB", "ENCSR000FEK", "ENCSR620QNS", "ENCSR731QLJ"}
by_exp = {r["experiment"]: r for r in census}
drop = [ln.strip() for ln in text(R + "eic_dataset/drop_arms.txt").splitlines() if ln.strip()]
pend = {}
for mid in drop:
    e = mid.split(".")[0]
    c = by_exp.get(e, {})
    p = pend.setdefault(e, {"experiment": e, "track": c.get("track", ""), "split": c.get("split", ""),
                            "cell": c.get("cell", "").replace("_", " "), "assay": c.get("assay", ""),
                            "tape": e in TAPE, "arms": []})
    p["arms"].append(mid.split(".", 3)[3])
data["pending"] = sorted(pend.values(), key=lambda p: (not p["tape"], p["track"]))
data["pending_rows"] = {"tape": sum(len(p["arms"]) for p in pend.values() if p["tape"]),
                        "later": sum(len(p["arms"]) for p in pend.values() if not p["tape"])}

# ---- read counts: ours against ENCODE's ------------------------------------------------------
chip = tsv(R + "eic_audit/chip_readset_vs_encode.tsv")
cat = {}
for r in chip:
    cat[r["category"]] = cat.get(r["category"], 0) + 1
data["reads_chip"] = {"n": len(chip), "exact": cat.get("exact", 0), "other": len(chip) - cat.get("exact", 0),
                      "categories": cat}
acc = tsv(R + "eic_audit/accessibility_readset_vs_encode.tsv")
acc_ex, acc_near, acc_none = 0, 0, 0
for r in acc:
    e4 = first_int(r["encode4"])
    if r["match4"] == "True":
        acc_ex += 1
    elif e4 is not None and r["layer"] != "testbed" and abs(int(r["ours"]) - e4) / e4 < 1e-5:
        acc_near += 1
    else:
        acc_none += 1
data["reads_acc"] = {"n": len(acc), "exact": acc_ex, "near": acc_near, "other": acc_none}
st = text(R + "dnase_recovery/STATE.md")
sec = st.split("our alignment against ENCODE's, read for read", 1)[1].split("\n## ", 1)[0]
reps, exact = 0, 0
for ln in sec.splitlines():
    m = re.match(r"\| (ENCSR\w+) \| ([\d /]+) \| ([\d, /]+) \| (same|[\d, /]+) \| ([^|]+)\|", ln)
    if not m:
        continue
    diffs = [d.strip() for d in m.group(5).split("/")]
    reps += len(diffs)
    exact += sum(d == "0" for d in diffs)
    if m.group(4) != "same":
        enc, ours = int(m.group(3).replace(",", "")), int(m.group(4).replace(",", ""))
        data["reads_dnase_off"] = {"by": ours - enc, "of": enc}
data["reads_dnase"] = {"n": reps, "exact": exact}

# ---- fragment length ---------------------------------------------------------------------------
fl = tsv(R + "eic_audit/fraglen_vs_encode.tsv")
uni = [r for r in fl if r["layer"] == "uniform" and r["source"] == "xcor" and num(r["encode4"]) is not None]
d4 = [int(float(r["ours"]) - float(r["encode4"])) for r in uni]
pooled = [r for r in fl if r["layer"] == "uniform" and r["unit"] == "pooled"
          and num(r["encode4"]) is not None and num(r["encode3"]) is not None]
d43 = [int(float(r["encode4"]) - float(r["encode3"])) for r in pooled]
data["fraglen"] = {"ours_minus_e4": d4, "n": len(d4), "exact": sum(d == 0 for d in d4),
                   "within5": sum(abs(d) <= 5 for d in d4),
                   "e4_minus_e3": d43, "n43": len(d43), "differ43": sum(abs(d) > 5 for d in d43)}

# ---- reproduction of the published tracks ----------------------------------------------------
fp = [r for r in tsv(R + "eic_verify/full_pass_final.tsv") if r["route"] in ("counts", "macs2_ours")]
tracks = [{"t": r["track"], "s": r["split"], "c": r["assay_class"],
           "p": round(float(r["pearson"]), 4), "pm": round(float(r["pearson_masked"]), 4),
           "sp": round(float(r["spearman_masked"]), 4),
           "named": r["is_named"] in ("1", "1.0"),
           "ext": num(r["extsize"]), "e3": num(r["fraglen_encode3"]),
           "dep": num(r["depth_reads"])} for r in fp]
data["tracks"] = tracks
med = lambda xs: round(statistics.median(xs), 3)
data["repro"] = {
    "n": len(tracks), "named": sum(t["named"] for t in tracks),
    "p": med([t["p"] for t in tracks]), "pm": med([t["pm"] for t in tracks]),
    "under": sum(t["p"] < 0.8 for t in tracks), "under_m": sum(t["pm"] < 0.8 for t in tracks),
    "mean_ratio": med([float(r["mean_ratio_masked"]) for r in fp]),
}
dn = [t for t in tracks if t["c"] == "accessibility_dnase"]
data["repro"]["dnase"] = {"n": len(dn), "p": med([t["p"] for t in dn]), "pm": med([t["pm"] for t in dn])}
e34 = tsv(R + "eic_encode3/verify_e3_vs_e4.tsv")
fin = {t["t"]: t["p"] for t in tracks}
data["e3"] = {"n": len(e34), "under4": sum(float(r["pearson_e4"]) < 0.8 for r in e34),
              "under3": sum(float(r["pearson_e3"]) < 0.8 for r in e34),
              "under_final": sum(fin[r["track"]] < 0.8 for r in e34),
              "med4": med([float(r["pearson_e4"]) for r in e34]),
              "med_final": med([fin[r["track"]] for r in e34]),
              "up": sum(float(r["pearson_e3"]) > float(r["pearson_e4"]) for r in e34),
              "pts": [[int(float(r["extsize_e4"])), int(float(r["extsize_e3"])), round(float(r["pearson_e4"]), 3),
                       round(fin[r["track"]], 3), r["track"]] for r in e34]}

dec = [r for r in tsv(R + "eic_verify/pilot.decoy.tsv") if r["route"] == "counts" and r["vs"] == "published"]
pairs = {}
for r in dec:
    pub = r.get("published_track") or r["track"]
    e = pairs.setdefault(pub, {"t": pub, "own": None, "dec": []})
    if r["track"] == pub:
        e["own"] = round(float(r["pearson_masked"]), 3)
    else:
        e["dec"].append(round(float(r["pearson_masked"]), 3))
data["decoy"] = sorted(pairs.values(), key=lambda e: e["own"])

blind = [r for r in tsv(R + "eic_verify/pilot.nibi_blind_se.tsv") if r["vs"] == "published"]
data["blind"] = [{"t": r["track"], "a": r["assay"], "p": round(float(r["pearson"]), 3),
                  "sp": round(float(r["spearman"]), 3), "ex": round(float(r["exact_frac"]), 4),
                  "mo": r["mean_ours"], "mp": r["mean_pub"]} for r in blind]

# ---- manifest and output -----------------------------------------------------------------------
src_path = HERE / "deck_src.html"
for p in (pathlib.Path(__file__).resolve(), src_path):
    if p not in READ:
        READ.append(p)
sources = {p.relative_to(VAULT).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest() for p in READ}
src = src_path.read_bytes().decode("utf-8")
assert src.count("__DATA__") == 1 and src.count("__SOURCES__") == 1
out = src.replace("__SOURCES__", json.dumps(sources, sort_keys=True))
out = out.replace("__DATA__", json.dumps(data, separators=(",", ":")))
(HERE / "index.html").write_bytes(out.encode("utf-8"))
print(f"wrote {HERE / 'index.html'}: {len(sources)} source file(s)")
print(json.dumps({k: v for k, v in data.items() if k not in ("grid", "tracks", "decoy", "blind")}, indent=1)[:3000])
