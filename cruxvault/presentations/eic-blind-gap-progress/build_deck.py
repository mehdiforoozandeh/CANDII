"""Build index.html from deck_src.html: every number is read here from a result file.

Inputs (vault-relative): results/t406/{STATE_2026-12-11.md, truthmatched/compare_board.tsv,
truthmatched/compare_measures.tsv, iso/iso_summary.tsv, expectedp/val_effects.tsv,
expectedp/val_summary.tsv, moderender/val_decomp.tsv, moderender/val_summary.tsv},
results/t408/summary.json, and copies of sibling-session files under
presentations/eic-blind-gap-progress/sources/ (see sources/ORIGIN.md).

    python build_deck.py
"""
import csv, hashlib, io, json, pathlib, re, statistics as st

HERE = pathlib.Path(__file__).resolve().parent
VAULT = HERE.parent.parent
read = []


def raw(rel):
    p = VAULT / rel
    read.append(p)
    return p.read_bytes().decode("utf-8")


def tsv(rel):
    return list(csv.DictReader(io.StringIO(raw(rel)), delimiter="\t"))


R = "results/t406/"
state = raw(R + "STATE_2026-12-11.md")
first = re.search(r"^1\. (\d+)/(\d+) on both boards.*?gwcorr was ([0-9]+\.[0-9]+)", state, re.M)
board = {(r["board"], r["stat"]): r for r in tsv(R + "truthmatched/compare_board.tsv")}
meas = {(r["board"], r["measure"]): r for r in tsv(R + "truthmatched/compare_measures.tsv")}


def pos(b, arm):
    return int(board[(b, "position_all_published")][arm])


data = {
    "nteams": int(board[("moesm2", "position_all_published")]["n_teams"]),
    "first": {"pos": int(first.group(1)), "gwcorr": float(first.group(3))},
    "pos": {b: {a: pos(b, a) for a in ("fair", "shrink", "tm")} for b in ("moesm2", "moesm4")},
    "gw": {b: {"fair": float(meas[(b, "gwcorr")]["median_value_fair"]),
               "tm": float(meas[(b, "gwcorr")]["median_value_tm"])} for b in ("moesm2", "moesm4")},
    "ranks": {b: [{"m": m, "fair": int(meas[(b, m)]["median_rank_fair"]),
                   "shrink": int(meas[(b, m)]["median_rank_shrink"]),
                   "tm": int(meas[(b, m)]["median_rank_tm"])}
                  for m in ("gwcorr", "gwspear", "mse1obs", "mse", "mseprom", "msegene", "mseenh", "mse1imp")]
              for b in ("moesm2", "moesm4")},
}
iso = {r["key"]: r["value"] for r in tsv(R + "iso/iso_summary.tsv")}
ep = {r["key"]: r["value"] for r in tsv(R + "expectedp/val_summary.tsv")}
md = {r["key"]: r["value"] for r in tsv(R + "moderender/val_summary.tsv")}
epe = {(r["set"], r["measure"]): r for r in tsv(R + "expectedp/val_effects.tsv")}
data["gates"] = {"iso": iso["gate_pefold_fair_iso"], "ep": ep["gate"], "mode": md["gate"],
                 "pefold_n": int(ep["pefold_targets"]), "sparse_n": int(ep["sparse_targets"])}
data["ep"] = {s: {m: {"v": float(epe[(s, m)]["value"]), "lo": float(epe[(s, m)]["boot_lo"]),
                      "hi": float(epe[(s, m)]["boot_hi"])} for m in ("r2_raw", "gwcorr")}
              for s in ("pefold", "sparse")}
data["mode"] = [{"set": r["set"], "arm": r["arm"], "n": int(r["n"]), "r": float(r["median_r"]),
                 "s": float(r["median_s"]), "off": float(r["median_offset"]),
                 "r2": float(r["median_r2_raw"])} for r in tsv(R + "moderender/val_decomp.tsv")]

h = json.loads(raw("results/t408/summary.json"))


def ms(metric, arm):
    v = h["metrics"][metric][arm]
    return {"m": st.mean(v), "sd": st.stdev(v), "n": len(v)}


data["h2h"] = {k: {a: ms(k, a) for a in ("minicandi", "mm_head")} for k in
               ("r_spec", "count_crps_oracle_scaled", "count_crps_scale_error",
                "depth_law_abs_log2_error_never_trained", "predicted_over_replicate_variance")}

C = "presentations/eic-blind-gap-progress/sources/crosscell/cruxvault/results/"


def cmp(rel):
    r = [x for x in tsv(C + rel) if x["set"] == "all"][0]
    return {"n": int(r["n"]), "arm": float(r["median_arm"]), "ctl": float(r["median_control"]),
            "v": float(r["median_delta"]), "lo": float(r["lo95"]), "hi": float(r["hi95"]),
            "up": int(r["n_up"])}


data["xc"] = {"sim_rand_s0": cmp("t411/compare/onto_vs_random_w0.625.tsv"),
              "sim_rand_s1": cmp("t412/compare/s1_ontology_vs_random.tsv"),
              "sim_ctl": cmp("t410/compare/k5_w0.625.tsv"),
              "rand_ctl": cmp("t411/compare/random_w0.625_vs_control.tsv"),
              "none_ctl": cmp("t411/compare/noneigh_w0.625_vs_control.tsv"),
              "noise": cmp("t409/compare/control_s1_sparse.tsv")}

Y = "presentations/eic-blind-gap-progress/sources/synthetic/cruxvault/results/"
rounds = []
for i, f in enumerate([f"t412_v6_r{k}/qc2.json" for k in range(1, 7)] + ["t412_v6_r7/v6_r7/qc2.json"], 1):
    q = json.loads(raw(Y + f))
    hw = q["high_weight"]
    rounds.append({"r": i, "fail": sum(1 for a in hw if not q["assays"][a]["pass"]), "nhw": len(hw),
                   "failing": [a for a in hw if not q["assays"][a]["pass"]]})
data["syn"] = {"rounds": rounds, "bar": int(re.search(r"<=(\d+) of", q["gate"]["gate_rule"]).group(1))}

src_path = HERE / "deck_src.html"
read += [pathlib.Path(__file__).resolve(), src_path]
sources = {p.relative_to(VAULT).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest() for p in read}
src = src_path.read_bytes().decode("utf-8")
assert src.count("__DATA__") == 1 and src.count("__SOURCES__") == 1
out = src.replace("__SOURCES__", json.dumps(sources, sort_keys=True))
out = out.replace("__DATA__", json.dumps(data, separators=(",", ":")))
(HERE / "index.html").write_bytes(out.encode("utf-8"))
print(f"wrote {HERE / 'index.html'}: {len(sources)} source file(s)")
