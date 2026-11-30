"""Rebuild index.html from deck_src.html by embedding the numbers as DATA (prezit paper arc).

Every number on a slide is read here from a result file under results/t396 (or the plan
file for design constants), never typed into the deck. The build records the sha256 of
every file it read in the deck-sources manifest, so `crux deck --verify` can prove the deck
is current.

Inputs (vault-relative):
  results/t396/legB_spaces/table.tsv, per_assay.tsv     iteration 1, leg B (three score spaces)
  results/t396/legA_covariance/table.tsv                iteration 1, leg A (calibration)
  results/t396/dedup_1bp/mechanism.tsv                  iteration 1, dedup at 1 bp
  results/t396/dedup_cap/table.tsv                      iteration 1, dedup cap on EIC pairs
  results/t396/sepe_cap/table.tsv                       iteration 1, SE/PE cap on EIC PE parents
  results/t396/pe_depth/summary.tsv                     iteration 1, what log2_depth counts
  results/t396/cf_caps/table.tsv, q_sensitivity.tsv, per_track.tsv   iteration 2, caps on controlled pairs
  results/t396/cf_follow/per_track.tsv, CF_FOLLOW.md    iteration 2, follow test
  results/t396/factorial/parity.tsv, PROBE.md, train_jobs.tsv        iteration 2, the fair 2x2
  results/t396/factorial_quick/QUICK.md                 iteration 2, the interim 2x2 (40,000 windows)
  results/t396/factorial_quick/table.tsv                OPTIONAL: the interim score table. When the
                                                        foreman pulls it from Fir and reruns this build,
                                                        the PENDING slide fills itself.
  INSTRUCTIONS/start vs count + dedup/BACKGROUND_AND_PLAN.md   design constant (iteration-1 windows)

    python build_deck.py            # run from anywhere; VAULT = two levels up
"""
import csv, hashlib, io, json, pathlib, re

HERE = pathlib.Path(__file__).resolve().parent
VAULT = HERE.parent.parent
T = "results/t396/"
read = []


def _open(rel):
    p = VAULT / rel
    if p not in read:
        read.append(p)
    return p.read_bytes().decode("utf-8")


def tsv(rel):
    return list(csv.DictReader(io.StringIO(_open(rel)), delimiter="\t"))


def text(rel):
    return _open(rel)


def one(rows, **kw):
    hit = [r for r in rows if all(r.get(k) == v for k, v in kw.items())]
    assert len(hit) == 1, (kw, len(hit))
    return hit[0]


def f(x):
    return float(x)


def seeds(s, sep=","):
    """'0:0.42,1:0.33' or 'seed0:1.2;seed1:1.3' -> [0.42, 0.33]"""
    return [float(t.split(":")[1]) for t in s.split(sep)]


def regex(rel, pat):
    m = re.search(pat, text(rel))
    assert m, (rel, pat)
    return m.group(1)


data = {}

# ---- design constants ---------------------------------------------------------------
PLAN = "INSTRUCTIONS/start vs count + dedup/BACKGROUND_AND_PLAN.md"
data["design"] = {
    "it1_windows": int(regex(PLAN, r"the same windows \(([\d,]+)\)").replace(",", "")),
    "full_windows": int(regex(T + "factorial/PROBE.md", r"The full run is ([\d,]+) windows").replace(",", "")),
    "quick_windows": int(regex(T + "factorial_quick/QUICK.md", r"Windows: ([\d,]+)").replace(",", "")),
    "rc_follow_windows": int(regex(T + "cf_follow/CF_FOLLOW.md", r"seeds 0-2, ([\d,]+) windows, the final recipe").replace(",", "")),
}

# ---- iteration 1, leg B -------------------------------------------------------------
B = tsv(T + "legB_spaces/table.tsv")
legB = {}
for space, key in (("overlap_count", "count"), ("sum_1kb_count", "kb"), ("start_sum", "start")):
    legB[key] = {}
    for model in ("reference", "read_start"):
        kw = dict(space=space, model=model, regions="all", macro="scorable")
        if space == "start_sum" and model == "reference":
            kw["n_iter"] = "50"
        r = one(B, **kw)
        legB[key][model] = {"v": f(r["skill"]), "seeds": seeds(r["per_seed"]),
                            "range": f(r["seed_range"]), "floor": f(r["floor"])}
legB["n_assays"] = int(one(B, space="overlap_count", model="reference", regions="all", macro="scorable")["n_assays"])
legB["n_assays_all"] = int(one(B, space="overlap_count", model="reference", regions="all", macro="all_assays")["n_assays"])
PA = tsv(T + "legB_spaces/per_assay.tsv")
k36 = {m: f(one(PA, space="overlap_count", model=m, regions="all", assay="H3K36me3")["skill"])
       for m in ("reference", "read_start")}
legB["k36_share"] = (k36["reference"] - k36["read_start"]) / legB["n_assays"]
data["legB"] = legB

# ---- iteration 1, leg A -------------------------------------------------------------
A = tsv(T + "legA_covariance/table.tsv")
data["legA"] = {}
for v in ("rs_independent", "rs_cov_loo", "ref_stored", "ref_scaled_loo"):
    r = one(A, variant=v, macro="all_assays")
    data["legA"][v] = {"v": f(r["calibration_ratio"]), "range": f(r["seed_range"]),
                       "seeds": seeds(r["per_seed"], ";")}

# ---- iteration 1, dedup at 1 bp -----------------------------------------------------
M = tsv(T + "dedup_1bp/mechanism.tsv")
units = [r for r in M if r["n_units"] == "1"]
data["dedup1bp"] = {
    "units": [{"lab": f"{r['experiment']} {('replicate ' + r['label'][2:]) if r['label'].startswith('br') else 'single replicate'}",
               "removed": 1 - f(r["n_on_lines"]) / f(r["n_off_lines"]),
               "repeated": 1 - f(r["n_off_distinct"]) / f(r["n_off_lines"]),
               "absent": int(r["n_on_absent_from_off"]) + int(r["n_off_absent_from_on"]),
               "equal": r["on_equals_distinct_off"] == "true"} for r in units],
    "n_exp": len({r["experiment"] for r in M}),
    "pooled_rep": [f(r["share_on_repeated_lines"]) for r in M if r["n_units"] == "2"],
}

# ---- iteration 1, caps on EIC pairs (across libraries) ------------------------------
DC = tsv(T + "dedup_cap/table.tsv")
SC = tsv(T + "sepe_cap/table.tsv")


def gap(r):
    return {"v": f(r["gap_closed_vs_depth_scaling"]), "lo": f(r["bootstrap_lo"]),
            "hi": f(r["bootstrap_hi"]), "n": int(r["n_pairs"]),
            "beats": r.get("beats_other_law") == "yes"}


data["eic"] = {
    "dedup_start": gap(one(DC, law="dm_distinct_shared", layer="all", run_type="all", assay_class="all", in_eic="val", scope="top1pct")),
    "dedup_count": gap(one(DC, law="count_saturation", layer="all", run_type="all", assay_class="all", in_eic="val", scope="top1pct")),
    "sepe_start": gap(one(SC, law="thinned_dm_distinct", parent_run_type="paired-ended", run_type="", in_eic="all", scope="top1pct")),
    "sepe_count": gap(one(SC, law="count_saturation", parent_run_type="paired-ended", run_type="", in_eic="all", scope="top1pct")),
}
PD = tsv(T + "pe_depth/summary.tsv")
pe = one(PD, run_type="paired-ended")
data["pe_depth"] = {"pe_rows": int(pe["n_rows_not_blind"]), "pe_lines_eq": int(pe["n_store_lines_eq_depth_reads"]),
                    "pe_ratio2": int(pe["n_ratio_2"])}

# ---- iteration 2, caps on controlled pairs ------------------------------------------
CC = tsv(T + "cf_caps/table.tsv")
data["cf"] = {}
for cov in ("dedup", "run_type"):
    for law, key in (("subsampled_dm_distinct", "start"), ("count_saturation", "count")):
        data["cf"][f"{cov}_{key}"] = gap(one(CC, covariate=cov, shape="loto", assay_group="all", law=law, scope="top1pct"))
QS = tsv(T + "cf_caps/q_sensitivity.tsv")
data["qs"] = {}
for cov in ("dedup", "run_type"):
    data["qs"][cov] = {}
    for law, key in (("subsampled_dm_distinct", "start"), ("count_saturation", "count")):
        pts = [dict(rho=f(r["rho"]), **gap(r)) for r in QS
               if r["covariate"] == cov and r["shape"] == "loto" and r["assay_group"] == "all"
               and r["law"] == law and r["scope"] == "top1pct" and r["rho"] != "fitted"]
        data["qs"][cov][key] = sorted(pts, key=lambda p: p["rho"])
CAPS_MD = T + "cf_caps/CF_CAPS.md"
data["bands"] = {
    "dedup": [float(x) for x in re.search(r"Thus rho = ([\d.]+) to ([\d.]+) is the most plausible band,", text(CAPS_MD)).groups()],
    "run_type": [float(x) for x in re.search(r"Thus rho = ([\d.]+) to ([\d.]+) is the most plausible band for the 6 histone", text(CAPS_MD)).groups()],
}
CT = tsv(T + "cf_caps/per_track.tsv")
tracks = {}
for r in CT:
    if r["shape"] == "loto" and r["scope"] == "top1pct" and r["q_origin"] == "fitted" and \
            r["law"] in ("subsampled_dm_distinct", "count_saturation"):
        k = (r["experiment"], r["assay"])
        tracks.setdefault(k, {})[f"{r['covariate']}_{'start' if r['law'] != 'count_saturation' else 'count'}"] = \
            f(r["gap_closed_vs_depth_scaling"])
data["cf_tracks"] = [{"exp": k[0], "assay": k[1], **v} for k, v in sorted(tracks.items(), key=lambda kv: kv[0][1])]

# ---- iteration 2, follow test -------------------------------------------------------
FT = tsv(T + "cf_follow/per_track.tsv")
agg = {}
for r in FT:
    if r["scope"] != "top1pct" or r["space"] != "overlap_count":
        continue
    k = (r["model"], r["covariate"], r["direction"], r["seed"])
    a = agg.setdefault(k, [0.0, 0.0, 0])
    a[0] += f(r["D_source_cov"]); a[1] += f(r["D_target_cov"]); a[2] += 1
follow = []
for model in ("rcp_combo_w2x_unet", "read-start, 80,000 windows (unequal)"):
    for cov in ("dedup", "run_type"):
        for d in ("base_to_variant", "variant_to_base"):
            vals = []
            for s in ("0", "1", "2"):
                a = agg[(model, cov, d, s)]
                assert a[2] == 7
                vals.append((a[0] - a[1]) / a[0])
            follow.append({"model": "rc" if model.startswith("rcp") else "rs", "cov": cov, "dir": d, "seeds": vals})
data["follow"] = follow
data["follow_n_tracks"] = 7

# ---- iteration 2, the fair 2x2 ------------------------------------------------------
PT = tsv(T + "factorial/parity.tsv")
data["parity"] = {
    "params": {r["arm"]: int(r["param_count"]) for r in PT},
    "max_rel": max(f(r["rel_diff_993615"]) for r in PT),
    "all_pass": all(r["status"] == "pass" for r in PT),
    "seeds_same_batches": sum(len({r[f"hash_seed{s}"] for r in PT}) == 1 for s in (0, 1, 2)),
}
TJ = tsv(T + "factorial/train_jobs.tsv")
data["full"] = {"runs": len({(r["arm"], r["lr"], r["seed"]) for r in TJ}),
                "arms": len({r["arm"] for r in TJ}), "lrs": len({r["lr"] for r in TJ}),
                "seeds": len({r["seed"] for r in TJ})}

# interim table: fills only when the foreman has pulled it (same schema as legB table.tsv)
interim = {}
QT = VAULT / (T + "factorial_quick/table.tsv")
if QT.exists():
    for r in tsv(T + "factorial_quick/table.tsv"):
        if r.get("regions") != "all" or r.get("macro") != "scorable":
            continue
        if any(v == "calibrated" for v in r.values()):
            continue
        if r.get("n_iter") not in (None, "", "NA"):
            continue
        key = f"{r['model'].split('__')[0]}|{r['space']}"
        assert key not in interim, f"two rows for {key}: tighten the filter"
        interim[key] = {"v": f(r["skill"]), "floor": f(r["floor"])}
data["interim"] = interim

# ---- v3: the interim 2x2, both copies (GPU slice and CPU) ---------------------------
def interim_copy(rel):
    out = {}
    for r in tsv(rel):
        if r["regions"] != "all" or r["macro"] != "scorable" or r["calibration"] != "native":
            continue
        assert r["n_iter"] in ("", "NA"), r
        k = f"{r['model']}|{r['space']}"
        assert k not in out, k
        out[k] = {"v": f(r["skill"]), "cal": f(r["calibration_ratio"])}
    return out


data["i2"] = {"slice": interim_copy(T + "factorial_quick/table.tsv"),
              "cpu": interim_copy(T + "factorial_quick/cpu_copy/table.tsv")}

# ---- v3: deconvolution check (leg B) ------------------------------------------------
LB = T + "legB_spaces/LEG_B.md"
m = re.search(r"median normalized MSE of ([\d.]+) at (\d+) iterations, against ([\d.]+) for the undeconvolved", text(LB))
assert m, LB
data["deconv"] = {"rl": f(m.group(1)), "n_iter": int(m.group(2)), "raw": f(m.group(3))}

# ---- v3: total ratios of the follow test (top 1%) -----------------------------------
FTT = tsv(T + "cf_follow/table.tsv")
data["follow_tr"] = [{"model": "rc" if r["model"].startswith("rcp") else "rs", "space": r["space"],
                      "cov": r["covariate"], "dir": r["direction"], "tr": f(r["total_ratio"])}
                     for r in FTT if r["scope"] == "top1pct"]
# relative deviance change of the read-start model, dedup, both spaces (7 tracks pooled per seed)
agg2 = {}
for r in FT:
    if r["scope"] != "top1pct" or not r["model"].startswith("read-start") or r["covariate"] != "dedup":
        continue
    a = agg2.setdefault((r["space"], r["direction"], r["seed"]), [0.0, 0.0])
    a[0] += f(r["D_source_cov"]); a[1] += f(r["D_target_cov"])
data["rs_dedup_rel"] = [(a[0] - a[1]) / a[0] for a in agg2.values()]

# ---- v3: pair census (evaluation pairs, held-out split) -----------------------------
PC = [r for r in tsv(T + "pair_census/by_covariate.tsv") if r["source_file"] == "evalset" and r["split"] == "val"]
data["census"] = {k: {"pairs": sum(int(r["n_pairs"]) for r in PC if r["covariate"] == c),
                      "exps": max(int(r["n_experiments"]) for r in PC if r["covariate"] == c)}
                  for k, c in (("dedup", "nodedup"), ("se", "se"))}

# ---- write ---------------------------------------------------------------------------
read += [HERE / "build_deck.py", HERE / "deck_src.html"]
sources = {p.relative_to(VAULT).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest() for p in read}
src = (HERE / "deck_src.html").read_bytes().decode("utf-8")
assert src.count("__DATA__") == 1 and src.count("__SOURCES__") == 1
out = src.replace("__SOURCES__", json.dumps(sources, sort_keys=True))
out = out.replace("__DATA__", json.dumps(data, separators=(",", ":")))
(HERE / "index.html").write_bytes(out.encode("utf-8"))
print(f"wrote {HERE / 'index.html'}: {len(sources)} source file(s); interim cells filled: {len(interim)}")
