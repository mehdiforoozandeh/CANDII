"""Rebuild index.html from deck_src.html (the paper-arc build pattern of the prezit skill).

Every number on a slide is read here and embedded as DATA; none is typed into the deck.
  arch.json                  written by arch_probe.py from the built model and the code constants
  sources/                   written by snapshot.py: result files of two lead branches, the
                             leaderboard rows (outside the vault), the run-state files
  results/t434/...           report files of this branch
A number that a report states only in prose comes through Q(file, quote, value): the build fails
when the quote is no longer in the file. The build records the sha256 of every file it read in the
deck-sources manifest, so `crux deck --verify index.html` can prove that the deck is current.

    python build_deck.py        (any Python 3; no third-party package)
"""
import csv, hashlib, io, json, pathlib, re

HERE = pathlib.Path(__file__).resolve().parent
VAULT = HERE.parents[1]
READ = []


def text(rel):
    p = VAULT / rel
    if p not in READ:
        READ.append(p)
    return p.read_bytes().decode("utf-8")


def Q(rel, quote, value):
    """`value` as it stands inside `quote`, which must stand in the file."""
    assert quote in text(rel), f"{rel}: quote is gone: {quote!r}"
    assert str(value) in quote, f"{value!r} not in {quote!r}"
    return str(value)


S = "presentations/t434-minicandi-architecture/"
BF, DG = S + "sources/blendfix_RESULT.md", S + "sources/diagnosis_RESULT.md"
DEC, LOG, STATE = (S + f"sources/longrun_{n}.md" for n in ("DECISIONS", "LOG", "STATE"))
RISK, MAXC, BOARDS = "results/t434/BLIND_RISK_CHECKS.md", "results/t434/MAX_RECIPE_COMPARISON.md", "results/t434/boards/BOARDS.md"

A = json.loads(text(S + "arch.json"))
K, P = A["const"], A["pipeline"]
LB = json.loads(text(S + "sources/leaderboard_rows.json"))
RCP = json.loads(text("results/t434/recipe/recipe_v1.json"))
GW = {r["arm"]: r for r in csv.DictReader(io.StringIO(text(S + "sources/blendfix_gw_board.tsv")), delimiter="\t")}
assert K["steps"] * K["batch_size"] == K["windows_seen"] and A["params_total"] == sum(b["params"] for b in A["blocks"])
assert P["validation_branch_has_cap"] is False and P["fusion_weight_in_code"] == RCP["cross_cell"]["weight"]

CAND, NONE = "mean-matched 0.25, run-type cap, training-fitted", "mean-matched 0.25, run-type cap, no shrinkage"
PLAIN = "plain blend 0.25, run-type cap, training-fitted"
ARMS = [("Model alone, uniform tag cap, training-fitted shrinkage", "model alone, uniform cap, training-fitted factors (diagnosis lead)", "model"),
        ("Model alone, uniform tag cap, no shrinkage", "model alone, uniform cap, no shrinkage (diagnosis lead)", "model"),
        ("Plain blend, run-type tag cap, training-fitted shrinkage", PLAIN, "plain"),
        ("Candidate: mean-matched blend, run-type tag cap, training-fitted shrinkage", CAND, "cand"),
        ("Candidate without shrinkage", NONE, "cand")]
gw = [{"label": lab, "kind": kind, "board": float(GW[a]["board"]), "rank": int(GW[a]["rank"]),
       "rival": float(GW[a]["rival"]), "rival_name": GW[a]["best_rival"].split("_")[0]} for lab, a, kind in ARMS]
assert GW[CAND]["vs"] == PLAIN and all(int(GW[a]["rank"]) == 1 for a in (CAND, NONE))
assert abs(float(GW[CAND]["diff"])) < 2 * float(GW[CAND]["se"]), "slide (a) says: not statistically significant"

# --- the imputation-correction-calibration board ----------------------------------------------
rows, OURS, REF = LB["icc_rows"], "miniCANDI-ensemble3", "miniCANDI"
NAMES = {"r_spec": "specific correlation", "count_crps": "count CRPS", "correction_crps_model": "correction CRPS",
         "pit_deviation_pooled": "PIT deviation, pooled", "pit_deviation_worst_stratum": "PIT deviation, worst stratum",
         "predicted_over_replicate_variance": "predicted over replicate variance (ideal: at least 1)",
         "specific_variance_recovered_above_noise": "specific variance recovered above noise",
         "count_crps_skill_vs_position_average": "count CRPS skill against the position average",
         "correction_gap_closed_vs_depth_only_never_trained": "correction gap closed over depth-only scaling, never-trained pairs",
         "subset_pairs_gap_closed": "gap closed on read-subset pairs",
         "depth_law_abs_log2_error_never_trained": "absolute log2 error of the depth law, never-trained pairs"}
rivals = {m: r for m, r in rows.items() if r["kind"] == "rival"}
icc = []
for md in LB["icc_schema_metrics"]:
    if md["role"] != "headline":
        continue
    k, d = md["key"], md["direction"]
    val = (lambda x: min(x, 1.0)) if d == "ge1" else (lambda x: x)
    sign = -1.0 if d == "lower" else 1.0
    ours = rows[OURS]["metrics"][k]["mean"]
    ok = {m: r for m, r in rivals.items()
          if not (md.get("counts_when") and (r.get("capabilities") or {}).get(md["counts_when"]) is False)}
    floor = 2 * rows[REF]["metrics"][k]["sd"]
    row = {"name": NAMES[k], "axis": md["axis"], "dir": d, "ours": ours, "floor": floor, "dec": md["decimals"]}
    if ok:
        best = max(ok, key=lambda m: sign * val(ok[m]["metrics"][k]["mean"]))
        rv = ok[best]["metrics"][k]["mean"]
        gap = sign * (val(ours) - val(rv))
        row.update(rival=rv, rival_name=best, verdict="leads" if gap > floor else "trails" if gap < -floor else "tie")
        row["by_construction"] = md["axis"] == "correction"      # a rival does not correct: its cell is the reference
    else:
        row.update(rival=None, rival_name="", verdict="no rival counts", by_construction=True)
    for c in md.get("companions", []):
        row.setdefault("split", []).append(rows[OURS]["metrics"][c]["mean"])
        if ok:
            row.setdefault("rival_split", []).append(ok[best]["metrics"][c]["mean"])
    icc.append(row)
n_trails = sum(r["verdict"] == "trails" for r in icc)

fac = "are 0.617 (sharp active), 0.490 (broad active), 0.341 (repressive), 0.740 (accessibility)"
cap = ("**Run-type cap**: rendering at no more than 30 million tags for single-end and mixed ChIP-seq, 60 million for "
       "paired-end ChIP-seq, 50 million for accessibility")
capev = "42 of 57 deep single-end training tracks sit at 30.0 M; 3 of 3 readable paired-end training tracks sit at 60.0 M"
ns = "the squared error was lower in 29 of 45 left-out training libraries, but the mean log ratio was +0.024"
scale = "the scale had a median of 1.17 (range 0.72 to 2.32; above 1 in 35)"
M = 1_000_000
num = {  # numbers the figures and animations draw (render code formats them)
    "share": float(Q(BF, "**Model share**: 0.25.", "0.25")),
    "factors": {"sharp active": float(Q(BF, fac, "0.617")), "broad active": float(Q(BF, fac, "0.490")),
                "repressive": float(Q(BF, fac, "0.341")), "accessibility": float(Q(BF, fac, "0.740"))},
    "cap_se": int(Q(BF, cap, "30")), "cap_pe_tags": int(Q(BF, cap, "60")), "cap_acc": int(Q(BF, cap, "50")),
    "cap_blind": {k: v // M for k, v in P["blind_recorded_cap_tags"].items()}, "cap_corrected": {k: v // M for k, v in P["corrected_tags"].items()},
    "blind_acc_window": P["blind_acc_window_bp"], "n_exp": int(Q(BF, "45 validation experiments, 11 entries", "45")),
    "n_entries": int(Q(BF, "45 validation experiments, 11 entries", "11")),
    "n_measures_val": 8, "n_measures_blind": 9, "n_blind": int(Q(MAXC, "51 blind experiments, the 25 published entries", "51")),
    "n_blind_pub": int(Q(MAXC, "51 blind experiments, the 25 published entries", "25")),
    "noise": float(Q(BF, "Board noise from resampling chromosomes is about 0.005", "0.005")),
    "icc_pos": LB["icc_position_ensemble3"], "icc_rows": len(rows), "icc_rivals": len(rivals),
    "icc_regions": int(Q(BOARDS, "256 regions", "256")), "icc_targets": int(Q(BOARDS, "41 imputation targets", "41")),
}
Q(RISK, "The blind collect ranks nine measures", "nine"); Q(RISK, "The eight-measure rule exists only on the validation board", "eight")
frozen_ceils = sum(v is not None for v in RCP["cap"]["values"].values())

t = {
    "params": f"{A['params_total']:,}", "width": A["width"], "res": K["res_bp"], "context_bins": f"{K['context_bins']:,}",
    "window_kb": f"{K['context_bp'] / 1000:g}", "assays": K["assays"], "batch": K["batch_size"], "lr": f"{K['lr']:g}",
    "wd": f"{K['weight_decay']:g}", "warmup": f"{K['warmup_steps']:,}", "lr_floor": f"{100 * K['lr_floor']:g}%",
    "clip": f"{K['grad_clip']:g}", "windows_seen": f"{K['windows_seen']:,}", "steps": f"{K['steps']:,}",
    "pearson_batches": K["pearson_batches"], "n_seeds": len(RCP["seeds"]),
    "n_train_lib": Q(STATE, "190 fitted, 47 left out of 237 training libraries", "237"),
    "share": f"{num['share']:g}", "frozen_share": f"{RCP['cross_cell']['weight']:g}", "frozen_ceils": frozen_ceils,
    "n_refit": {"Eleven": 11}[Q(BF, "Eleven of 43 validation ridges", "Eleven")], "n_val_pred": Q(BF, "Eleven of 43 validation ridges", "43"),
    "scale_med": Q(BF, scale, "1.17"), "scale_lo": Q(BF, scale, "0.72"), "scale_hi": Q(BF, scale, "2.32"),
    "cap_se": num["cap_se"], "cap_acc": num["cap_acc"], "cap_se_at": Q(DG, capev, "42"), "cap_se_n": Q(DG, capev, "57"),
    "cap_blind_chip": num["cap_blind"]["chip"], "cap_blind_acc": num["cap_blind"]["atac"],
    "noise": f"{num['noise']:g}", "n_exp": num["n_exp"], "n_entries": num["n_entries"],
    "n_measures_val": num["n_measures_val"], "n_measures_blind": num["n_measures_blind"],
    "n_blind": num["n_blind"], "n_blind_pub": num["n_blind_pub"],
    "gw_cand": f"{float(GW[CAND]['board']):.4f}", "gw_none": f"{float(GW[NONE]['board']):.4f}",
    "gw_diff": f"{float(GW[CAND]['diff']):+.3f}", "gw_se": f"{float(GW[CAND]['se']):.3f}",
    "gw_rep_cand": f"{float(GW[CAND]['repressive']):.3f}", "gw_rep_none": f"{float(GW[NONE]['repressive']):.3f}",
    "icc_pos": num["icc_pos"], "icc_rows": num["icc_rows"], "icc_trails": n_trails, "icc_headline": len(icc),
    "icc_regions": num["icc_regions"], "icc_targets": num["icc_targets"],
    "ns_better": Q(BF, ns, "29"), "ns_n": Q(BF, ns, "45"), "ns_log": Q(BF, ns, "+0.024"),
    "pe_proxies": Q(BF, "from 3 to about 20", "3"), "pe_after": Q(BF, "from 3 to about 20", "20"),
    "pe_left": Q(BF, "the 17 other non-single-end training libraries", "17"),
    "pe_cost": Q(BF, "about 130 CPU-h, training included", "130"),
    "cs_missing": Q(BF, "8 of 43 validation experiments lack the core-space ridge", "8"),
    "ridge_low": Q(BF, "median of 0.85 on 85 single-end targets", "0.85"),
    "share_train_best": Q(LOG, "best share 0.375, flat from 0 to 0.5", "0.375"),
    "share_flat_hi": Q(LOG, "best share 0.375, flat from 0 to 0.5", "0.5"),
    "cor_chip": num["cap_corrected"]["chip"], "cor_acc": num["cap_corrected"]["atac"],
    "dnase_gain": Q(LOG, "improve the validation board mean by 0.0076", "0.0076"),
    "coarse_kb": Q(LOG, "5 kb correlation on repressive marks rose by 0.065", "5"),
    "coarse_gain": Q(LOG, "5 kb correlation on repressive marks rose by 0.065", "0.065"),
    "coarse_step": f"{int(Q(DEC, 'timed out at step 16372', '16372')):,}",
}
Q(BF, "Only three clean paired-end proxies exist", "three"); Q(BF, "better on all three paired-end proxies", "three")
Q(LOG, "the blind set has 0 such experiments", "0"); Q(LOG, "the two model-predicted experiments improve the validation board mean", "two")
assert int(GW[CAND]["n_scored"]) == int(t["n_val_pred"])
Q(BF, "It came from one defective input library", "one"); Q(BF, "never lost to the model alone on the three paired-end proxies", "three"); Q(DG, "0.52 times the observed count on validation and 0.45 times", "0.52")
Q(STATE, "Blind registration, entry and collect WAIT for the leads", "WAIT")
t = {k: str(v) for k, v in t.items()}

src_path = HERE / "deck_src.html"
src = src_path.read_bytes().decode("utf-8")
used = set(re.findall(r'data-k="([^"]+)"', src))
assert used <= set(t), f"deck_src.html asks for unknown numbers: {sorted(used - set(t))}"
READ += [HERE / n for n in ("build_deck.py", "arch_probe.py", "snapshot.py")] + [src_path]
sources = {p.relative_to(VAULT).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest() for p in dict.fromkeys(READ)}
arch = {k: A[k] for k in ("params_total", "width", "chans", "n_levels", "blocks", "shapes", "out_shapes", "in_shapes", "const", "tracks")}
arch["pipeline"] = {k: P[k] for k in ("g_bp", "stride_bins", "ridge", "acc_d", "mark_groups")}
data = {"t": {k: t[k] for k in sorted(used)}, "a": arch, "num": num, "gw": gw, "icc": icc}
assert src.count("__DATA__") == 1 and src.count("__SOURCES__") == 1
out = src.replace("__SOURCES__", json.dumps(sources, sort_keys=True))
out = out.replace("__DATA__", json.dumps(data, separators=(",", ":"), ensure_ascii=False).replace("</", "<\\/"))
(HERE / "index.html").write_bytes(out.encode("utf-8"))
print(f"wrote {HERE / 'index.html'}: {len(out.encode('utf-8')):,} bytes, {len(sources)} source files, {len(used)} numbers")
for k in sorted(used):
    print(f"  {k:18s} {t[k]}")
for r in icc:
    print(f"  icc {r['name'][:50]:50s} ours {r['ours']:.4f} rival {r['rival']} {r['rival_name']} floor {r['floor']:.4f} {r['verdict']}")
