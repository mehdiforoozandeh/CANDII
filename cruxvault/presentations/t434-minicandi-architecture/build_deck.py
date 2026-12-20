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


def QR(quote, value):
    """`value` as it stands inside `quote`, which must stand in the RUN-STATE REGISTER. That
    register is two files only because it has a size cap: a settled row is moved from the
    decisions in force to the archive without being changed. Quoting the pair means the deck does
    not break when a row is archived, and still breaks if the claim is edited or deleted."""
    assert any(quote in text(f) for f in REGISTER), f"run-state register: quote is gone: {quote!r}"
    assert str(value) in quote, f"{value!r} not in {quote!r}"
    return str(value)


def Q(rel, quote, value):
    """`value` as it stands inside `quote`, which must stand in the file."""
    assert quote in text(rel), f"{rel}: quote is gone: {quote!r}"
    assert str(value) in quote, f"{value!r} not in {quote!r}"
    return str(value)


S = "presentations/t434-minicandi-architecture/"
BF, DG = S + "sources/blendfix_RESULT.md", S + "sources/diagnosis_RESULT.md"
HS = S + "sources/heightshift_DIAGNOSIS.md"
DEC, LOG, STATE = (S + f"sources/longrun_{n}.md" for n in ("DECISIONS", "LOG", "STATE"))
# The log rotates when it grows. An older part holds settled rows word for word, so the register is
# every part as well as the two live files; without them a rotation reads as a deleted claim.
REGISTER = [DEC, LOG] + sorted(
    (HERE / "sources").glob("longrun_LOG-*.md"), key=lambda p: p.name
)
REGISTER = [p if isinstance(p, str) else S + f"sources/{p.name}" for p in REGISTER]
RISK, MAXC, BOARDS = "results/t434/BLIND_RISK_CHECKS.md", "results/t434/MAX_RECIPE_COMPARISON.md", "results/t434/boards/BOARDS.md"
CLR = "results/t434/leads/coarse-loss/RESULT.md"      # the coarse-scale loss lead's primary record

A = json.loads(text(S + "arch.json"))
K, P = A["const"], A["pipeline"]
LB = json.loads(text(S + "sources/leaderboard_rows.json"))
RCP = json.loads(text("results/t434/recipe/recipe_v1.json"))        # the earlier FROZEN recipe
RCP2 = json.loads(text("results/t434/recipe/recipe_v2.json"))       # the FINAL recipe of this deck
GW = {r["arm"]: r for r in csv.DictReader(io.StringIO(text(S + "sources/blendfix_gw_board.tsv")), delimiter="\t")}
assert K["steps"] * K["batch_size"] == K["windows_seen"] and A["params_total"] == sum(b["params"] for b in A["blocks"])
M = 1_000_000
#: The run-type tag cap as the blend lead's report states it. The tripwire below checks the code
#: and the recipe file against these three numbers, so the deck, the report, the recipe file and
#: tools/t434/recipe.py must all agree before the deck builds.
cap = ("**Run-type cap**: rendering at no more than 30 million tags for single-end and mixed ChIP-seq, 60 million for "
       "paired-end ChIP-seq, 50 million for accessibility")
num_cap_se, num_cap_pe, num_cap_acc = (int(Q(S + "sources/blendfix_RESULT.md", cap, v)) for v in ("30", "60", "50"))

# Tripwire: the deck must describe the recipe that is in the code and in the recipe file. Each
# check names one step the deck states on a slide. arch_probe.py reads the left-hand side out of
# tools/t434/recipe.py and tools/t434/fusion.py; the right-hand side is recipe_v2.json, the final
# recipe. The tag cap is read where it lives, that is the apply_tag_cap step called from
# cmd_materialize under the recipe's `tag_cap` key, and not by searching processing_for, which
# uses min() for an unrelated cap. If any check fails, the code and the deck disagree: read the
# code, then change the slide. Do not relax a check to make the build pass.
CHOSEN_SHARE = float(Q(S + "sources/blendfix_RESULT.md", "**Model share**: 0.25.", "0.25"))
TC = RCP2["tag_cap"]
RECIPE_CHECKS = {
    "the run-type tag cap step is in the recipe code": P["tag_cap_step_in_code"],
    "the rendering applies it": P["tag_cap_applied_in_materialize"],
    "the recipe file switches it, rather than the code hardcoding it": P["tag_cap_keyed_by_recipe"],
    "the recipe file asks for the run-type rule": TC["rule"] == "run_type",
    "code and recipe file agree on the four caps": P["tag_cap_tags"] == {
        "chip_single": TC["values"]["chip"], "chip_paired": TC["chip_paired"],
        "dnase": TC["values"]["dnase"], "atac": TC["values"]["atac"]},
    "the caps are the ones the deck states": P["tag_cap_tags"] == {
        "chip_single": num_cap_se * M, "chip_paired": num_cap_pe * M,
        "dnase": num_cap_acc * M, "atac": num_cap_acc * M},
    "the blend is late, mean-matched, at the chosen model share": (
        RCP2["cross_cell"] == {"mode": "late", "weight": CHOSEN_SHARE, "mean_match": True, "store": ""}),
    "the code blends at the same share": P["fusion_weight_in_code"] == CHOSEN_SHARE,
    "there is no shrinkage step": RCP2["height"] == {"rule": "none", "rho": {}},
    "there is no per-assay ceiling": RCP2["cap"]["rule"] == "none",
    "there is no fitted distribution step": RCP2["icc_distribution"] == "none",
    "the recipe fits nothing at all": RCP2["fits"] == {},
    "the seeds are the three the deck names": RCP2["seeds"] == RCP["seeds"],
}
broken = [k for k, ok in RECIPE_CHECKS.items() if not ok]
assert not broken, ("the deck and the recipe disagree:\n  " + "\n  ".join(broken) +
                    "\nRerun arch_probe.py, read tools/t434/recipe.py and recipe_v2.json, then fix the slide.")

CAND, NONE = "mean-matched 0.25, run-type cap, training-fitted", "mean-matched 0.25, run-type cap, no shrinkage"
PLAIN = "plain blend 0.25, run-type cap, training-fitted"
ARMS = [("Model alone, uniform tag cap, shrinkage", "model alone, uniform cap, training-fitted factors (diagnosis lead)", "model"),
        ("Model alone, uniform tag cap, no shrinkage", "model alone, uniform cap, no shrinkage (diagnosis lead)", "model"),
        ("Plain blend, run-type tag cap, shrinkage", PLAIN, "plain"),
        ("The same recipe with the shrinkage step kept", CAND, "with"),
        ("Final recipe: mean-matched blend, run-type tag cap, no shrinkage", NONE, "cand")]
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
capev = "42 of 57 deep single-end training tracks sit at 30.0 M; 3 of 3 readable paired-end training tracks sit at 60.0 M"
scale = "the scale had a median of 1.17 (range 0.72 to 2.32; above 1 in 35)"
# Long prose quotes of the newest decisions, the height-shift diagnosis and the data-bug counts.
SHRQ = "largest change over 43 experiments 2.3872137794311854e-08 in gwcorr, 7.06287108000192e-08 in gwspear"
CAPQ = "factors 0.40 to 0.63 inside the rho range 0.34 to 0.74"
REPQ = "The repressive-mark loss 0.27639 to 0.30972 is 0.42 SE on 6 experiments"
SEQQ = "correlation -0.0022 (seed noise 0.0052) at 25 bp"
XCQ = "mean + standard deviation -0.0045 in correlation (seed noise 0.0027"
XCBQ = "a variant alone is 0.039 to 0.043 below the unchanged model with blend"
XCAQ = "the blend adds the same +0.035 to +0.044 on top of a variant"
PEQ = "plain blend r +0.042 (SE 0.018), mean-matched +0.049 (0.018)"
SLQ = "best slope 1.008, 0.771, 0.929 for baseline seeds 0, 1, 2"
ACCQ = "38 distinct TRAINING experiments present in some form but only 20 with a primary view"
ENZQ = "Training was never the constraint: 16 becoming 30 against a threshold of 5"
ENTQ = "at least 3 validation tracks with pseudoreplicate halves from at least 3 cells, at least 5 training tracks"
# The coarse-scale loss, re-read as trained at the same seed after training was shown to be
# deterministic, and the narrowed height rule that allows that reading.
CL25 = "| broad active | 13 | 25 bp | +0.0219 | +0.0192 | 0.0047 | 11 / 2 |"
CL1K = "| broad active | 13 | 1 kb | +0.0255 | +0.0233 | 0.0067 | 11 / 2 |"
CL5K = "| broad active | 13 | 5 kb | +0.0194 | +0.0218 | 0.0072 | 10 / 3 |"
CLSH = "| sharp active | 12 | +34.2% | +36.7% | 11.2% |"
CLO5 = "promoters +39.8%, gene bodies +35.7%, enhancers +46.1%, top 1% of observed bins +33.4%, top 1% of"
CLSP = "the three baseline seeds differ from each other by at most 0.0148 at any scale, while"
CLBD = "seed 0 alone 0.272, the mean of three seeds 0.280, the coarse arm 0.279."
CLHT = "run's peaks are 1.34 to 1.35 times taller than baseline seed 0's"
CLDC = "The term's broad-mark gain is about 43% rank ordering and about 57% height."
CLCOST = "The cost of +34% to +46% in squared error on the 12 sharp active"
HPQ = "ONE validation experiment carrying a quarter of the score with a seed SD of 0.1054,"
HPN = "which is why the noise is 0.0209 and not 0.0027"
num = {  # numbers the figures and animations draw (render code formats them)
    "share": float(Q(BF, "**Model share**: 0.25.", "0.25")),
    "factors": {"sharp active": float(Q(BF, fac, "0.617")), "broad active": float(Q(BF, fac, "0.490")),
                "repressive": float(Q(BF, fac, "0.341")), "accessibility": float(Q(BF, fac, "0.740"))},
    "cap_se": num_cap_se, "cap_pe_tags": num_cap_pe, "cap_acc": num_cap_acc,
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
    "share": f"{num['share']:g}", "frozen_share": f"{RCP['cross_cell']['weight']:g}", "frozen_ceils": frozen_ceils,
    "recipe_version": RCP2["version"], "frozen_version": RCP["version"],
    "recipe_sha": hashlib.sha256((VAULT / "results/t434/recipe/recipe_v2.json").read_bytes()).hexdigest(),
    "n_refit": {"Eleven": 11}[Q(BF, "Eleven of 43 validation ridges", "Eleven")], "n_val_pred": Q(BF, "Eleven of 43 validation ridges", "43"),
    "scale_med": Q(BF, scale, "1.17"), "scale_lo": Q(BF, scale, "0.72"), "scale_hi": Q(BF, scale, "2.32"),
    "cap_se": num["cap_se"], "cap_acc": num["cap_acc"], "cap_se_at": Q(DG, capev, "42"), "cap_se_n": Q(DG, capev, "57"),
    "cap_blind_chip": num["cap_blind"]["chip"], "cap_blind_acc": num["cap_blind"]["atac"],
    "noise": f"{num['noise']:g}", "n_exp": num["n_exp"], "n_entries": num["n_entries"],
    "n_measures_val": num["n_measures_val"], "n_measures_blind": num["n_measures_blind"],
    "n_blind": num["n_blind"], "n_blind_pub": num["n_blind_pub"],
    "gw_cand": f"{float(GW[CAND]['board']):.5f}", "gw_none": f"{float(GW[NONE]['board']):.5f}",
    "gw_diff": f"{float(GW[CAND]['diff']):+.3f}", "gw_se": f"{float(GW[CAND]['se']):.3f}",
    "gw_gap_cand": f"{float(GW[CAND]['gap_to_best_rival']):+.5f}", "gw_gap_none": f"{float(GW[NONE]['gap_to_best_rival']):+.5f}",
    "gw_rep_cand": f"{float(GW[CAND]['repressive']):.5f}", "gw_rep_none": f"{float(GW[NONE]['repressive']):.5f}",
    "tie": Q(BF, "A difference below about 0.02 is a tie", "0.02"),
    "icc_pos": num["icc_pos"], "icc_rows": num["icc_rows"], "icc_trails": n_trails, "icc_headline": len(icc),
    "icc_regions": num["icc_regions"], "icc_targets": num["icc_targets"],
    "ridge_low": Q(BF, "median of 0.85 on 85 single-end targets", "0.85"),
    "share_train_best": QR("best share 0.375, flat from 0 to 0.5", "0.375"),
    "share_flat_hi": QR("best share 0.375, flat from 0 to 0.5", "0.5"),
    "cor_chip": num["cap_corrected"]["chip"], "cor_acc": num["cap_corrected"]["atac"],
    # --- why the shrinkage step was dropped (the affine argument and the board cost) ---
    "shr_corr": QR(SHRQ, "2.3872137794311854e-08"), "shr_spear": QR(SHRQ, "7.06287108000192e-08"),
    "shr_rankloss": QR("the largest loss is the squared error at the top 1% of observed bins, 2.04651 rank positions", "2.04651"),
    "cap_fac_lo": QR(CAPQ, "0.40"), "cap_fac_hi": QR(CAPQ, "0.63"),
    "rho_lo": QR(CAPQ, "0.34"), "rho_hi": QR(CAPQ, "0.74"),
    "rep_se": QR(REPQ, "0.42"), "rep_n": QR(REPQ, "6"),
    # --- the four tests the principal investigator ordered ---
    "seq_corr": QR(SEQQ, "-0.0022"), "seq_noise": QR(SEQQ, "0.0052"),
    "xc_ms": QR(XCQ, "-0.0045"), "xc_noise": QR(XCQ, "0.0027"),
    "xc_mi": QR("median + interquartile range -0.0082", "-0.0082"),
    "xc_below_lo": QR(XCBQ, "0.039"), "xc_below_hi": QR(XCBQ, "0.043"),
    "xc_add_lo": QR(XCAQ, "+0.035"), "xc_add_hi": QR(XCAQ, "+0.044"),
    "cl_25": Q(CLR, CL25, "+0.0192"), "cl_1kb": Q(CLR, CL1K, "+0.0233"), "cl_5kb": Q(CLR, CL5K, "+0.0218"),
    "cl_kb1": Q(CLR, CL1K, "1 kb"), "cl_kb5": Q(CLR, CL5K, "5 kb"),
    "cl_n": Q(CLR, CL25, "13"), "cl_se_lo": Q(CLR, CL25, "0.0047"), "cl_se_hi": Q(CLR, CL5K, "0.0072"),
    "cl_spread": Q(CLR, CLSP, "0.0148"),
    "cl_mse_lo": Q(CLR, CLCOST, "+34%"), "cl_mse_hi": Q(CLR, CLCOST, "+46%"),
    "cl_sharp_n": Q(CLR, CLSH, "12"), "cl_sharp_mse": Q(CLR, CLSH, "+36.7%"), "cl_sharp_se": Q(CLR, CLSH, "11.2%"),
    "cl_prom": Q(CLR, CLO5, "+39.8%"), "cl_gene": Q(CLR, CLO5, "+35.7%"), "cl_enh": Q(CLR, CLO5, "+46.1%"),
    "cl_obs1": Q(CLR, CLO5, "+33.4%"), "cl_pred1": Q(CLR, "predicted bins +38.0%.", "+38.0%"),
    "cl_height_lo": Q(CLR, CLHT, "1.34"), "cl_height_hi": Q(CLR, CLHT, "1.35"),
    "cl_board_seed0": Q(CLR, CLBD, "0.272"), "cl_board_base": Q(CLR, CLBD, "0.280"), "cl_board_arm": Q(CLR, CLBD, "0.279"),
    "cl_rank_share": Q(CLR, CLDC, "43"), "cl_height_share": Q(CLR, CLDC, "57"),
    "hp_noise": QR("a gain of 1.0730 seed noise against a pre-written threshold of 2", "1.0730"),
    "hp_thresh": QR("1.072971650657464 seed noise against the pre-written threshold of 2", "2"),
    "hp_acc_sd": QR(HPQ, "0.1054"),
    "hp_noise_big": QR(HPN, "0.0209"), "hp_noise_small": QR(HPN, "0.0027"),
    "pe_plain": QR(PEQ, "+0.042"), "pe_mm": QR(PEQ, "+0.049"), "pe_se": QR(PEQ, "0.018"),
    "pe_n_hist": QR("Histone (9)", "9"),
    # --- peak height varies between training runs ---
    "slope0": Q(HS, SLQ, "1.008"), "slope1": Q(HS, SLQ, "0.771"), "slope2": Q(HS, SLQ, "0.929"),
    # --- the accessibility data bug and its recovery ---
    "acc_train_any": QR(ACCQ, "38"), "acc_train_prim": QR(ACCQ, "20"),
    "acc_val_any": QR("3 validation experiments with only 1", "3"),
    "acc_val_prim": QR("3 validation experiments with only 1", "1"),
    "acc_miss_train": QR("18 training and 2 validation accessibility experiments exist only as single-end ablation rows", "18"),
    "acc_recovered": QR("Of the 18 training, 14 are complete on disk", "14"),
    "acc_pool_new": QR("The accessibility training pool is 20 experiments today and becomes 34", "34"),
    "acc_enz_from": QR(ENZQ, "16"), "acc_enz_to": QR(ENZQ, "30"),
    "entry_val": QR(ENTQ, "3 validation tracks"), "entry_cells": QR(ENTQ, "3 cells"),
    "acc_val_reached": QR("2 after the on-disk recovery, and reaches 3 only with the never-built experiment", "2"),
    # --- the three remaining open choices ---
    "board_pass": QR("genome-wide validation board at 45 targets about 1,689", "1,689"),
    "board_headroom": QR("Subtotal 1,983 of the 2,388 remaining, headroom 405", "405"),
    "board_retries": QR("405 of headroom against 452 of expected retries", "452"),
    "one_target": QR("costs about 46 CPU-h, not a second full pass of about 1,689", "46"),
    "held_pairs": QR("ENCSR191FOV is 387,382,517 pairs in ONE replicate", "387,382,517"),
    "rate_pass": QR("the under-4.5-day condition PASSES BELOW 1,003.7 s per million pairs", "1,003.7"),
    "rate_break": QR("the 7-day ceiling BREAKS ENTIRELY ABOVE 1,561.3", "1,561.3"),
    "read_len": QR("36 bp runs cost 361 to 1,582 s per million pairs", "36"),
    "rate_lo": QR("36 bp runs cost 361 to 1,582 s per million pairs", "361"),
    "rate_hi": QR("36 bp runs cost 361 to 1,582 s per million pairs", "1,582"),
    "rate_n_pass": QR("Against our eleven measured rates SEVEN PASS AND FOUR FAIL", "SEVEN"),
    "rate_n_fail": QR("Against our eleven measured rates SEVEN PASS AND FOUR FAIL", "FOUR"),
    "cache_records": QR("there are 1,545 call-caching records and ZERO hits", "1,545"),
    "board_targets_now": QR("the validation board is 44 targets with one experiment still filled", "44"),
}
assert int(GW[CAND]["n_scored"]) == int(t["n_val_pred"])
Q(BF, "It came from one defective input library", "one"); Q(DG, "0.52 times the observed count on validation and 0.45 times", "0.52")
QR("The entry is still unregistered, which is what the slides say", "unregistered")
Q(STATE, "The recipe is SETTLED and IN CODE", "SETTLED")
# Claims the deck states in words, each held to a line of the record.
QR("m + rho (x - m)", "rho"); QR("making all six worse", "six")
QR("fix the table AND RETRAIN", "RETRAIN"); QR("IMP_MIN_VAL, IMP_MIN_CELLS, IMP_MIN_TRAIN = 3, 3, 5", "3, 3, 5")
QR("the blend form is MEAN-MATCHED, one form for all targets, with the neighbour-cell regressions refitted without the defective paired-end H3K4me3 library", "MEAN-MATCHED")
QR("shrinkage is DROPPED ENTIRELY from the final recipe", "DROPPED ENTIRELY")
QR("this holds only while the run-type tag cap stays in the recipe", "only")
QR("the control retrain of the unchanged model is APPROVED and started", "APPROVED")
QR("changes no target's input list", "input list")
QR("reproduced the stored seed 0 checkpoint BYTE-IDENTICALLY", "BYTE-IDENTICALLY")
QR("run-to-run height variation at a fixed seed", "fixed seed")
QR("The height-matching rule is NARROWED to comparisons ACROSS DIFFERENT SEEDS", "NARROWED")
QR("Same-seed comparisons are read as trained with no height correction", "as trained")
QR("the VERDICT IS UNCHANGED with no recipe change", "UNCHANGED")
QR("It gained correlation in ALL FOUR mark groups", "ALL FOUR")
Q(CLR, "Under determinism the coarse term produced that", "determinism")
Q(CLR, "correction to +0.008 recorded in", "+0.008")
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
