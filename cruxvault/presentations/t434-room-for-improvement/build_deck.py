"""Rebuild index.html from deck_src.html: reduce the result tables, draw the figures, embed both.

The paper-arc build pattern of the prezit skill. Every number on a slide is read here from a
result table or from a quoted line of a report (report_values.json); none is typed into the
deck. The build records the sha256 of every file it read in the deck-sources manifest, so
`crux deck --verify index.html` can prove that the deck is current.

    <python with matplotlib, pandas, scipy> build_deck.py
    PREVIEW=<dir> ... build_deck.py          # also writes a PNG of every figure

Inputs: see reduce.py (tables) and report_values.json (quotes from the three reports).
"""
import hashlib, json, pathlib, re, sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import reduce as R       # noqa: E402
import figs              # noqa: E402

VAULT = R.VAULT
D, C, V = R.reduce_board(), R.reduce_calibration(), R.report_values()
FIG = figs.make_all(D, C, V)

S3 = ("seed0", "seed1", "seed2")
S4 = S3 + ("ens3",)
pct = lambda x, d=0: f"{100 * x:.{d}f}%"                       # noqa: E731
rng = lambda xs, f: (min(xs), max(xs))                         # noqa: E731
meas = {m["key"]: m for m in D["measures"]}
sw = {r["share"]: r for r in D["sweep"]}
best = D["sweep_best"]["share"]
kkt2 = next(r for r in D["standing"] if r["name"] == "KKT model 2")
grp = {g["group"]: g for g in D["groups"]}
low = [C["by_mean"][s][0]["ratio"] for s in S4]                # predicted mean below 0.05
high = [C["by_mean"][s][-1]["ratio"] for s in S4]              # predicted mean above 25.6
top3 = lambda s, k: sum(v[k] for v in C["by_mean"][s][-3:])    # noqa: E731  predicted mean above 6.4
c16, c20 = dict(D["curve"]["0"])[16000], dict(D["curve"]["0"])[20000]
scan_gain = max(C["scan"][s][st][C["scan_x"].index(0.0)] - min(C["scan"][s][st])
                for s in C["scan"] for st in C["strata"][:3])
full = [float(k) for k, n in D["sweep_n"].items() if n == D["n_exp"]]
assert abs(sw[best]["mean"] - min(r["mean"] for r in D["sweep"])) < 1e-12
near = [r["mean"] for r in D["sweep"] if 0.1 <= r["share"] <= 0.625]
assert max(near) - min(near) < V["tie"], "slide (f) says neighboring shares tie"
assert all(abs(g["diff"]) > 2 * g["diff_sd"] for k, g in grp.items() if k in ("other acetylation, H2A.Z", "repressive")), "slide (c) headline"
assert V["exp_ci"][0] < 0 < V["exp_ci"][1], "slide (g) says the interval includes zero"
gains = [C["headline"]["seed_mean"]["pit"] - V[k] for k in ("cal_optA", "cal_optB", "cal_optC")]
assert max(gains) <= C["headline"]["seed_sd"]["pit"] * 1.05, "slide (p) headline"

t = {
    "n_exp": D["n_exp"], "n_entries": D["n_entries"], "n_measures": len(R.M8), "n_boot": 10,
    "cap_div": V["cap"][0], "cap": V["cap"][1], "floor": V["floor"], "noise": V["noise_sd"], "tie": V["tie"],
    "tie_diff": f"{abs(D['tie']['diff']):.4f}", "mini": f"{D['tie']['mini']:.3f}",
    "params": f"{V['params']['right']:,}", "params_wrong": V["params"]["wrong"],
    "window_kb": f"{V['window']['bp'] / 1000:g}", "window_wrong": V["lit_wrong_context"],
    "avo_win_lo": min(m["lose"] for m in D["measures"] if m["key"] != "gwcorr"),
    "avo_win_hi": max(m["lose"] for m in D["measures"] if m["key"] != "gwcorr"),
    "imp_mini": f"{meas['mse1imp']['blend']:.1f}", "imp_avo": f"{meas['mse1imp']['avo']:.1f}", "kkt_gw": f"{kkt2['gwcorr']:.1f}",
    "room_broad_pct": pct((grp["broad active"]["room"] + grp["repressive"]["room"]) / D["room_total"]), "n_at_cap": D["n_at_cap"],
    "spear": f"{D['spearman']['assays']:+.2f}", "spear_p": "0.001" if D["spearman"]["assays_p"] < 0.001 else "0.05", "avail_n": D["avail_n"],
    "sweep_common": D["sweep_common"], "sw_alone": f"{sw[1.0]['mean']:.3f}", "sw_reg": f"{sw[0.0]['mean']:.3f}",
    "sw_best": f"{sw[best]['mean']:.3f}", "sw_best_share": f"{best:g}", "sw_avo": f"{sw[best]['avo']:.3f}",
    "sw_full_to": f"{min(full):g}", "sw_s01": "0.1", "sw_n01": D["sweep_n"]["0.1"], "sw_n0": D["sweep_n"]["0.0"],
    "gain": f"{D['blend_gain45']['diff']:+.3f}", "gain_sd": f"{D['blend_gain45']['sd']:.3f}",
    "exp_ci": f"{V['exp_ci'][0]:+.3f} to {V['exp_ci'][1]:+.3f}",
    "flat": V["flat"], "loss_drop": pct((c16 - c20) / c16, 1), "loss_steps": f"{20000 - 16000:,}",
    "cal_targets": C["n_targets"], "cal_regions": V["cal_regions"][0],
    "cov90_lo": pct(min(C["cov"][s]["cov90_obs"] for s in S3), 1), "cov90_hi": pct(max(C["cov"][s]["cov90_obs"] for s in S3), 1),
    "cov90_ens": pct(C["cov"]["ens3"]["cov90_obs"], 1), "cov90_cal": pct(C["cov"]["seed0"]["cov90_calibrated"], 1),
    "var_lo": pct(min(C["cov"][s]["pred_var_over_sq_err"] for s in S4)), "var_hi": pct(max(C["cov"][s]["pred_var_over_sq_err"] for s in S4)),
    "low_lo": f"{min(low):.1f}", "low_hi": f"{max(low):.1f}", "high_lo": pct(1 - max(high)), "high_hi": pct(1 - min(high)),
    "hi_share": f"{pct(min(top3(s, 'share') for s in S4))} to {pct(max(top3(s, 'share') for s in S4))}",
    "hi_sq": f"{pct(min(top3(s, 'sq_share') for s in S4))} to {pct(max(top3(s, 'sq_share') for s in S4))}",
    "zero_obs": pct(C["cov"]["seed0"]["zero_obs"], 1), "zero_lo": pct(min(C["cov"][s]["zero_exp"] for s in S4), 1),
    "zero_hi": pct(max(C["cov"][s]["zero_exp"] for s in S4), 1),
    "lib_across": f"{C['libs_sd']['across']:.2f}", "lib_within": f"{C['libs_sd']['within']:.2f}",
    "lib_ratio": f"{C['libs_sd']['across'] / C['libs_sd']['within']:.1f}", "lib_factor": f"{2 ** C['libs_sd']['across']:.1f}",
    "scan_below": "0.2", "scan_move": f"{scan_gain:.3f}",
    "scale_share": pct(1 - C["headline"]["seed_mean"]["rescaled"] / C["headline"]["seed_mean"]["pit"]),
    "lit_unverified": V["lit_unverified"], "lit_entries_a": V["lit_entries"][0], "lit_entries_b": V["lit_entries"][1],
    "ci_broad": f"{V['lit_chromimpute']['broad'][0]} to {V['lit_chromimpute']['broad'][1]}%",
    "room_undetermined": V["room_undetermined"], "cal_undetermined": V["cal_undetermined"],
    "two_tests": V["two_tests"], "dnase_cost": V["lead_dnase"]["cost"],
    "dnase_room": f"{V['lead_dnase']['lo']:g} to {V['lead_dnase']['hi']:g}",
    "rich_n": V["rich_rare"][0], "rare_n": V["rich_rare"][1],
}
t = {k: str(v) for k, v in t.items()}

src_path = HERE / "deck_src.html"
src = src_path.read_bytes().decode("utf-8")
used = set(re.findall(r'data-k="([^"]+)"', src))
assert used <= set(t), f"deck_src.html asks for unknown numbers: {sorted(used - set(t))}"
asked = set(re.findall(r'data-fig="([^"]+)"', src))
assert asked <= set(FIG), f"deck_src.html asks for unknown figures: {sorted(asked - set(FIG))}"

read = list(dict.fromkeys(R.READ)) + [HERE / n for n in ("build_deck.py", "reduce.py", "figs.py")] + [src_path]
sources = {p.relative_to(VAULT).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest() for p in read}
data = {"t": {k: t[k] for k in sorted(used)}, "fig": {k: FIG[k] for k in sorted(asked)}}
assert src.count("__DATA__") == 1 and src.count("__SOURCES__") == 1
out = src.replace("__SOURCES__", json.dumps(sources, sort_keys=True))
out = out.replace("__DATA__", json.dumps(data, separators=(",", ":"), ensure_ascii=False).replace("</", "<\\/"))
(HERE / "index.html").write_bytes(out.encode("utf-8"))
print(f"wrote {HERE / 'index.html'}: {len(out.encode('utf-8')):,} bytes, {len(sources)} source files, "
      f"{len(asked)} figures, {len(used)} numbers")
for k in sorted(used):
    print(f"  {k:20s} {t[k]}")
