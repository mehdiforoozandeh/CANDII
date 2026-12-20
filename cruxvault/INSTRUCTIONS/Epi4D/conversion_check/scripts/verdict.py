"""Apply the frozen pass rule (VISION section 7, ruling 18) to the held-out metrics.

usage: verdict.py results/metrics_heldout.tsv results/heldout_verdict.tsv

One row per pair and track (track 2 and track 3 against track 1, the final recipe):
  ChIP-seq  t2_localp1_assay, t3_localp1_assay@mm      cut assays (record only)  t2_random_win, t3_random_win@mm
Deciding rows: nmse_peak <= the floor's nmse_peak (floor_h1x2 of the same pair); bg_varmean_ratio in [0.8, 1.4].
Reported rows, flagged when outside the band: integer share >= 0.999 (track 3 only; track 2 is not in the
metrics table); off-modal span <= 0.05; rebuilt equal >= 0.99; mass ratio of the peak, flank and background
strata in [0.95, 1.05]; summit ratio in [0.85, 1.15]; p-value Pearson >= 0.95 and F1 >= 0.85.
A ChIP-seq pair passes when both deciding rows hold for track 2 and for track 3.
"""
import sys
import pandas as pd

src, dst = sys.argv[1:3]
D = pd.read_csv(src, sep="\t")
TRACKS = {"chip": ("t2_localp1_assay", "t3_localp1_assay@mm"), "cut": ("t2_random_win", "t3_random_win@mm")}
rows = []
for srx, g in D.groupby("srx", sort=False):
    g = g.set_index("track")
    floor = g.loc["floor_h1x2", "nmse_peak"]
    grp = "cut" if g.cls.iloc[0] in ("atac", "dnase") else "chip"
    for tr in TRACKS[grp]:
        x = g.loc[tr]
        t2 = tr.startswith("t2")
        nm_ok = x.nmse_peak <= floor
        bg_ok = 0.8 <= x.bg_varmean_ratio <= 1.4
        r = dict(srx=srx, assay=x.assay, layout=x.layout, track=tr,
                 floor_nmse=floor, nmse_peak=x.nmse_peak, nmse_over_floor=x.nmse_peak / floor,
                 nmse_threshold="<= floor", nmse_decides="pass" if nm_ok else "fail",
                 bg_varmean_ratio=x.bg_varmean_ratio, bg_threshold="0.8 to 1.4",
                 bg_decides="pass" if bg_ok else "fail",
                 track_verdict=("pass" if nm_ok and bg_ok else "fail") if grp == "chip" else "record only")
        flag = lambda ok: "in band" if ok else "flagged"  # noqa: E731
        ish = None if t2 else x.t3_integer_share_min
        r["integer_share"] = ish
        r["integer_share_band"] = "n/a" if ish is None else flag(ish >= 0.999)
        r["off_modal_span"] = x.ref_share_off_modal_span
        r["off_modal_band"] = flag(x.ref_share_off_modal_span <= 0.05)
        reb = x.t2_rebuilt_equal_min if t2 else x.t3_rebuilt_equal_min
        r["rebuilt_equal"] = reb; r["rebuilt_band"] = flag(reb >= 0.99)
        ms = [x.mass_ratio_peak, x.mass_ratio_flank, x.mass_ratio_background]
        r["mass_peak"], r["mass_flank"], r["mass_background"] = ms
        r["mass_band"] = flag(all(0.95 <= m <= 1.05 for m in ms))
        r["summit_ratio"] = x.summit_ratio_median; r["summit_band"] = flag(0.85 <= x.summit_ratio_median <= 1.15)
        r["pval_pearson"] = x.pval_pearson; r["pval_f1"] = x.pval_f1
        r["pval_band"] = flag(x.pval_pearson >= 0.95 and x.pval_f1 >= 0.85)
        rows.append(r)
V = pd.DataFrame(rows)
pv = V[V.track_verdict != "record only"].groupby("srx").track_verdict.apply(lambda s: "pass" if (s == "pass").all() else "fail")
V["pair_verdict"] = V.srx.map(pv).fillna("record only")
V.to_csv(dst, sep="\t", index=False, float_format="%.4g")
print(V[["srx", "assay", "track", "floor_nmse", "nmse_peak", "nmse_decides", "bg_varmean_ratio", "bg_decides",
         "track_verdict", "pair_verdict"]].to_string())
