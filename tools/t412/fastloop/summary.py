"""Per-arm means and per-seed values of the t412 fast-loop runs.tsv. Usage: summary.py <runs.tsv>"""
import csv,collections,statistics as st
R=collections.defaultdict(list)
for r in csv.DictReader(open(__import__("sys").argv[1]),delimiter="\t"): R[r["name"]].append(r)
for k,v in R.items():
  f=lambda c:" ".join(f"{float(x[c]):.3f}" for x in v)
  m=lambda c:st.mean(float(x[c]) for x in v)
  print(f"{k:38s} n={len(v)} comp={m('composite_v3'):.3f} [{f('composite_v3')}] imp={m('imputation'):.3f} corr={m('correction'):.3f} cal={m('calibration'):.3f} valrF={m('val_r_F'):.3f} [{f('val_r_F')}] hoF={m('holdout_r_F'):.3f} [{f('holdout_r_F')}] hoB={m('holdout_r_B'):.3f}")
