"""Second method for permeasure_ranks.py: rank Max's old-CANDI arms against the PUBLISHED MOESM2 values
(per team, mean over the 10 bootstrap rows), instead of Max's rescored entrant csvs. CANDI side: mean of its
boot0..boot9 rows from s04/scores/pe/<arm>/<exp>.csv. Stdlib only.
Usage: python3 permeasure_ranks_pub.py <MOESM2.csv> <s04/scores/pe>"""
import csv, os, sys, statistics as st, collections
pub_csv, root = sys.argv[1], sys.argv[2]
P = collections.defaultdict(lambda: collections.defaultdict(list))  # (team, exp) -> m -> [values]
for r in csv.DictReader(open(pub_csv)):
    k = (r["team_id"], r["cell"] + r["assay"])
    for m in ("mse", "gwcorr", "gwspear"):
        P[k][m].append(float(r[m]))
teams = sorted({t for t, _ in P}); print("teams", len(teams))
for arm in sorted(a for a in os.listdir(root) if a.startswith("candi.")):
    ranks = collections.defaultdict(list)
    for f in os.listdir(os.path.join(root, arm)):
        rows = [r for r in csv.DictReader(open(os.path.join(root, arm, f))) if r["chrom_set"].startswith("boot")]
        e = rows[0]["experiment"]
        for m in ("mse", "gwcorr", "gwspear"):
            v = st.mean(float(r[m]) for r in rows)
            others = [st.mean(P[(t, e)][m]) for t in teams if (t, e) in P]
            if len(others) < 25: continue
            ranks[m].append(1 + sum((o > v) if m != "mse" else (o < v) for o in others))
    print(arm, " ".join(f"{m}={st.mean(ranks[m]):.1f}(n={len(ranks[m])})" for m in ("mse", "gwcorr", "gwspear")))
