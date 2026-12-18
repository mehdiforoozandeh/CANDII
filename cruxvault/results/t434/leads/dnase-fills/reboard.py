"""Board mean of the validation board with the two DNase-seq fills replaced by model predictions.

A proposal only: it reads existing score files and writes one table in this lead's folder. No
existing board file is touched.

The board mean is the frozen scorer's `score_mean` (score_entry.collect_validation ->
eic_score.global_ranks): per experiment and bootstrap, the entry's combined rank r among the 10
round-1 entries plus the entry is squashed to min(0.5, r / 12); score_mean is the mean over the
10 bootstraps of the mean over the 45 experiments.

Route 1: the frozen scorer's own functions (read_moesm6, global_ranks, VAL_MEASURES), called as
collect_validation calls them, on the 45 score files with the two files replaced.
Route 2: this script's own arithmetic, the mean of per-experiment terms, where a term is the mean
over bootstraps of min(0.5, r / 12) with r from combined_ranks. The board mean is linear in the
terms, so the gain is (sum of the two term changes) / 45.
Check: on the unchanged 45 files, both routes must give the score_mean that the existing board
file records (the caller compares; this script prints all three).

    python reboard.py <out.tsv> <share>=<old scores dir>=<new scores dir or -> ...
Runs on Fir inside a kit (cwd = kit, PYTHONPATH = kit/src:kit, scipy available).
"""
import sys
from pathlib import Path

import numpy as np

from tools.t406 import conversion as CV

SE = CV.frozen()[0]
E = SE.E
FILLS = ("C34M02", "C50M02")


def entry_rows(files):
    rows = []
    for f in files:
        sr = E.read_score_rows(f)
        exp = sr[0]["experiment"]
        boots = {int(r["chrom_set"][4:]): r for r in sr if r["chrom_set"].startswith("boot")}
        rows += [dict(boots[b], team_id="entry", cell=exp[:3], assay=exp[3:], bootstrap_id=b)
                 for b in range(10)]
    return rows


def route1(pub, mine):
    allrows = [r for e in pub.values() for t in e.values() for r in t.values()] + mine
    return [d for d in E.global_ranks(allrows, SE.VAL_MEASURES) if d["team_id"] == "entry"][0]


def route2(pub, mine):
    """{experiment: (term, mean combined rank)}."""
    by = {}
    for r in mine:
        by.setdefault(r["cell"] + r["assay"], {})[r["bootstrap_id"]] = r
    out = {}
    for exp, ent in pub.items():
        if exp not in by:
            out[exp] = (0.5, float("nan"))
            continue
        cr = [float(E.combined_ranks([t[b] for t in ent.values()] + [by[exp][b]],
                                     SE.VAL_MEASURES)[-1]) for b in range(10)]
        n = len(ent) + 1
        out[exp] = (float(np.mean([min(0.5, r / (n + 1)) for r in cr])), float(np.mean(cr)))
    return out


def main():
    out = Path(sys.argv[1])
    pub = SE.read_moesm6()
    lines = ["share\texperiment\told_combined_rank\tnew_combined_rank\told_term\tnew_term"]
    summ = ["share\tn_experiments\told_mean_route1\told_mean_route2\tnew_mean_route1\t"
            "new_mean_route2\tgain_route1\tgain_from_two_terms\told_position\tnew_position\t"
            "old_rank_stat\tnew_rank_stat"]
    for spec in sys.argv[2:]:
        share, old, new = spec.split("=")
        files = {p.name: p for p in sorted(Path(old).glob("validation_C*M*.tsv"))}
        assert len(files) == 45, (old, len(files))
        mine_old = entry_rows(files.values())
        p_old, t_old = route1(pub, mine_old), route2(pub, mine_old)
        if new != "-":
            for t in FILLS:
                p = Path(new) / f"validation_{t}.tsv"
                assert p.is_file() and p.stat().st_size > 0, p
                files[p.name] = p
        mine_new = entry_rows(files.values())
        p_new, t_new = route1(pub, mine_new), route2(pub, mine_new)
        m_old = float(np.mean([v[0] for v in t_old.values()]))
        m_new = float(np.mean([v[0] for v in t_new.values()]))
        changed = [e for e in t_old if t_old[e] != t_new[e]]
        assert set(changed) <= set(FILLS), changed
        for e in sorted(set(FILLS) | {"C03M02"}):
            lines.append(f"{share}\t{e}\t{t_old[e][1]:.2f}\t{t_new[e][1]:.2f}\t{t_old[e][0]:.6f}\t"
                         f"{t_new[e][0]:.6f}")
        two = sum(t_new[e][0] - t_old[e][0] for e in FILLS) / len(t_old)
        summ.append(f"{share}\t{len(t_old)}\t{p_old['score_mean']:.6f}\t{m_old:.6f}\t"
                    f"{p_new['score_mean']:.6f}\t{m_new:.6f}\t"
                    f"{p_new['score_mean'] - p_old['score_mean']:+.6f}\t{two:+.6f}\t"
                    f"{p_old['position']}\t{p_new['position']}\t{p_old['rank_stat']:g}\t"
                    f"{p_new['rank_stat']:g}")
    text = "\n".join(summ) + "\n\n" + "\n".join(lines) + "\n"
    out.write_text(text)
    print(text)


if __name__ == "__main__":
    main()
