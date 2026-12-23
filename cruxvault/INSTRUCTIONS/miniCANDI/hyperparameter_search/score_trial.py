"""Score one store of core predictions against the validation truth, per experiment.
usage: score_trial.py <kit> <targets.tsv> <chroms, comma separated> <store dir> <out.tsv>
Each core is rendered at the experiment's recorded processing with the frozen recipe's control and
no ceiling (model alone: no ridge, no blend; the calls of the cell-type embedding lead's
score_v.py), then compared with the validation truth over all bins of the chromosomes outside the
blacklist. Columns: track, assay, n (bins), r (Pearson correlation of the rendered track),
mse_over_var (squared error over the variance of the truth), best_slope, r_core (correlation of
the unrendered core: a route without the rendering code), spearman, r_<chrom>.
Reads no blind data and fits nothing. A target without a finished core gets no row."""
import csv, dataclasses, json, math, sys, time
from pathlib import Path
import numpy as np
import h5py

KIT, TG, CHROMS, STORE, OUT = sys.argv[1], sys.argv[2], sys.argv[3].split(","), Path(sys.argv[4]), Path(sys.argv[5])
for p in (KIT + "/src", KIT):
    if p not in sys.path:
        sys.path.insert(0, p)
from tools.t434 import recipe as R
from tools.t406 import common as C
from tools.t406 import conversion as CV
SE = CV.frozen()[0]
TABLES = "/project/def-maxwl/mforooz/ONION/tables/eic_v1_3"
AVGCTL = "/scratch/mforooz/t406/F3/avg_control.h5"
CACHE = SE.BOARDS["validation"]["cache"]
assert "blind" not in str(CACHE), CACHE


def fin(x, y):
    n = x.size
    mx, my = x.mean(), y.mean()
    vx, vy = x.var(), y.var()
    cxy = float(np.dot(x - mx, y - my)) / n
    return {"n": int(n), "r": cxy / math.sqrt(vx * vy), "mse_over_var": float(np.mean((x - y) ** 2)) / vy,
            "best_slope": cxy / vx}


def rank(a):
    from scipy.stats import rankdata
    return rankdata(a)


with open(TG) as fh:
    TROWS = list(csv.DictReader(fh, delimiter="\t"))
recipe = json.loads(Path(f"{KIT}/cruxvault/results/t434/recipe/recipe_v1.json").read_text())
bl = C.blacklist()
head = ["track", "assay", "n", "r", "mse_over_var", "best_slope", "r_core", "spearman"] + [f"r_{c}" for c in CHROMS]
out = []
for trow in TROWS:
    t0 = time.time()
    TRACK = trow["track"]
    path = STORE / f"{TRACK}.h5"
    if not path.is_file() or not Path(str(path) + ".done").exists():
        print(f"MISSING {TRACK}", flush=True)
        continue
    row = R.target_row_by_id(TABLES, trow["measurement_id"])
    proc = R.processing_for(row, recipe["processing"]["validation"], None)
    if proc.control != "none":
        proc = dataclasses.replace(proc, control=recipe["control"])
    avg = h5py.File(AVGCTL, "r") if proc.control == "mixed" else None
    truth = C.load_truth(CACHE, TRACK)
    attrs, core = R.load_core(path, CHROMS)
    cell = attrs.get("cell", row.get("cell", ""))
    xs, ys, vk = [], [], []
    for c in CHROMS:
        v, n, ctl = core[c]
        sig = R.render(np.asarray(v, np.float64), n, ctl, proc, math.inf,
                       R._avg_ctl(avg, c, cell)).astype(np.float64)
        keep = np.ones(sig.shape[0], bool)
        ids = bl.get(c)
        if ids is not None and len(ids):
            keep[ids[ids < sig.shape[0]]] = False
        x = sig[keep]
        y = np.asarray(truth[c], np.float64)
        if abs(x.size - y.size) > 1:
            raise SystemExit(f"{TRACK} {c}: {x.size} vs {y.size} bins")
        L = min(x.size, y.size)
        xs.append(x[:L]); ys.append(y[:L]); vk.append(np.asarray(v, np.float64)[keep][:L])
    X, Y = np.concatenate(xs), np.concatenate(ys)
    m = fin(X, Y)
    m.update(track=TRACK, assay=row["assay"], r_core=fin(np.concatenate(vk), Y)["r"],
             spearman=fin(rank(X), rank(Y))["r"])
    for c, x, y in zip(CHROMS, xs, ys):
        m["r_" + c] = fin(x, y)["r"]
    out.append(m)
    print(f"DONE {TRACK} {time.time() - t0:.0f}s", flush=True)
tmp = OUT.with_suffix(".tsv.tmp")
with open(tmp, "w") as fh:
    fh.write("\t".join(head) + "\n")
    for m in out:
        fh.write("\t".join(str(m[h]) for h in head) + "\n")
tmp.rename(OUT)
print(f"WROTE {OUT} {len(out)} of {len(TROWS)} targets")
