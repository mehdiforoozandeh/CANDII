"""Cross-cell diagnosis: per validation experiment, moments of the rendered track against the
official track by truth stratum, at model shares 1, 0.625, 0.25, 0, plus core-space ratios of the
ridge to the model. Reads validation cores, the training-fitted ridge and validation truth only.
usage: decomp.py <kit> <track> <out dir> [chroms]   -> <out>/<track>.json
Adapted from /scratch/mforooz/t434/leads/blindrisk/code/blindrisk.py."""
import csv, json, math, sys, time, dataclasses
from pathlib import Path
import numpy as np
import h5py
KIT, TRACK, OUT = sys.argv[1], sys.argv[2], Path(sys.argv[3])
CHS = sys.argv[4] if len(sys.argv) > 4 else "all"
for p in (KIT + "/src", KIT):
    if p not in sys.path:
        sys.path.insert(0, p)
from tools.t434 import recipe as R
from tools.t434 import fusion as F
from tools.t406 import common as C
from tools.t406 import conversion as CV
SE = CV.frozen()[0]
T = "/scratch/mforooz/t434"
RUN = "base_mm_nd_trainonly"
TABLES = "/project/def-maxwl/mforooz/ONION/tables/eic_v1_3"
AVGCTL = "/scratch/mforooz/t406/F3/avg_control.h5"
RIDGE = Path(f"{T}/valboard/cores_late/_ridge/{RUN}/val/pred/full/counts")
CACHE = SE.BOARDS["validation"]["cache"]
assert "blind" not in str(CACHE), CACHE
chroms = F.chrom_list(CHS)
def rows_of(path):
    with open(path) as fh:
        return {r["track"]: r for r in csv.DictReader(fh, delimiter="\t")}
trow = rows_of(f"{T}/valboard/targets.tsv")[TRACK]
row = R.target_row_by_id(TABLES, trow["measurement_id"])
recipe = json.loads(Path(f"{KIT}/cruxvault/results/t434/recipe/recipe_v1.json").read_text())
proc = R.processing_for(row, recipe["processing"]["validation"], None)
if proc.control != "none":
    proc = dataclasses.replace(proc, control=recipe["control"])
assay, cls = row["assay"], row["assay_class"]
attrs, core = R.load_core(R.core_path(f"{T}/cores", RUN, "arithmetic", "val", TRACK), chroms)
cell = attrs.get("cell", row.get("cell", ""))
rh5 = RIDGE / f"{TRACK}.h5"
have_ridge = rh5.is_file()
d = F.target_d(trow)
avg = h5py.File(AVGCTL, "r") if proc.control == "mixed" else None
bl = C.blacklist()
truth = C.load_truth(CACHE, TRACK)
shares = [1.0, 0.625, 0.25, 0.0] if have_ridge else [1.0]
# truth strata: top 1 %, next 9 %, bottom 90 % of the scored bins by the official track
ycat = np.concatenate([np.asarray(truth[c], np.float32) for c in chroms])
q99, q90 = (float(x) for x in np.quantile(ycat, [0.99, 0.90]))
del ycat
STRATA = ("all", "top1", "mid9", "bot90")
mom = {}
def mom_add(key, x, y):
    s = mom.setdefault(key, np.zeros(6))
    s += (x.size, x.sum(), y.sum(), np.dot(x, x), np.dot(y, y), np.dot(x, y))
coremom = {}   # stratum -> [n, sum v_model, sum v_ridge, sum mu0_model, sum mu_model(after dedup)]
POOL = 40      # 1 kb
t0 = time.time()
for c in chroms:
    v, n, ctl = core[c]
    nb = v.shape[0]
    mch = np.zeros(nb, bool)
    ids = bl.get(c)
    if ids is not None and len(ids):
        mch[ids[ids < nb]] = True
    keep = ~mch
    y = np.asarray(truth[c], np.float64)
    vr = F.ridge_core(rh5, c, d, nb) if have_ridge else None
    L = min(int(keep.sum()), y.size)
    if abs(int(keep.sum()) - y.size) > 1:
        raise SystemExit(f"{c}: {int(keep.sum())} vs {y.size} bins")
    yy = y[:L]
    st = {"all": np.ones(L, bool), "top1": yy >= q99, "mid9": (yy >= q90) & (yy < q99), "bot90": yy < q90}
    vk = np.asarray(v, np.float64)[keep][:L]
    mu0 = vk * proc.tags * proc.frag_len / R.G_BP
    mu = R.counts(v, n, proc)[keep][:L]
    vrk = vr[keep][:L] if have_ridge else np.zeros(L)
    for s in STRATA:
        m = st[s]
        a = coremom.setdefault(s, np.zeros(5))
        a += (m.sum(), vk[m].sum(), vrk[m].sum(), mu0[m].sum(), mu[m].sum())
    for w in shares:
        vw = v if w == 1.0 else F.blend_v(v, vr, w)
        sig = R.render(vw, n, ctl, proc, math.inf, R._avg_ctl(avg, c, cell)).astype(np.float64)
        x = sig[keep][:L]
        for s in STRATA:
            mom_add((w, s), x[st[s]], yy[st[s]])
        k = (L // POOL) * POOL
        mom_add((w, "pool1kb"), x[:k].reshape(-1, POOL).mean(1), yy[:k].reshape(-1, POOL).mean(1))
        if w == 1.0:   # lag autocorrelation sums of truth and rendering (smoothness)
            for lag in (1, 4, 40):
                mom_add(("acx", lag), x[:-lag], x[lag:])
                mom_add(("acy", lag), yy[:-lag], yy[lag:])
    print(f"{TRACK} {c} done {time.time() - t0:.0f}s", flush=True)
res = {"track": TRACK, "assay": assay, "assay_class": cls, "cell": cell, "chroms": chroms,
       "processing": {k: (str(x) if not isinstance(x, (int, float, str, type(None))) else x)
                      for k, x in vars(proc).items()},
       "have_ridge": have_ridge, "d": d, "q99": q99, "q90": q90, "truth_cache": str(CACHE),
       "sums_order": "n, sum_x, sum_y, sum_xx, sum_yy, sum_xy (x rendering before shrinkage, y official)",
       "moments": {f"{k[0]}|{k[1]}": [float(z) for z in s] for k, s in mom.items()},
       "core_order": "n, sum v_model, sum v_ridge, sum mu0_model, sum mu_model_after_dedup",
       "core": {s: [float(z) for z in a] for s, a in coremom.items()}}
OUT.mkdir(parents=True, exist_ok=True)
tmp = OUT / f"{TRACK}.json.tmp"
tmp.write_text(json.dumps(res, indent=1) + "\n")
tmp.rename(OUT / f"{TRACK}.json")
print(f"DONE {TRACK} {time.time() - t0:.0f}s", flush=True)
