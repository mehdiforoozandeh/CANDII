"""Cross-cell diagnosis, follow-up: which term of the rendering makes a track too tall.
usage: terms.py <kit> <val|fold> <track> <out dir> <arms json> [chroms]
One library (a validation experiment, or a training library the fold model left out), pilot
chromosomes. Renders the model core and the library's OBSERVED counts under several processings
("arms") and writes moments against the official track, all bins and the top 1 % of bins by truth.
Reads validation/training cores, observed counts and official tracks only (no blind data).
arms json: {"<arm>": {"tags": float|null, "frag_len": float|null, "dedup": 0|1|null,
            "run_type": "single"|"paired"|null, "removal": float|null, "parts": [[tags, frag_len,
            "single"|"paired", removal|null], ...]|null}, ...}, keyed per track: {"<track>": {...}}
An arm with "parts" sums the expected counts of each part (a pooled library of replicates with
different run types) and scores at the summed depth with the tag-weighted fragment length."""
import csv, json, math, sys, time, dataclasses
from pathlib import Path
import numpy as np
import h5py
KIT, MODE, TRACK, OUT, ARMS = sys.argv[1], sys.argv[2], sys.argv[3], Path(sys.argv[4]), sys.argv[5]
CHS = (sys.argv[6] if len(sys.argv) > 6 else "chr1,chr8,chr21").split(",")
for p in (KIT + "/src", KIT):
    if p not in sys.path:
        sys.path.insert(0, p)
from tools.t434 import recipe as R
from tools.t406 import common as C
from tools.t406 import conversion as CV
SE = CV.frozen()[0]
S, _ = R.sfc()
T = "/scratch/mforooz/t434"
RUN = "base_mm_nd_trainonly"
TABLES = "/project/def-maxwl/mforooz/ONION/tables/eic_v1_3"
AVGCTL = "/scratch/mforooz/t406/F3/avg_control.h5"
def rows_of(path, key):
    with open(path) as fh:
        return {r[key]: r for r in csv.DictReader(fh, delimiter="\t")}
if MODE == "val":
    trow = rows_of(f"{T}/valboard/targets.tsv", "track")[TRACK]
    mid = trow["measurement_id"]
    attrs, core = R.load_core(R.core_path(f"{T}/cores", RUN, "arithmetic", "val", TRACK), CHS)
    CACHE = SE.BOARDS["validation"]["cache"]
    assert "blind" not in str(CACHE), CACHE
    tdir = Path(CACHE) / "truth" / TRACK
    if all((tdir / f"{c}.npy").is_file() for c in CHS):
        truth = {c: np.load(tdir / f"{c}.npy") for c in CHS}
    else:
        tr = C.load_truth(CACHE, TRACK); truth = {c: tr[c] for c in CHS}; del tr
else:
    attrs, core = R.load_core(f"{T}/leads/shrink-train/cores/run_fold0/seed0/train/{TRACK}.h5", CHS)
    mid = json.loads(attrs["request_json"])["measurement_id"]
    truth = {c: np.load(f"{T}/leads/shrink-train/truth_cache/truth/{TRACK}/{c}.npy") for c in CHS}
row = R.target_row_by_id(TABLES, mid)
assert row["in_eic"] in ("train", "val"), row["in_eic"]
proc0 = R.processing_for(row, "recorded")
cell = attrs.get("cell", row.get("cell", ""))
avg = h5py.File(AVGCTL, "r") if proc0.control == "mixed" else None
bl = C.blacklist()
arms = json.loads(Path(ARMS).read_text()).get(TRACK, {})
cp = row["counts_path"]
assert cp.startswith("h5:"), cp
obs = {}
with h5py.File(cp[3:], "r") as f:
    for c in CHS:
        x = f[c][:].astype(np.float64); nb = core[c][0].shape[0]
        y = np.zeros(nb); k = min(nb, x.shape[0]); y[:k] = x[:k]; obs[c] = y
def score(mu, ctl_v, c, proc, lam_bg_only=False):
    """recipe.render's body for a given expected count track mu (after any deduplication)."""
    mu = mu + R.EPS
    if proc.control == "none":
        lam = S.macs2_lambda(lambda_bg=proc.frag_len * proc.tags / S.MACS2_GSIZE_HS, treat_pileup=mu)
        if lam_bg_only:
            lam = np.full(mu.shape, proc.frag_len * proc.tags / S.MACS2_GSIZE_HS)
        return S.plug_in_neglog10p(mu, 1.0, lam).astype(np.float64)
    if lam_bg_only:
        return S.plug_in_neglog10p(mu, 1.0, np.full(mu.shape, proc.frag_len * proc.tags / S.MACS2_GSIZE_HS)).astype(np.float64)
    ct = float(proc.control_tags or R.FAIR_DEPTH)
    ctl = np.asarray(ctl_v, np.float64) * ct * R.AVG_EXT / R.G_BP
    ctl = 0.5 * (ctl + np.asarray(R._avg_ctl(avg, c, cell), np.float64) * (ct / R.FAIR_DEPTH))
    cov = {"depth_reads": proc.tags, "read_length": proc.read_length, "extsize": proc.frag_len,
           "control_depth_reads": ct, "control_extsize": R.AVG_EXT, "control_is_predicted": True}
    sig, _ = S.signal_track(mu, None, "narrow_histone", ctl, cov, mode="plug_in",
                            dnase_route="macs2_no_control", counting="extended")
    return sig.astype(np.float64)
def proc_of(a):
    kw = {}
    if a.get("tags"): kw["tags"] = float(a["tags"])
    if a.get("frag_len"): kw["frag_len"] = float(a["frag_len"])
    if a.get("run_type"): kw["run_type"] = a["run_type"]
    if a.get("dedup") is not None: kw["dedup"] = bool(a["dedup"])
    if "removal" in a: kw["removal_reads"] = a["removal"]
    p = dataclasses.replace(proc0, **kw)
    if p.run_type == "paired":
        p = dataclasses.replace(p, removal_reads=None)
    return p
plans = {"model_recorded": ("model", proc0, False), "model_nodedup": ("model", dataclasses.replace(proc0, dedup=False), False),
         "model_bg_only": ("model", proc0, True), "observed_recorded": ("obs", proc0, False), "observed_bg_only": ("obs", proc0, True)}
for name, a in arms.items():
    if a.get("parts"):
        plans["model_" + name] = ("parts", a, False)
    else:
        p = proc_of(a)
        plans["model_" + name] = ("model", p, False)
        plans["observed_" + name] = ("obs_scaled", p, False)
yc = np.concatenate([np.asarray(truth[c], np.float32) for c in CHS])
q99 = float(np.quantile(yc, 0.99)); del yc
mom, cnt = {}, {}
def add(key, x, y):
    s = mom.setdefault(key, np.zeros(6)); s += (x.size, x.sum(), y.sum(), np.dot(x, x), np.dot(y, y), np.dot(x, y))
t0 = time.time(); tmax = 0.0
for c in CHS:
    v, n, ctl = core[c]
    for name, (kind, p, bgonly) in plans.items():
        if kind == "model":
            mu = R.counts(v, n, p)
        elif kind == "obs":
            mu = obs[c]
        elif kind == "obs_scaled":   # the observed counts thinned or rescaled to the arm's depth and fragment length
            mu = obs[c] * (p.tags * p.frag_len) / (proc0.tags * proc0.frag_len)
        else:
            mu = np.zeros(v.shape[0]); tt = 0.0; dd = 0.0
            for tags, fl, rt, rem in p["parts"]:
                pp = dataclasses.replace(proc0, tags=float(tags), frag_len=float(fl), run_type=rt, dedup=True,
                                         removal_reads=(None if rt == "paired" else float(rem or tags)))
                mu += R.counts(v, n, pp); tt += float(tags); dd += float(tags) * float(fl)
            p = dataclasses.replace(proc0, tags=tt, frag_len=dd / tt)
        sig = score(mu, ctl, c, p, bgonly)
        x, y = C.scorer_bins({c: sig}, truth, bl=bl, chroms=[c])
        m, _ = C.scorer_bins({c: mu}, truth, bl=bl, chroms=[c])
        add((name, "all"), x, y); top = y >= q99; add((name, "top1"), x[top], y[top])
        k = cnt.setdefault(name, np.zeros(4)); k += (m.sum(), m[top].sum(), top.sum(), m.size)
        tmax = max(tmax, float(y.max()))
    print(f"{TRACK} {c} {time.time() - t0:.0f}s", flush=True)
res = {"track": TRACK, "mode": MODE, "measurement_id": mid, "assay": row["assay"], "assay_class": row["assay_class"], "cell": cell,
       "run_type_recorded": row["run_type"], "chroms": CHS, "q99": q99, "truth_max": tmax,
       "processing": {k: (str(x) if not isinstance(x, (int, float, str, type(None))) else x) for k, x in vars(proc0).items()},
       "sums_order": "n, sum_x, sum_y, sum_xx, sum_yy, sum_xy (x rendering before shrinkage, y official)",
       "moments": {f"{k[0]}|{k[1]}": [float(z) for z in s] for k, s in mom.items()},
       "counts_order": "sum of expected count all bins, same in top 1 % truth bins, n top bins, n bins",
       "counts": {k: [float(z) for z in s] for k, s in cnt.items()}}
OUT.mkdir(parents=True, exist_ok=True)
tmp = OUT / f"{MODE}__{TRACK}.json.tmp"; tmp.write_text(json.dumps(res, indent=1) + "\n"); tmp.rename(OUT / f"{MODE}__{TRACK}.json")
print(f"DONE {TRACK} {time.time() - t0:.0f}s", flush=True)
