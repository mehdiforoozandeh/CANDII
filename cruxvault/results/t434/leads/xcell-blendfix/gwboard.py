"""Blend-fix lead, genome-wide validation board of the mean-matched blend (frozen scorer, SE.score).
usage: gwboard.py <out root> <task index> <arms csv> <factors.json|->
Arms: <kind>_<model share>_<rec|cap>; kind plain (today's blend), mm (the ridge's core multiplied by
mean(model core) / mean(ridge core) over all scored chromosomes, then the same blend), plainloco (plain blend
with the stored board's own shrinkage factors, to check this code path against the stored board).
Rendering as tools.t434.recipe materialize (frozen recipe's control, no ceiling, shrinkage toward the mean of
the scored bins); cap = min(recorded tags, 30 M ChIP-seq / 50 M accessibility). Factors: factors.json
{form: {depth: {track: rho}}}, fitted on left-out training libraries only. Reads validation cores, training-fitted
ridges and the validation truth cache; no blind data. Modeled on the diagnosis lead's board.py."""
import csv, dataclasses, json, math, os, resource, shutil, sys, time
from pathlib import Path
import numpy as np
import h5py
KIT = "/project/def-maxwl/mforooz/onion_kit/T434C30"
OUT, TASK, ARMS, FACT = Path(sys.argv[1]), int(sys.argv[2]), sys.argv[3].split(","), sys.argv[4]
for p in (KIT + "/src", KIT):
    if p not in sys.path:
        sys.path.insert(0, p)
from tools.t434 import recipe as R
from tools.t434 import fusion as F
from tools.t406 import conversion as CV
SE = CV.frozen()[0]
T = "/scratch/mforooz/t434"
X = f"{T}/leads/xcell-blendfix"
RUN = "base_mm_nd_trainonly"
TABLES = "/project/def-maxwl/mforooz/ONION/tables/eic_v1_3"
AVGCTL = "/scratch/mforooz/t406/F3/avg_control.h5"
RIDGE = Path(f"{T}/valboard/cores_late/_ridge/{RUN}/val/pred/full/counts")
RIDGE_ND = Path(f"{X}/ridge_basend/val_gw/pred/full/counts")
REFIT = set("C02M22 C12M32 C17M32 C18M25 C20M22 C24M25 C25M21 C25M26 C31M25 C34M32 C45M22".split())
CAP_TAGS = {"chip": 30e6, "dnase": 50e6, "atac": 50e6}      # ChIP-seq paired-end: 60e6 (run-type cap, diagnosis lead)
ALL = [f"chr{i}" for i in range(1, 23)] + ["chrX"]
assert "blind" not in str(SE.BOARDS["validation"]["cache"])
recipe = json.loads(Path(f"{KIT}/cruxvault/results/t434/recipe/recipe_v1.json").read_text())
LOCO = json.loads(Path(f"{KIT}/cruxvault/results/t434/valboard/fits/loco_late.json").read_text())
LOCO = LOCO.get("by_cell", LOCO)
FACTORS = json.loads(Path(FACT).read_text())["rho"] if FACT != "-" else {}
with open(f"{T}/valboard/targets.tsv") as fh:
    TLIST = list(csv.DictReader(fh, delimiter="\t"))
bl = R._blacklist()
TMP = Path(os.environ.get("SLURM_TMPDIR", "/tmp"))
rss = lambda: resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6

trow = TLIST[TASK]
track = trow["track"]
row = R.target_row_by_id(TABLES, trow["measurement_id"])
assert row["in_eic"] == "val", row["in_eic"]
proc = R.processing_for(row, recipe["processing"]["validation"], None)
if proc.control != "none":
    proc = dataclasses.replace(proc, control=recipe["control"])
route = R.route_of(row["assay_class"])
cap_tags = 60e6 if (route == "chip" and proc.run_type == "paired") else CAP_TAGS[route]
procs = {"rec": proc, "cap": dataclasses.replace(proc, tags=min(proc.tags, cap_tags))}
attrs, core = R.load_core(R.core_path(f"{T}/cores", RUN, recipe["ensemble"], "val", track), ALL)
cell = attrs.get("cell", row.get("cell", ""))
avg = h5py.File(AVGCTL, "r") if proc.control == "mixed" else None
rh5 = (RIDGE_ND if track in REFIT else RIDGE) / f"{track}.h5"
if not rh5.is_file():
    raise SystemExit(f"{track}: no ridge {rh5}")
d = F.target_d(trow)
ridge = lambda c: F.ridge_core(rh5, c, d, core[c][0].shape[0])        # float64, read per arm (as fusion blend)
sm = sum(float(np.maximum(core[c][0], 0).sum(dtype=np.float64)) for c in ALL)
sr = sum(float(np.maximum(ridge(c), 0).sum()) for c in ALL)
nb = sum(core[c][0].shape[0] for c in ALL)
scale = sm / sr
print(f"{track} {row['assay']} cell {cell} ridge {rh5} core mean model {sm / nb:.4f} ridge {sr / nb:.4f} scale {scale:.4f} "
      f"tags rec {procs['rec'].tags:.0f} cap {procs['cap'].tags:.0f} rss {rss():.1f} GB", flush=True)


def rho_of(kind, w, depth):
    if kind == "plainloco":
        return float(R.rho_of(LOCO[cell]["rho"], row["assay"], row["assay_class"]))
    if kind.endswith("none"):
        return 1.0
    form = f"blend_{w}" if kind == "plain" else f"meanfix_blend_{w}"
    return float(FACTORS[form][track])


for arm in sorted(ARMS, key=lambda a: a.endswith("_cap")):          # recorded depth first
    kind, w, depth = arm.split("_")
    out = OUT / arm
    S = out / "scores" / f"validation_{track}.tsv"
    jd = out / "raw" / track
    if S.is_file() and S.stat().st_size:
        print(f"skip {arm} {track}", flush=True); continue
    t0 = time.time()
    rho = rho_of(kind, w, depth)
    twin = OUT / f"{kind}_{w}_rec"
    twin_rho = rho_of(kind, w, "rec")
    meta = {"track": track, "assay": row["assay"], "assay_class": row["assay_class"], "cell": cell, "truth": "validation",
            "arm": arm, "processing": dataclasses.asdict(procs[depth]), "recorded_tags": procs["rec"].tags, "cap": math.inf,
            "rho": rho, "chroms": ALL, "ridge": str(rh5), "ridge_scale": scale if kind.startswith("mm") else 1.0, "model_share": float(w),
            "conversion": R.sfc()[1], "eps": R.EPS, "code": "leads/xcell-blendfix/gwboard.py"}
    if depth == "cap" and procs["cap"].tags == procs["rec"].tags and rho == twin_rho and (twin / "scores" / S.name).is_file():
        (out / "scores").mkdir(parents=True, exist_ok=True); jd.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(twin / "scores" / S.name, S)
        j = json.loads((twin / "raw" / track / f"{track}.npy.json").read_text()); j.update(arm=arm, copied_from=str(twin))
        (jd / f"{track}.npy.json").write_text(json.dumps(j, indent=1, default=str) + "\n")
        print(f"COPIED {track} {arm} from the recorded-depth arm (depth at or below the cap, same factor)", flush=True); continue
    vs = {c: F.blend_v(core[c][0], ridge(c) * scale if kind.startswith("mm") else ridge(c), float(w)) for c in ALL}
    rendered = {c: R.render(vs[c], core[c][1], core[c][2], procs[depth], math.inf, R._avg_ctl(avg, c, cell), with_source=True) for c in ALL}
    del vs
    srcs = {r[1] for r in rendered.values()}
    assert len(srcs) == 1, srcs
    raw = {c: r[0] for c, r in rendered.items()}
    del rendered
    m = float(np.concatenate([R._scored(raw[c].astype(np.float64), bl, c) for c in ALL]).mean())
    arr = np.empty((), dtype=object)
    arr[()] = {c: R.shrink(raw[c], m, rho).astype(np.float32) for c in ALL}
    npy = TMP / arm / f"{track}.npy"
    npy.parent.mkdir(parents=True, exist_ok=True)
    np.save(npy, arr, allow_pickle=True)
    del arr, raw
    jd.mkdir(parents=True, exist_ok=True)
    meta.update(lambda_source=srcs.pop(), shrink_mean=m)
    (jd / f"{track}.npy.json").write_text(json.dumps(meta, indent=1, default=str) + "\n")
    t1 = time.time()
    (out / "scores").mkdir(parents=True, exist_ok=True)
    SE.score(out, "validation", track, npy)
    npy.unlink()
    assert S.is_file() and S.stat().st_size, S
    print(f"TIMING {track} {arm} render_s={t1 - t0:.0f} score_s={time.time() - t1:.0f} rho={rho:.4f} peak_rss_GB={rss():.1f}", flush=True)
print(f"DONE {track}", flush=True)
