"""Cross-cell diagnosis, confirmation (DECISIONS 16): the validation board with a tag cap in the rendering.
usage: board.py gw    <kit> <out root> <task index> [arms csv]     genome-wide, frozen scorer (SE.score)
       board.py pilot <kit> <out root> <track> [<track> ...]       chr1, chr8, chr21, frozen scorer's measures
The rendering is tools.t434.recipe.render, called as recipe materialize calls it (frozen recipe's control,
no ceiling, shrinkage toward the mean of the scored bins). The only change is the depth of the capped arms:
tags = min(recorded tags, 30 M ChIP-seq / 50 M DNase-seq, ATAC-seq); the removal depth stays as recorded.
No recipe file, store or board row is written. Reads validation cores, the training-fitted ridge and the
validation truth cache only (no blind data).
gw arms:    rec_frozen (baseline; must equal the stored model-alone board), cap_frozen, cap_train, cap_none
pilot arms: {model, blend_0.25, qm_0.25, qm_0.625} x {rec, cap}, frozen shrinkage; plus model_cap_train and
            model_cap_none. blend = fusion.blend_v with the stored ridge (for the two KMS-11 experiments the
            ridge refitted without the defective H3K4me3 library); qm = the blend's rank order with the
            model's value distribution over the pilot chromosomes (the design lead's shape-only blend)."""
import csv, dataclasses, json, math, os, sys, time
from pathlib import Path
import numpy as np
import h5py
MODE, KIT, OUT = sys.argv[1], sys.argv[2], Path(sys.argv[3])
for p in (KIT + "/src", KIT):
    if p not in sys.path:
        sys.path.insert(0, p)
from tools.t434 import recipe as R
from tools.t434 import fusion as F
from tools.t406 import common as C
from tools.t406 import conversion as CV
SE = CV.frozen()[0]
HERE = Path(__file__).resolve().parent
T = "/scratch/mforooz/t434"
RUN = "base_mm_nd_trainonly"
TABLES = "/project/def-maxwl/mforooz/ONION/tables/eic_v1_3"
AVGCTL = "/scratch/mforooz/t406/F3/avg_control.h5"
RIDGE = Path(f"{T}/valboard/cores_late/_ridge/{RUN}/val/pred/full/counts")
RIDGE_FIXED = Path(f"{T}/leads/xcell-design/kms11/ridge_fixed")
CAP_TAGS = {"chip": 30e6, "dnase": 50e6, "atac": 50e6}
PILOT = ["chr1", "chr8", "chr21"]
ALL = [f"chr{i}" for i in range(1, 23)] + ["chrX"]
CACHE = SE.BOARDS["validation"]["cache"]
assert "blind" not in str(CACHE), CACHE
recipe = json.loads(Path(f"{KIT}/cruxvault/results/t434/recipe/recipe_v1.json").read_text())
LOCO = json.loads((HERE / "loco_late.json").read_text())["by_cell"]
TRAIN = json.loads((HERE / "cap_train_recipe_rule.json").read_text())["rho"]
with open(f"{T}/valboard/targets.tsv") as fh:
    TLIST = list(csv.DictReader(fh, delimiter="\t"))
TROWS = {r["track"]: r for r in TLIST}
bl = R._blacklist()
TMP = Path(os.environ.get("SLURM_TMPDIR", "/tmp"))


def setup(track, chroms):
    trow = TROWS[track]
    row = R.target_row_by_id(TABLES, trow["measurement_id"])
    proc = R.processing_for(row, recipe["processing"]["validation"], None)
    if proc.control != "none":
        proc = dataclasses.replace(proc, control=recipe["control"])
    attrs, core = R.load_core(R.core_path(f"{T}/cores", RUN, recipe["ensemble"], "val", track), chroms)
    cell = attrs.get("cell", row.get("cell", ""))
    capped = dataclasses.replace(proc, tags=min(proc.tags, CAP_TAGS[R.route_of(row["assay_class"])]))
    rho = {"frozen": R.rho_of(LOCO[cell]["rho"], row["assay"], row["assay_class"]),
           "train": R.rho_of(TRAIN, row["assay"], row["assay_class"]), "none": 1.0}
    return trow, row, {"rec": proc, "cap": capped}, core, cell, rho


def render_all(vs, core, proc, cell, chroms, avg):
    rendered = {c: R.render(vs[c], core[c][1], core[c][2], proc, math.inf, R._avg_ctl(avg, c, cell), with_source=True) for c in chroms}
    srcs = {r[1] for r in rendered.values()}
    assert len(srcs) == 1, srcs
    raw = {c: r[0] for c, r in rendered.items()}
    m = float(np.concatenate([R._scored(raw[c].astype(np.float64), bl, c) for c in chroms]).mean())
    return raw, m, srcs.pop()


def save(raw, m, rho, chroms, path):
    arr = np.empty((), dtype=object)
    arr[()] = {c: R.shrink(raw[c], m, rho).astype(np.float32) for c in chroms}
    path.parent.mkdir(parents=True, exist_ok=True)
    np.save(path, arr, allow_pickle=True)


if MODE == "gw":
    track = TLIST[int(sys.argv[4])]["track"]
    arms = (sys.argv[5] if len(sys.argv) > 5 else "cap_frozen,cap_train,cap_none,rec_frozen").split(",")
    trow, row, procs, core, cell, rhos = setup(track, ALL)
    avg = h5py.File(AVGCTL, "r") if procs["rec"].control == "mixed" else None
    vs = {c: core[c][0] for c in ALL}
    cache = {}
    for arm in arms:
        depth, rule = arm.split("_")
        out = OUT / arm
        S = out / "scores" / f"validation_{track}.tsv"
        if S.is_file() and S.stat().st_size:
            print(f"skip {arm} {track}", flush=True); continue
        t0 = time.time()
        if depth not in cache:
            cache.clear(); cache[depth] = render_all(vs, core, procs[depth], cell, ALL, avg)
        raw, m, src = cache[depth]
        npy = TMP / arm / f"{track}.npy"
        save(raw, m, rhos[rule], ALL, npy)
        jd = out / "raw" / track; jd.mkdir(parents=True, exist_ok=True)
        (jd / f"{track}.npy.json").write_text(json.dumps({"track": track, "assay": row["assay"], "assay_class": row["assay_class"], "cell": cell,
            "truth": "validation", "lambda_source": src, "arm": arm, "processing": dataclasses.asdict(procs[depth]),
            "recorded_tags": procs["rec"].tags, "cap": math.inf, "rho": rhos[rule], "shrink_mean": m, "chroms": ALL,
            "conversion": R.sfc()[1], "eps": R.EPS, "code": "leads/xcell-diagnosis/fir/board.py"}, indent=1, default=str) + "\n")
        t1 = time.time()
        (out / "scores").mkdir(parents=True, exist_ok=True)
        SE.score(out, "validation", track, npy)
        npy.unlink()
        assert S.is_file() and S.stat().st_size, S
        print(f"TIMING {track} {arm} render_s={t1 - t0:.0f} score_s={time.time() - t1:.0f} tags={procs[depth].tags:.0f} rho={rhos[rule]:.4f}", flush=True)
else:
    _, E = C._frozen()
    adir = E.asset_dir(); ann = E.load_annotations(adir); blb = E.load_blacklist_bins(adir)
    M9 = ["mse", "gwcorr", "gwspear", "mseprom", "msegene", "mseenh", "msevar", "mse1obs", "mse1imp"]

    def qmatch(vm, vo):
        order = np.lexsort((vm, vo)); o = np.empty_like(vm); o[order] = np.sort(vm); return o

    for track in sys.argv[4:]:
        dst = OUT / f"{track}.tsv"
        if dst.is_file():
            continue
        t0 = time.time()
        trow, row, procs, core, cell, rhos = setup(track, PILOT)
        avg = h5py.File(AVGCTL, "r") if procs["rec"].control == "mixed" else None
        fixed = RIDGE_FIXED / f"{track}.h5"
        rh5 = fixed if fixed.is_file() else RIDGE / f"{track}.h5"
        d = F.target_d(trow)
        off = np.concatenate([[0], np.cumsum([core[c][0].shape[0] for c in PILOT])])
        vm = np.concatenate([np.asarray(core[c][0], np.float64) for c in PILOT])
        vr = np.concatenate([F.ridge_core(rh5, c, d, core[c][0].shape[0]) for c in PILOT])
        var = {"model": vm}
        b25 = F.blend_v(vm, vr, 0.25).astype(np.float64)
        var["blend_0.25"] = b25; var["qm_0.25"] = qmatch(vm, b25)
        var["qm_0.625"] = qmatch(vm, F.blend_v(vm, vr, 0.625).astype(np.float64))
        truth = {c: np.load(Path(CACHE) / "truth" / track / f"{c}.npy") for c in PILOT}
        rows = []
        for name, v in var.items():
            vs = {c: v[off[i]:off[i + 1]] for i, c in enumerate(PILOT)}
            for depth in ("rec", "cap"):
                raw, m, src = render_all(vs, core, procs[depth], cell, PILOT, avg)
                for rule in (("frozen", "train", "none") if (name == "model" and depth == "cap") else ("frozen",)):
                    npy = TMP / "p.npy"
                    save(raw, m, rhos[rule], PILOT, npy)
                    pred = E.load_prediction(npy, PILOT, blb)
                    P, Tt = E.align(pred, truth, PILOT)
                    r = E.score_reference(Tt, P, PILOT, *ann, None)
                    yt = np.concatenate([Tt[c] for c in PILOT]).astype(np.float64)
                    xp = np.concatenate([P[c] for c in PILOT]).astype(np.float64)
                    rows.append({"track": track, "arm": f"{name}_{depth}" + ("" if rule == "frozen" else f"_{rule}"), "chrom_set": "pooled",
                                 **{k: repr(float(r[k])) for k in M9 if k in r}, "var_truth": repr(float(yt.var())), "sd_pred": repr(float(xp.std())),
                                 "n_bins": int(yt.size), "rho": rhos[rule], "tags": procs[depth].tags, "ridge": "refitted" if rh5 == fixed else "stored"})
        tmp = OUT / f"{track}.tsv.tmp"; OUT.mkdir(parents=True, exist_ok=True)
        with open(tmp, "w", newline="") as fh:
            w = csv.DictWriter(fh, list(rows[0]), delimiter="\t"); w.writeheader(); w.writerows(rows)
        tmp.rename(dst)
        print(f"DONE {track} {time.time() - t0:.0f}s", flush=True)
