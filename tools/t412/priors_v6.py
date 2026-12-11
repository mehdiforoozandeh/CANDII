"""Build a version-6 priors file for the t412 generator (tools/t412/synthgen.py).

A version-6 priors file is the version-5 file (`priors_covfx_v5.json`) plus the flat keys of the
wave-1 fits (tools/t412/fits/*.json), each produced by the fit module's own `to_priors`:

  --noise     noise_params.json     noisefit.to_priors   noise.model = "trend", noise.a0/a1/zi.<assay>
  --libvar    libvar_params.json    libvar.to_priors     library.var_model = "fitted",
                                                         library.{peak,field}_{logsd,scale_bp}.<assay>
  --nuisance  nuisance_bounds.json  nuisance.to_priors   nuisance.<param>.lo/hi and the measured SDs

Rules applied here (each recorded in the `_v6` block of the output):
  - An assay that a fit file lacks takes its class entry; ATAC-seq has no noise entry and no
    accessibility_atac noise class (no ATAC replicate pair), so it takes accessibility_dnase.
  - A nuisance parameter whose group spread was not above its permutation null
    (`detail.<param>.above_noise_floor` false; `platform.nb_size_mult` in the 2026-12-10 fit) is
    not wired: its bounds are not written and its SD keeps the base value.
  - `--unwire` names components of the plan's covariate table (depth, dedup, mapq, readlen,
    enrich). Each restores that component's version-4 keys (the version-4 priors file, else the
    generator default; a key neither has is removed). mapq also restores `map.base_log.*`, which
    the version-5 file changed as part of the MAPQ wiring (`_covfx.wired`).

The Average-alone control arm needs no separate priors file: `synthgen.py generate
--library-var off` with the same file and seed.

Usage:
  python tools/t412/priors_v6.py build --base tools/t412/priors_covfx_v5.json \\
      --noise tools/t412/fits/noise_params.json --libvar tools/t412/fits/libvar_params.json \\
      --nuisance tools/t412/fits/nuisance_bounds.json [--unwire mapq,readlen] --out P.json
"""
from __future__ import annotations

import argparse
import hashlib
import json
import re
import sys
from pathlib import Path

_TOOLS = Path(__file__).resolve().parents[1]
if str(_TOOLS) not in sys.path:
    sys.path.insert(0, str(_TOOLS))

from minicandi import contract as C  # noqa: E402
from t412 import libvar as LV  # noqa: E402
from t412 import noisefit as NF  # noqa: E402
from t412 import nuisance as NU  # noqa: E402
from t412 import synthgen as G  # noqa: E402

V4_PRIORS = Path(__file__).resolve().parent / "priors_calibrated_v3_anchored.json"
#: component name (plan v6, "Covariate names") -> regexes of the priors keys it controls
COMPONENTS = {
    "depth": [r"depth\.thin_after_dedup"],
    "dedup": [r"dedup\.positions_per_bin", r"dedup\.pe_position_mult", r"dup\.[a-z_]+\.rate"],
    "mapq": [r"map\.mapq_param_set", r"map\.base_log\..+", r"map\.base_log_cal\..+",
             r"map\.q0_local(_cal)?\..+", r"map\.q0_uniform(_cal)?\..+"],
    "readlen": [r"map\.(se|pe)_beta(_sd)?\..+"],
    "enrich": [r"library\.enrich_logsd\..+"],
}
#: assay class with no fitted noise entry -> the class whose entry it takes
NOISE_CLASS_FALLBACK = {"accessibility_atac": "accessibility_dnase"}


def _sha(path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def _fill(fit: dict, fallback: dict | None = None) -> tuple[dict, dict]:
    """(fit with an entry for every track of the contract, {assay: class whose entry it took})."""
    fit = dict(fit)
    assays, classes = dict(fit["assays"]), fit.get("classes", {})
    filled = {}
    for a in C.TRACKS:
        if a in assays:
            continue
        cls = C.assay_class(a)
        src = cls if cls in classes else (fallback or {}).get(cls)
        if src not in classes:
            raise ValueError(f"no entry for {a} and no class entry ({cls})")
        assays[a] = classes[src]
        filled[a] = src
    fit["assays"] = assays
    return fit, filled


def keys_of(component: str, P: dict) -> list:
    pats = [re.compile(p + r"\Z") for p in COMPONENTS[component]]
    return sorted(k for k in P if any(p.match(k) for p in pats))


def unwire(out: dict, components: list, v4: dict) -> dict:
    """Restore the version-4 keys of each component (in place); returns {component: n keys}."""
    defaults = G.default_priors()
    done = {}
    for comp in components:
        if comp not in COMPONENTS:
            raise ValueError(f"--unwire {comp!r}: use {sorted(COMPONENTS)}")
        ks = sorted(set(keys_of(comp, out)) | set(keys_of(comp, v4)))
        for k in ks:
            if k in v4:
                out[k] = v4[k]
            elif k in defaults:
                out[k] = defaults[k]
            else:
                out.pop(k, None)
        done[comp] = len(ks)
    return done


def build(base, noise=None, libvar=None, nuisance=None, unwire_list=(),
          v4_path=V4_PRIORS) -> dict:
    out = json.loads(Path(base).read_text(encoding="utf-8"))
    prov = {"doc": "version-6 priors: the base file plus the wave-1 fits (tools/t412/priors_v6.py;"
                   " tools/t412/SYNTHGEN.md, Version 6)",
            "inputs": {"base": {"path": str(base), "sha256": _sha(base)}},
            "filled_from_class": {}, "not_wired": {}, "unwired": [], "unwired_keys": {}}
    if noise:
        fit, filled = _fill(json.loads(Path(noise).read_text()), NOISE_CLASS_FALLBACK)
        out.update(NF.to_priors(fit))
        prov["inputs"]["noise"] = {"path": str(noise), "sha256": _sha(noise)}
        prov["filled_from_class"]["noise"] = filled
    if libvar:
        fit, filled = _fill(json.loads(Path(libvar).read_text()))
        out.update(LV.to_priors(fit))
        prov["inputs"]["libvar"] = {"path": str(libvar), "sha256": _sha(libvar)}
        prov["filled_from_class"]["libvar"] = filled
    if nuisance:
        fit = json.loads(Path(nuisance).read_text())
        keep = {}
        for p, e in fit["params"].items():
            det = fit.get("detail", {}).get(p, {})
            if det.get("above_noise_floor", True) is False:
                prov["not_wired"][p] = ("group spread not above its permutation null "
                                        f"(sd_null_q95 {det.get('sd_null_q95')}); bounds not "
                                        "written, SD kept from the base file")
                continue
            keep[p] = e
        out.update(NU.to_priors({"params": keep}))
        prov["inputs"]["nuisance"] = {"path": str(nuisance), "sha256": _sha(nuisance)}
    if unwire_list:
        v4 = json.loads(Path(v4_path).read_text(encoding="utf-8"))
        prov["inputs"]["v4"] = {"path": str(v4_path), "sha256": _sha(v4_path)}
        prov["unwired_keys"] = unwire(out, list(unwire_list), v4)
        prov["unwired"] = list(unwire_list)
    out["_v6"] = prov
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    b = sub.add_parser("build")
    b.add_argument("--base", required=True)
    b.add_argument("--noise")
    b.add_argument("--libvar")
    b.add_argument("--nuisance")
    b.add_argument("--unwire", default="", help="comma list of " + ",".join(COMPONENTS))
    b.add_argument("--v4", default=str(V4_PRIORS), help="the version-4 priors file")
    b.add_argument("--out", required=True)
    args = ap.parse_args(argv)
    out = build(args.base, args.noise, args.libvar, args.nuisance,
                [x for x in args.unwire.split(",") if x], args.v4)
    Path(args.out).write_text(json.dumps(out, indent=1, sort_keys=True) + "\n", encoding="utf-8")
    _, unknown = G.load_priors(args.out)
    if unknown:
        raise SystemExit(f"{args.out}: keys the generator does not know: {unknown[:8]}")
    print(args.out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
