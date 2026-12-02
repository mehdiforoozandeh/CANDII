#!/usr/bin/env python3
"""t399: the t390 EIC entry scorer (`tools/eic_entry/score_entry.py`) on extension counts.

    python tools/t399/score_ext.py <score_entry subcommand and arguments>

Every subcommand is score_entry's own, unchanged, except step 2 (`convert`, the count -> -log10 p
route): it calls `signal_from_counts.signal_track(..., counting="extended")`, i.e. the count is
taken as MACS2's own treat_pileup (tables eic_v1_3, `tools/onion_data/extended_counts.py`), at
scale 1 and with no box spread (cruxvault/results/t400/REPORT.md, "Where code still assumes
overlap counts"). The covariates TSV needs two more columns: `extsize` (the treatment's store
extension, the ChIP-seq d) and, for ChIP-seq, `control_extsize` (the control store row's
extension); `control` and `observed_counts` name extension-count `counts.h5` files.

score_entry.py is the t390 branch's (`implementation/t390-eic-blind-scoring`), deployed beside this
file; this wrapper does not edit it, so the overlap-count boards stay reproducible.
"""
from __future__ import annotations

import sys
import time
from pathlib import Path

import numpy as np

_TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_TOOLS / "eic_entry"))
import score_entry as SE  # noqa: E402

PILEUP = "extended (count = MACS2 treat_pileup, scale 1, no box)"


def convert_ext(pred, cov, out, mode, eps):
    """score_entry.convert with `counting = extended` (module docstring)."""
    import h5py
    from onion_eval import signal_from_counts as SFC

    t0 = time.time()
    LP = SE.LP
    sizes = LP.chrom_sizes(SE.SIZES)
    route = cov["route"]
    c = {"depth_reads": cov["depth_reads"], "read_length": cov["read_length"],
         "extsize": cov["extsize"]}
    if route == "chip":
        c.update(control_depth_reads=cov["control_depth_reads"],
                 control_extsize=cov["control_extsize"],
                 control_is_predicted=SE._control(cov["control"], "chr21")[1] == "predicted_control")
    elif cov["control"] not in ("", "none"):
        raise SystemExit(f"{cov['track']}: a {route} track has no control; got {cov['control']}")
    h5 = Path(pred) / "counts" / f"{cov['track']}.h5"
    res, src, dtypes = {}, None, set()
    with h5py.File(h5, "r") as f:
        for ch in LP.CHROMS:
            dtypes.add(str(f["mu"][ch].dtype))
            mu = f["mu"][ch][:].astype(np.float64) + eps
            n = None
            if mode == "expectation":
                n = np.maximum(f["n"][ch][:].astype(np.float64), 1e-6)
            ctl = SE._control(cov["control"], ch)[0] if route == "chip" else None
            sig, src = SFC.signal_track(mu, n, SE.ROUTE_CLASS[route], ctl, c, mode=mode,
                                        dnase_route="macs2_no_control", counting="extended")
            y = np.zeros(LP.ngrid(sizes[ch]), np.float32)
            y[: sig.shape[0]] = sig[: y.shape[0]]
            res[ch] = y
    LP.save_track(out, res)
    LP.write_json(str(out) + ".json", dict(pred=str(h5), counts_dtype=sorted(dtypes), covariates=c,
                                           route=route, control=cov["control"], lambda_source=src,
                                           mode=mode, pileup=PILEUP, eps=eps,
                                           seconds=time.time() - t0))
    SE.log(f"raw {cov['track']}: lambda source {src} (extended counts), {time.time() - t0:.0f}s")


SE.convert = convert_ext

if __name__ == "__main__":
    sys.exit(SE.main())
