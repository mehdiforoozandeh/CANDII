"""t434 next/proto_height: the hidden-library core of a model at a CHANGED request (covariate sweep).

    python proto_height_sweep.py --dlog2 X --flip-run-type 0|1 -- <arguments of shrink_train.py core>

Runs `shrink_train.py core` (same folder) with `tools.t434.core.request_values` patched: the
request's log2_depth gets + X, with --flip-run-type 1 the run_type_pe flag is inverted, and with
--flip-run-type 2 every covariate of the request is the library's own record (not the class-typical value). The core
is a density relative to a uniform library at the requested depth, so a model whose mean is exactly
proportional to depth returns the same core at every X. Nothing else changes: the inputs, the
library's fragment length and its deduplication record are those of the library.
"""
import argparse
import sys
from pathlib import Path


def main() -> int:
    cut = sys.argv.index("--")
    p = argparse.ArgumentParser()
    p.add_argument("--dlog2", type=float, default=0.0)
    p.add_argument("--flip-run-type", type=int, default=0)
    p.add_argument("--own-cols", default="", help="covariates taken from the library's own record")
    p.add_argument("--entry", default="shrink", choices=("shrink", "core"),
                   help="shrink: shrink_train.py core (a hidden training library); core: "
                        "tools.t434.core predict (a validation target)")
    a = p.parse_args(sys.argv[1:cut])
    rest = sys.argv[cut + 1:]
    kit = Path(rest[rest.index("--kit") + 1])
    for q in (kit / "src", kit / "tools", kit):
        if str(q) not in sys.path:
            sys.path.insert(0, str(q))
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from minicandi import contract as K
    from tools.t434 import core as CO
    import shrink_train as ST
    orig = CO.request_values
    i_d, i_pe = K.META_COLUMNS.index("log2_depth"), K.META_COLUMNS.index("run_type_pe")

    def patched(pr, row, stats_tables, kit_):
        _, fed = orig(pr, row, stats_tables, kit_)
        fed = list(fed)
        if a.flip_run_type == 2:            # every covariate is the library's own record
            fed = [float(x) for x in pr.ds.encoder.c_out(row)]
        fed[i_d] += a.dlog2
        if a.own_cols:
            own = [float(x) for x in pr.ds.encoder.c_out(row)]
            for c in a.own_cols.split(","):
                fed[K.META_COLUMNS.index(c)] = own[K.META_COLUMNS.index(c)]
        if a.flip_run_type == 1:
            fed[i_pe] = 0.0 if fed[i_pe] > 0.5 else 1.0
        return dict(enumerate(fed)), fed

    CO.request_values = patched
    if a.entry == "core":
        return CO.main(["predict", *rest])
    return ST.main(["core", *rest])


if __name__ == "__main__":
    sys.exit(main())
