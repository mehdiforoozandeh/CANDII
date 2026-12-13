"""t412 covfx: one transform module per covariate of the average-transform generator.

Each module follows the contract in `.orchestrate/plan.md` ("Transform module contract"); the
shared harness is `t412.covfx.common`. `REGISTRY` maps name -> module for every transform
module that exists; it is built lazily (PEP 562) so `python -m t412.covfx.common` does not
import `common` twice.
"""
import importlib

NAMES = ("depth", "dedup", "mapq", "readlen", "runtype", "labplat", "library")

_REGISTRY = None


def _build() -> dict:
    reg = {}
    for n in NAMES:
        full = f"{__name__}.{n}"
        try:
            reg[n] = importlib.import_module(full)
        except ModuleNotFoundError as e:
            if e.name != full:      # the module exists but one of its imports is missing
                raise
    return reg


def __getattr__(attr):
    global _REGISTRY
    if attr == "REGISTRY":
        if _REGISTRY is None:
            _REGISTRY = _build()
        return _REGISTRY
    raise AttributeError(f"module {__name__!r} has no attribute {attr!r}")


def get(name: str):
    """The transform module `name`; KeyError if it does not exist."""
    return __getattr__("REGISTRY")[name]


def stage_of(module, covariate: str) -> str:
    """The stage of `covariate` in `module`: `STAGE` itself when it is a str, else
    `STAGE[covariate]`."""
    st = module.STAGE
    return st if isinstance(st, str) else st[covariate]
