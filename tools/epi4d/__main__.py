"""Command dispatcher: `PYTHONPATH=tools python -m epi4d <verb> [args...]`.

Each verb maps to a module of this package by name and is imported only when it is called, so a
verb whose module is not written yet fails only when it is used. A verb runs `<module>.main(argv)`;
a `*-check` verb runs `<module>.check_main(argv)`. Both return an exit code.
"""
from __future__ import annotations

import importlib
import sys

# verb -> (module, function)
VERBS = {
    "scope": ("scope", "main"),
    "groups": ("groups", "main"),
    "inputs": ("inputs", "main"),
    "split": ("split", "main"),
    "split-check": ("split", "check_main"),
    "canary": ("canary", "main"),
    "canary-check": ("canary", "check_main"),
    "catalogue-check": ("catalogue", "check_main"),
    "config-check": ("config", "check_main"),
    "registry": ("registry", "main"),
    "build": ("build", "main"),
    "verify": ("verify", "main"),
    "gate": ("gates", "main"),
    "collect": ("collect", "main"),
}


def usage() -> str:
    return "usage: python -m epi4d <verb> [args...]\nverbs: " + ", ".join(VERBS)


def main(argv=None) -> int:
    argv = list(sys.argv[1:] if argv is None else argv)
    if not argv or argv[0] in ("-h", "--help"):
        print(usage())
        return 0 if argv else 2
    verb, rest = argv[0], argv[1:]
    if verb not in VERBS:
        print(f"unknown verb {verb!r}\n{usage()}", file=sys.stderr)
        return 2
    mod_name, fn_name = VERBS[verb]
    try:
        mod = importlib.import_module(f"epi4d.{mod_name}")
    except ModuleNotFoundError as e:
        if e.name != f"epi4d.{mod_name}":
            raise
        print(f"verb {verb!r}: module epi4d.{mod_name} is not written yet", file=sys.stderr)
        return 2
    fn = getattr(mod, fn_name, None)
    if fn is None:
        print(f"verb {verb!r}: epi4d.{mod_name} has no {fn_name}()", file=sys.stderr)
        return 2
    rc = fn(rest)
    return int(rc or 0)


if __name__ == "__main__":
    sys.exit(main())
