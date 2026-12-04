"""Rebuild index.html from deck_src.html by embedding the numbers as DATA (prezit paper arc).

Inputs (vault-relative):
  results/t405/split/audit/summary.json   arm sizes, balance, near-duplicates, per-assay counts
                                          (made by audit/summarize.py from configs/epi4d_v1 and the audit tables)
  results/t405/split/literature.json      EIC, AlphaGenome 2, eDICE, Corgi split facts and the comparison grid

    python build_deck.py
"""
import hashlib, json, pathlib

HERE = pathlib.Path(__file__).resolve().parent
VAULT = HERE.parent.parent
read = []


def load(rel):
    p = VAULT / rel
    read.append(p)
    return json.loads(p.read_bytes().decode("utf-8"))


s = load("results/t405/split/audit/summary.json")
lit = load("results/t405/split/literature.json")
A = s["arms"]
MINOR = ["H2AFZ", "H3K79me2", "H4K20me1", "H3K4me2", "H3K9ac", "POLR2A"]
assays = sorted(s["per_assay"]["train"], key=lambda a: -s["per_assay"]["train"][a])
data = {
    "cat": s["catalogue"],
    "arms": {k: {"m": v["measurements"], "ct": v["cell_types"], "cancer": v["cancer_share"]} for k, v in A.items()},
    "donor_sa": s["set_aside_donor"],
    "sa_rule": s["set_aside_by_rule"],
    "smd": s["smd"],
    "null": {"exceed": s["null_exceed"], "cells": s["null_cells"]},
    "polr2a": s["polr2a_single_end"],
    # the assay is named by the summary key itself (polr2a_single_end), so the deck never types it
    "polr2a_assay": next(a for a in s["per_assay"]["train"] if a.lower() == "polr2a_single_end".split("_")[0]),
    "near": {"strict": s["near_dup_strict"]["test_a"], "strict_ct": s["near_dup_strict"]["cell_types"],
             "loose": s["near_dup"]["test_a"]},
    "sib": s["test_b_sibling"],
    "kept": s["test_b_kept_assays"],
    "assays": assays,
    "per_assay": {arm: [s["per_assay"][arm].get(a, 0) for a in assays] for arm in ("test_a", "test_b")},
    "eic": lit["eic"], "ag2": lit["ag2"], "corgi": lit["corgi"],
    "grid": lit["grid"],
}

def in_vault(p):
    try:
        return p.relative_to(VAULT).as_posix()
    except ValueError:
        return None

src_path = HERE / "deck_src.html"
read += [p for p in (pathlib.Path(__file__).resolve(), src_path) if in_vault(p)]
sources = {in_vault(p): hashlib.sha256(p.read_bytes()).hexdigest() for p in read}
src = src_path.read_bytes().decode("utf-8")
assert src.count("__DATA__") == 1 and src.count("__SOURCES__") == 1
out = src.replace("__SOURCES__", json.dumps(sources, sort_keys=True))
out = out.replace("__DATA__", json.dumps(data, separators=(",", ":")))
(HERE / "index.html").write_bytes(out.encode("utf-8"))
print(f"wrote {HERE / 'index.html'}: {len(sources)} source file(s)")
