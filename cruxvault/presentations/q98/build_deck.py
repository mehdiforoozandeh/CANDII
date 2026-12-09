"""Rebuild index.html from deck_src.html (paper arc, anchor q98: Max's measurement-model head vs
miniCANDI). Every number is read from results/t408/summary.json (written by that folder's
runall.sh); the deck-sources manifest records the sha256 of every file read.

    python build_deck.py
"""
import hashlib, json, pathlib

HERE = pathlib.Path(__file__).resolve().parent
VAULT = HERE.parents[1]
read = []


def load(rel):
    p = VAULT / rel
    read.append(p)
    return json.loads(p.read_bytes().decode("utf-8"))


data = load("results/t408/summary.json")
src_path = HERE / "deck_src.html"
read += [pathlib.Path(__file__).resolve(), src_path]
sources = {p.relative_to(VAULT).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest() for p in read}
src = src_path.read_bytes().decode("utf-8")
assert src.count("__DATA__") == 1 and src.count("__SOURCES__") == 1
out = src.replace("__SOURCES__", json.dumps(sources, sort_keys=True))
out = out.replace("__DATA__", json.dumps(data, separators=(",", ":")))
(HERE / "index.html").write_bytes(out.encode("utf-8"))
print(f"wrote {HERE / 'index.html'}: {len(sources)} source file(s)")
