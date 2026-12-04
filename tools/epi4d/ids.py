"""Stable identifiers, seeds and store paths of Epi4D (DESIGN.md section 1).

measurement_id("ENCODE|ENCSR141UTI")  -> "ENCODE.ENCSR141UTI.pooled"
view_id(mid, "depth50", 1)            -> "<mid>.depth50.v1"
seed(view_id)                         -> first 4 bytes of sha256(view_id), big-endian
view_path(root, view_id, half)        -> <root>/<mid>/<view>.v<version>[.pr1|.pr2].h5

Every seed comes from a hash of a stable key, never from a counter, so building one view never
changes another.
"""
from __future__ import annotations

import hashlib
import re
import sys
from pathlib import Path

ID_RE = re.compile(r"^[A-Za-z0-9._-]+$")
_BAD = re.compile(r"[^A-Za-z0-9._-]")
_VIEW_RE = re.compile(r"^[A-Za-z0-9_-]+$")
HALVES = ("pr1", "pr2")


def measurement_id(uid: str) -> str:
    """The unit table's uid with '|' replaced by '.', any other character outside
    [A-Za-z0-9._-] replaced by '_', plus '.pooled'."""
    if not uid:
        raise ValueError("empty uid")
    return _BAD.sub("_", uid.replace("|", ".")) + ".pooled"


def view_id(measurement_id: str, view: str, version) -> str:
    if not ID_RE.match(measurement_id):
        raise ValueError(f"bad measurement_id {measurement_id!r}")
    if not _VIEW_RE.match(view):
        raise ValueError(f"bad view name {view!r}")
    v = int(version)
    if v < 1:
        raise ValueError(f"bad view version {version!r}")
    return f"{measurement_id}.{view}.v{v}"


def parse_view_id(vid: str) -> tuple[str, str, int]:
    """Inverse of view_id: (measurement_id, view, version)."""
    parts = vid.rsplit(".", 2)
    if len(parts) != 3 or not parts[2].startswith("v") or not parts[2][1:].isdigit():
        raise ValueError(f"bad view_id {vid!r}")
    mid, view, ver = parts[0], parts[1], int(parts[2][1:])
    if view_id(mid, view, ver) != vid:
        raise ValueError(f"bad view_id {vid!r}")
    return mid, view, ver


def seed(view_id: str) -> int:
    return int.from_bytes(hashlib.sha256(view_id.encode()).digest()[:4], "big")


def view_path(store_root, view_id: str, half: str | None = None) -> Path:
    mid, view, ver = parse_view_id(view_id)
    if half is None:
        name = f"{view}.v{ver}.h5"
    elif half in HALVES:
        name = f"{view}.v{ver}.{half}.h5"
    else:
        raise ValueError(f"bad half {half!r}; expected one of {HALVES}")
    return Path(store_root) / mid / name


def sha256_file(path, chunk: int = 1 << 20) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(chunk), b""):
            h.update(block)
    return h.hexdigest()


def main(argv=None) -> int:
    """python -m epi4d.ids <uid> [<view> <version>]: print the ids, seed and relative path."""
    argv = list(sys.argv[1:] if argv is None else argv)
    if len(argv) not in (1, 3):
        print(main.__doc__, file=sys.stderr)
        return 2
    mid = measurement_id(argv[0])
    print(f"measurement_id\t{mid}")
    if len(argv) == 3:
        vid = view_id(mid, argv[1], argv[2])
        print(f"view_id\t{vid}\nseed\t{seed(vid)}\npath\t{view_path('.', vid)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
