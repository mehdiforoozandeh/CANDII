"""t401: copy an eval set onto another tables version that holds the same rows.

    python slurm/t401/retarget_evalset.py <base evalset.json> <new tables dir> <out evalset.json>

Only `tables`, `tables_dir` and `tables_sha256` change; regions, targets and pairs are kept, so
the two count conventions are scored on the same bins and the same tracks. Refuses when the
measurement ids or columns 1-39 of `measurements.tsv` differ (t400 kept them byte-identical).
`scorable.tsv` and `non_scorable_assays.tsv` are copied beside the new eval set.
"""
import json
import shutil
import sys
from pathlib import Path

sys.path.insert(0, "tools")
from minicandi.dataset import tables_sha256  # noqa: E402

base, tables, out = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
ev = json.loads(base.read_text())


def head(p):
    return [ln.split("\t")[:39] for ln in Path(p).read_text().splitlines()]


old = Path(ev["tables_dir"]) / "measurements.tsv"
if head(old) != head(tables / "measurements.tsv"):
    sys.exit(f"columns 1-39 of measurements.tsv differ between {old} and {tables}")
ev["tables"] = tables.name
ev["tables_dir"] = str(tables)
ev["tables_sha256"] = tables_sha256(tables)
out.parent.mkdir(parents=True, exist_ok=True)
out.write_text(json.dumps(ev, indent=1) + "\n")
for name in ("scorable.tsv", "non_scorable_assays.tsv"):
    if (base.parent / name).is_file():
        shutil.copy2(base.parent / name, out.parent / name)
print(f"[t401] wrote {out} tables_sha256={ev['tables_sha256']}")
