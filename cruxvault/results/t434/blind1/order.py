"""t434 C23: the order check of blind entry 1, run by slurm/t434/submit_blind.sh before any blind
job (and by runall.sh). Read-only: it never writes LOOKS.tsv and never opens a gate.

    python cruxvault/results/t434/blind1/order.py check [--looks blind1_moesm2,blind1_moesm4]
        [--ledger cruxvault/results/t434/blind1/JOBS.tsv] [--recipe .../recipe_v1.json] [--no-fetch]

Exit 0 only when, for every look:
  1. it has a LOOKS.tsv row with status registered or submitted (a reported look is never rescored);
  2. its recipe_sha256 equals the sha256 of the recipe file (recipe v1, 96a2e3d0...);
  3. a commit adds its marker to PREREG.md (else: registration commit missing) and that commit is on
     origin/exp/t434-final-recipe (else: unpushed);
  4. the registration commit is older than every blind job already in the ledger: each JOBS.tsv row
     whose name is not exempt (EXEMPT: the Fir ridge and the non-blind preparation, which read no
     blind row) has submitted_utc >= the commit time (else: the registration is newer than the job
     ledger, i.e. a blind job ran before it).
Prints one line per look (`ok <look> <commit> <commit time>`) or `REFUSED <reason>` lines; exit 2.

    python cruxvault/results/t434/blind1/order.py ids [--ledger JOBS.tsv]
        the blind jobs of the ledger as `<cluster>:<id>,...` (LOOKS.tsv job_ids)
"""
from __future__ import annotations

import argparse
import csv
import datetime as dt
import hashlib
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[3]
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from tools.t434 import prereg as PR  # noqa: E402

LOOKS = ("blind1_moesm2", "blind1_moesm4")
RECIPE = REPO / "cruxvault/results/t434/recipe/recipe_v1.json"
RECIPE_PREFIX = "96a2e3d0"
EXEMPT = ("t434_b1_ridge", "t434_b1_prep")     # job-name prefixes that read no blind row


def ledger_rows(path: Path) -> list[dict]:
    if not path.is_file():
        return []
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def blind_rows(rows: list[dict]) -> list[dict]:
    return [r for r in rows if not r["name"].startswith(EXEMPT)]


def check(repo: Path, looks, ledger: Path, recipe: Path, fetch: bool = True) -> tuple[list, list]:
    """(ok lines, problems). Never writes."""
    problems, ok = [], []
    sha = hashlib.sha256(Path(recipe).read_bytes()).hexdigest()
    if not sha.startswith(RECIPE_PREFIX):
        problems.append(f"recipe {recipe} has sha256 {sha[:12]}, not the frozen v1 {RECIPE_PREFIX}")
    try:
        rows = PR.read_looks(repo)
        if fetch:
            PR._fetch(repo)
    except PR.PreregError as e:
        return ok, problems + [str(e)]
    jobs = blind_rows(ledger_rows(ledger))
    for look in looks:
        row = PR._row(rows, look)
        if row is None:
            problems.append(f"registration commit missing: look {look} has no row in {PR.LOOKS_REL}")
            continue
        if row["status"] not in ("registered", "submitted"):
            problems.append(f"look {look} has status {row['status']}; a look is scored once")
            continue
        if row["recipe_sha256"] != sha:
            problems.append(f"look {look} registers recipe {row['recipe_sha256'][:12]}, not "
                            f"{Path(recipe).name} ({sha[:12]})")
        try:
            commit = PR.resolve_commit(repo, row)
        except PR.PreregError as e:
            msg = str(e)
            if "no commit adds" in msg:
                msg = f"registration commit missing: {msg}"
            elif "not on" in msg:
                msg = f"registration unpushed: {msg}"
            problems.append(msg)
            continue
        t_reg = dt.datetime.fromtimestamp(
            int(PR._git(repo, "show", "-s", "--format=%ct", commit).stdout.strip()), dt.timezone.utc)
        for j in jobs:
            t_job = PR._parse_utc(j["submitted_utc"])
            if t_job < t_reg:
                problems.append(f"registration of {look} ({commit[:10]}, {PR._utc(t_reg)}) is newer "
                                f"than the job ledger: {j['name']} ({j['cluster']}:{j['job_id']}) "
                                f"was submitted {PR._utc(t_job)}")
        ok.append(f"ok {look} {commit} {PR._utc(t_reg)}")
    return ok, problems


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sp = ap.add_subparsers(dest="cmd", required=True)
    c = sp.add_parser("check")
    c.add_argument("--looks", default=",".join(LOOKS))
    c.add_argument("--ledger", default=str(HERE / "JOBS.tsv"))
    c.add_argument("--recipe", default=str(RECIPE))
    c.add_argument("--repo", default=str(REPO))
    c.add_argument("--no-fetch", action="store_true")
    i = sp.add_parser("ids")
    i.add_argument("--ledger", default=str(HERE / "JOBS.tsv"))
    a = ap.parse_args(argv)
    if a.cmd == "ids":
        print(",".join(f"{r['cluster']}:{r['job_id']}" for r in blind_rows(ledger_rows(Path(a.ledger)))))
        return 0
    ok, problems = check(Path(a.repo), [x for x in a.looks.split(",") if x], Path(a.ledger),
                         Path(a.recipe), fetch=not a.no_fetch)
    for line in ok:
        print(line)
    for p in problems:
        print(f"REFUSED {p}")
    return 2 if problems else 0


if __name__ == "__main__":
    sys.exit(main())
