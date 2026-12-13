"""Registration of blind looks for t434 (plan interface I5).

A look is one scoring of a blind board. Before a look, its registration (board, entry, recipe
sha256, reference, reading rule) is appended to `R/prereg/PREREG.md` and a row to
`R/prereg/LOOKS.tsv`, committed, and pushed to `origin/exp/t434-final-recipe`.

    python -m tools.t434.prereg register --look ID --board B --entry E --recipe FILE|SHA \
        --reference TEXT --rule TEXT        # appends, then commits the two files (no push)
    python -m tools.t434.prereg gate --look ID   # exit 0 only if the registration is on origin
    python -m tools.t434.prereg update --look ID [--job-ids ..] [--result-path ..] [--status ..]
    python -m tools.t434.prereg check            # every row: commit on origin, older than its jobs
    python -m tools.t434.prereg count            # looks spent (status submitted or reported)

Rows with `prereg_commit = legacy` are looks spent before this registry existed (t406). They
count, and `check` requires only that they are `reported`.
Job submit times come from the `JOBS.tsv` ledgers under `R` (interface I6); a job id in
`job_ids` is `<id>` or `<cluster>:<id>`, comma-separated.
"""
from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
RESULTS_REL = "cruxvault/results/t434"
PREREG_REL = f"{RESULTS_REL}/prereg/PREREG.md"
LOOKS_REL = f"{RESULTS_REL}/prereg/LOOKS.tsv"
REMOTE = "origin"
BRANCH = "exp/t434-final-recipe"
COLS = ["look_id", "date_utc", "board", "entry", "recipe_sha256", "prereg_commit", "job_ids",
        "result_path", "status"]
STATUSES = ("registered", "submitted", "reported")
SPENT = ("submitted", "reported")
HEX40 = re.compile(r"^[0-9a-f]{40}$")
HEX64 = re.compile(r"^[0-9a-f]{64}$")


class PreregError(Exception):
    pass


def marker(look_id: str) -> str:
    return f"<!-- look: {look_id} -->"


def _git(repo: Path, *args: str, check: bool = True) -> subprocess.CompletedProcess:
    p = subprocess.run(["git", "-C", str(repo), *args], capture_output=True, text=True)
    if check and p.returncode != 0:
        raise PreregError(f"git {' '.join(args)} failed: {p.stderr.strip()}")
    return p


def read_looks(repo: Path) -> list[dict]:
    path = repo / LOOKS_REL
    lines = path.read_text().splitlines()
    if not lines or lines[0].split("\t") != COLS:
        raise PreregError(f"{LOOKS_REL}: header must be {COLS}")
    rows = []
    for ln in lines[1:]:
        if not ln.strip():
            continue
        f = ln.split("\t")
        if len(f) != len(COLS):
            raise PreregError(f"{LOOKS_REL}: row has {len(f)} fields, want {len(COLS)}: {ln}")
        rows.append(dict(zip(COLS, f)))
    return rows


def write_looks(repo: Path, rows: list[dict]) -> None:
    out = ["\t".join(COLS)] + ["\t".join(r[c] for c in COLS) for r in rows]
    (repo / LOOKS_REL).write_text("\n".join(out) + "\n")


def _row(rows: list[dict], look_id: str) -> dict | None:
    hit = [r for r in rows if r["look_id"] == look_id]
    if len(hit) > 1:
        raise PreregError(f"look {look_id} has {len(hit)} rows")
    return hit[0] if hit else None


def recipe_sha(recipe: str) -> str:
    if HEX64.match(recipe):
        return recipe
    p = Path(recipe)
    if not p.is_file():
        raise PreregError(f"--recipe is neither a sha256 nor a file: {recipe}")
    return hashlib.sha256(p.read_bytes()).hexdigest()


def register(repo: Path, look_id: str, board: str, entry: str, recipe: str, reference: str,
             rule: str, now: dt.datetime | None = None, commit: bool = True) -> dict:
    if not re.match(r"^[A-Za-z0-9_.-]+$", look_id):
        raise PreregError(f"look id must match [A-Za-z0-9_.-]+: {look_id}")
    rows = read_looks(repo)
    if _row(rows, look_id) is not None:
        raise PreregError(f"look {look_id} is already registered")
    sha = recipe_sha(recipe)
    now = now or dt.datetime.now(dt.timezone.utc)
    date = now.strftime("%Y-%m-%dT%H:%M:%SZ")
    section = (f"\n## {date[:10]} look {look_id}\n\n{marker(look_id)}\n\n"
               f"- Registered (UTC): {date}\n- Board: {board}\n- Entry: {entry}\n"
               f"- Recipe sha256: {sha} ({recipe})\n- Reference: {reference}\n"
               f"- Reading rule: {rule}\n")
    with open(repo / PREREG_REL, "a") as fh:
        fh.write(section)
    row = dict(look_id=look_id, date_utc=date, board=board, entry=entry, recipe_sha256=sha,
               prereg_commit="pending", job_ids="", result_path="", status="registered")
    write_looks(repo, rows + [row])
    if commit:
        _git(repo, "add", "--", PREREG_REL, LOOKS_REL)
        _git(repo, "commit", "-q", "-m", f"t434 prereg: register look {look_id}", "--",
             PREREG_REL, LOOKS_REL)
    return row


def resolve_commit(repo: Path, row: dict) -> str:
    """The commit that added the look's marker to PREREG.md (the registration commit)."""
    c = row["prereg_commit"]
    if HEX40.match(c):
        return c
    out = _git(repo, "log", "--format=%H", "--reverse", "-S", marker(row["look_id"]),
               "--", PREREG_REL).stdout.split()
    if not out:
        raise PreregError(f"look {row['look_id']}: no commit adds its section to PREREG.md")
    return out[0]


def _fetch(repo: Path) -> None:
    _git(repo, "fetch", "-q", REMOTE, f"+refs/heads/{BRANCH}:refs/remotes/{REMOTE}/{BRANCH}")


def on_remote(repo: Path, commit: str) -> bool:
    ref = f"refs/remotes/{REMOTE}/{BRANCH}"
    if _git(repo, "rev-parse", "--verify", "-q", ref, check=False).returncode != 0:
        return False
    return _git(repo, "merge-base", "--is-ancestor", commit, ref, check=False).returncode == 0


def gate(repo: Path, look_id: str, fetch: bool = True) -> str:
    row = _row(read_looks(repo), look_id)
    if row is None:
        raise PreregError(f"look {look_id} is not registered in {LOOKS_REL}")
    if row["status"] not in ("registered", "submitted"):
        raise PreregError(f"look {look_id} has status {row['status']}; a look is scored once")
    if not HEX64.match(row["recipe_sha256"]):
        raise PreregError(f"look {look_id}: recipe_sha256 is not a sha256")
    commit = resolve_commit(repo, row)
    if fetch:
        _fetch(repo)
    if not on_remote(repo, commit):
        raise PreregError(f"look {look_id}: registration commit {commit[:10]} is not on "
                          f"{REMOTE}/{BRANCH}; push it first")
    return commit


def _parse_utc(s: str) -> dt.datetime:
    t = dt.datetime.fromisoformat(s.strip().replace("Z", "+00:00"))
    if t.tzinfo is None:
        raise PreregError(f"submitted_utc has no time zone: {s}")
    return t


def job_times(repo: Path) -> dict[str, list[tuple[str, dt.datetime]]]:
    """job_id -> [(cluster, submitted_utc)] from every JOBS.tsv under R."""
    out: dict[str, list[tuple[str, dt.datetime]]] = {}
    for led in sorted((repo / RESULTS_REL).rglob("JOBS.tsv")):
        lines = led.read_text().splitlines()
        if not lines:
            continue
        head = lines[0].split("\t")
        for ln in lines[1:]:
            if not ln.strip():
                continue
            r = dict(zip(head, ln.split("\t")))
            out.setdefault(r["job_id"], []).append((r["cluster"], _parse_utc(r["submitted_utc"])))
    return out


def check(repo: Path, fetch: bool = True) -> list[str]:
    rows = read_looks(repo)
    problems: list[str] = []
    seen: set[str] = set()
    live = [r for r in rows if r["prereg_commit"] != "legacy"]
    if live and fetch:
        _fetch(repo)
    jobs = job_times(repo) if live else {}
    for r in rows:
        lid = r["look_id"]
        if lid in seen:
            problems.append(f"{lid}: duplicate look id")
        seen.add(lid)
        if r["status"] not in STATUSES:
            problems.append(f"{lid}: status {r['status']!r} not in {STATUSES}")
            continue
        if r["prereg_commit"] == "legacy":
            if r["status"] != "reported":
                problems.append(f"{lid}: a legacy look must be reported")
            continue
        try:
            commit = resolve_commit(repo, r)
        except PreregError as e:
            problems.append(str(e))
            continue
        if not on_remote(repo, commit):
            problems.append(f"{lid}: registration commit {commit[:10]} is not on {REMOTE}/{BRANCH}")
            continue
        t_reg = dt.datetime.fromtimestamp(
            int(_git(repo, "show", "-s", "--format=%ct", commit).stdout.strip()), dt.timezone.utc)
        ids = [j.strip() for j in r["job_ids"].split(",") if j.strip()]
        if r["status"] in SPENT and not ids:
            problems.append(f"{lid}: status {r['status']} but no job_ids")
        for j in ids:
            cluster, _, jid = j.rpartition(":")
            hits = [(c, t) for c, t in jobs.get(jid, []) if not cluster or c == cluster]
            if not hits:
                problems.append(f"{lid}: job {j} is in no JOBS.tsv under {RESULTS_REL}")
                continue
            for c, t in hits:
                if t <= t_reg:
                    problems.append(f"{lid}: job {c}:{jid} submitted {t.isoformat()} is not after "
                                    f"its registration commit {commit[:10]} ({t_reg.isoformat()})")
    return problems


def count(repo: Path) -> int:
    return sum(r["status"] in SPENT for r in read_looks(repo))


def update(repo: Path, look_id: str, job_ids: str | None, result_path: str | None,
           status: str | None, prereg_commit: str | None) -> dict:
    rows = read_looks(repo)
    row = _row(rows, look_id)
    if row is None:
        raise PreregError(f"look {look_id} is not registered")
    if status is not None:
        if status not in STATUSES or STATUSES.index(status) < STATUSES.index(row["status"]):
            raise PreregError(f"status {row['status']} -> {status} is not allowed")
        row["status"] = status
    if job_ids is not None:
        row["job_ids"] = job_ids
    if result_path is not None:
        row["result_path"] = result_path
    if prereg_commit == "auto":
        row["prereg_commit"] = resolve_commit(repo, dict(row, prereg_commit="pending"))
    elif prereg_commit is not None:
        row["prereg_commit"] = prereg_commit
    write_looks(repo, rows)
    return row


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="tools.t434.prereg", description=__doc__.split("\n")[0])
    ap.add_argument("--repo", type=Path, default=ROOT, help=argparse.SUPPRESS)
    ap.add_argument("--no-fetch", action="store_true", help="use the local origin ref as is")
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("register")
    for k in ("--look", "--board", "--entry", "--recipe", "--reference", "--rule"):
        r.add_argument(k, required=True)
    g = sub.add_parser("gate")
    g.add_argument("--look", required=True)
    u = sub.add_parser("update")
    u.add_argument("--look", required=True)
    u.add_argument("--job-ids")
    u.add_argument("--result-path")
    u.add_argument("--status", choices=STATUSES)
    u.add_argument("--prereg-commit", help="a 40-hex sha, or 'auto'")
    sub.add_parser("check")
    sub.add_parser("count")
    a = ap.parse_args(argv)
    repo = a.repo.resolve()
    try:
        if a.cmd == "register":
            row = register(repo, a.look, a.board, a.entry, a.recipe, a.reference, a.rule)
            print(f"registered {row['look_id']} and committed; now push {BRANCH}, then run gate")
        elif a.cmd == "gate":
            c = gate(repo, a.look, fetch=not a.no_fetch)
            print(f"gate open: look {a.look}, registration {c[:10]} is on {REMOTE}/{BRANCH}")
        elif a.cmd == "update":
            row = update(repo, a.look, a.job_ids, a.result_path, a.status, a.prereg_commit)
            print("\t".join(row[c] for c in COLS))
        elif a.cmd == "check":
            problems = check(repo, fetch=not a.no_fetch)
            for p in problems:
                print("FAIL", p)
            n = len(read_looks(repo))
            print(f"check {'failed' if problems else 'passed'}: {n} looks, {len(problems)} problems")
            return 1 if problems else 0
        elif a.cmd == "count":
            print(count(repo))
    except PreregError as e:
        print(f"REFUSED: {e}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
