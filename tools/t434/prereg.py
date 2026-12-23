"""Registration of blind looks for t434 (plan interface I5).

A look is one scoring of a blind board. Before a look, its registration (board, entry, recipe
sha256, reference, reading rule) is appended to `R/prereg/PREREG.md` and a row to
`R/prereg/LOOKS.tsv`, committed, and pushed to `origin/exp/t434-final-recipe`.

    python -m tools.t434.prereg register --look ID --board B --entry E --recipe FILE|SHA \
        --reference TEXT --rule TEXT        # appends, then commits the two files (no push)
    python -m tools.t434.prereg gate --look ID   # exit 0 only if the registration is on origin;
                                                 # writes gate_open_utc into the row (first gate)
    python -m tools.t434.prereg update --look ID [--job-ids ..] [--result-path ..] [--status ..]
    python -m tools.t434.prereg check            # commit on origin < gate open < every sacct Submit
    python -m tools.t434.prereg count            # looks spent (status submitted or reported)

Rows with `prereg_commit = legacy` are looks spent before this registry existed (t406). They
count, and `check` requires only that they are `reported`.
A registration commit is valid only when it adds the look's marker to PREREG.md (`git log -S`)
and is reachable from `origin/exp/t434-final-recipe`. `gate_open_utc` is the time the gate saw
the commit on origin: the best measurable upper bound on the push time. `check` reads each job's
`Submit` from sacct (UTC), never from a ledger; a job id in `job_ids` is `<cluster>:<id>`,
comma-separated.
"""
from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import re
import subprocess
import sys
from pathlib import Path

from tools.t434 import budget

ROOT = Path(__file__).resolve().parents[2]
RESULTS_REL = "cruxvault/results/t434"
PREREG_REL = f"{RESULTS_REL}/prereg/PREREG.md"
LOOKS_REL = f"{RESULTS_REL}/prereg/LOOKS.tsv"
REMOTE = "origin"
BRANCH = "exp/t434-final-recipe"
COLS = ["look_id", "date_utc", "board", "entry", "recipe_sha256", "prereg_commit", "job_ids",
        "result_path", "status", "gate_open_utc"]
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
               prereg_commit="pending", job_ids="", result_path="", status="registered",
               gate_open_utc="")
    write_looks(repo, rows + [row])
    if commit:
        _git(repo, "add", "--", PREREG_REL, LOOKS_REL)
        _git(repo, "commit", "-q", "-m", f"t434 prereg: register look {look_id}", "--",
             PREREG_REL, LOOKS_REL)
    return row


def marker_commits(repo: Path, look_id: str) -> list[str]:
    """Commits that change the count of the look's marker in PREREG.md, oldest first."""
    return _git(repo, "log", "--format=%H", "--reverse", "-S", marker(look_id),
                "--", PREREG_REL).stdout.split()


def resolve_commit(repo: Path, row: dict, commit: str | None = None) -> str:
    """The registration commit: it adds the look's marker and is on origin, else refuse."""
    lid = row["look_id"]
    adds = marker_commits(repo, lid)
    if not adds:
        raise PreregError(f"look {lid}: no commit adds its section to PREREG.md")
    c = commit if commit is not None else row["prereg_commit"]
    if c in ("", "pending", "auto"):
        c = adds[0]
    full = _git(repo, "rev-parse", "--verify", "-q", f"{c}^{{commit}}", check=False).stdout.strip()
    if full not in adds:
        raise PreregError(f"look {lid}: commit {c[:10]} does not add the look's marker to PREREG.md")
    if not on_remote(repo, full):
        raise PreregError(f"look {lid}: registration commit {full[:10]} is not on "
                          f"{REMOTE}/{BRANCH}; push it first")
    return full


def _fetch(repo: Path) -> None:
    _git(repo, "fetch", "-q", REMOTE, f"+refs/heads/{BRANCH}:refs/remotes/{REMOTE}/{BRANCH}")


def on_remote(repo: Path, commit: str) -> bool:
    ref = f"refs/remotes/{REMOTE}/{BRANCH}"
    if _git(repo, "rev-parse", "--verify", "-q", ref, check=False).returncode != 0:
        return False
    return _git(repo, "merge-base", "--is-ancestor", commit, ref, check=False).returncode == 0


def _utc(t: dt.datetime) -> str:
    return t.astimezone(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def gate(repo: Path, look_id: str, fetch: bool = True, now: dt.datetime | None = None) -> str:
    rows = read_looks(repo)
    row = _row(rows, look_id)
    if row is None:
        raise PreregError(f"look {look_id} is not registered in {LOOKS_REL}")
    if row["status"] not in ("registered", "submitted"):
        raise PreregError(f"look {look_id} has status {row['status']}; a look is scored once")
    if not HEX64.match(row["recipe_sha256"]):
        raise PreregError(f"look {look_id}: recipe_sha256 is not a sha256")
    if fetch:
        _fetch(repo)
    commit = resolve_commit(repo, row)
    if row["gate_open_utc"] in ("", "-"):
        row["gate_open_utc"] = _utc(now or dt.datetime.now(dt.timezone.utc))
        write_looks(repo, rows)
    return commit


def _parse_utc(s: str) -> dt.datetime:
    t = dt.datetime.fromisoformat(s.strip().replace("Z", "+00:00"))
    return t if t.tzinfo else t.replace(tzinfo=dt.timezone.utc)


def sacct_submit(cluster: str, ids: list[str]) -> dict[str, list[dt.datetime]]:
    """job id -> Submit times (UTC) of its allocations (array tasks), read from sacct."""
    out: dict[str, list[dt.datetime]] = {}
    text = budget.sacct(cluster, ["-j", ",".join(ids), "--format=JobID,Submit"])
    for ln in text.splitlines():
        f = ln.strip().split("|")
        if len(f) < 2 or not f[0] or "." in f[0] or f[1] in ("", "Unknown", "None"):
            continue
        out.setdefault(f[0].split("_")[0], []).append(_parse_utc(f[1]))
    return out


def check(repo: Path, fetch: bool = True) -> list[str]:
    rows = read_looks(repo)
    problems: list[str] = []
    seen: set[str] = set()
    if fetch and any(r["prereg_commit"] != "legacy" for r in rows):
        _fetch(repo)
    todo: list[tuple[dict, str, dt.datetime, list[tuple[str, str]]]] = []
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
        except (PreregError, budget.BudgetError) as e:
            problems.append(str(e))
            continue
        t_reg = dt.datetime.fromtimestamp(
            int(_git(repo, "show", "-s", "--format=%ct", commit).stdout.strip()), dt.timezone.utc)
        ids = [j.strip() for j in r["job_ids"].split(",") if j.strip()]
        if r["status"] in SPENT and not ids:
            problems.append(f"{lid}: status {r['status']} but no job_ids")
        if not ids:
            continue
        if r["gate_open_utc"] in ("", "-"):
            problems.append(f"{lid}: has jobs but no gate_open_utc; the gate never opened")
            continue
        t_gate = _parse_utc(r["gate_open_utc"])
        if t_gate < t_reg:
            problems.append(f"{lid}: gate open {_utc(t_gate)} precedes the push of registration "
                            f"commit {commit[:10]} ({_utc(t_reg)})")
            continue
        pairs = []
        for j in ids:
            cluster, sep, jid = j.partition(":")
            if not sep or cluster not in budget.CLUSTERS:
                problems.append(f"{lid}: job {j} must be <cluster>:<id>, cluster in {budget.CLUSTERS}")
                continue
            pairs.append((cluster, jid))
        todo.append((r, commit, t_gate, pairs))
    by_cluster: dict[str, set[str]] = {}
    for _, _, _, pairs in todo:
        for c, j in pairs:
            by_cluster.setdefault(c, set()).add(j)
    submits: dict[tuple[str, str], list[dt.datetime]] = {}
    for c, ids in sorted(by_cluster.items()):
        try:
            for jid, ts in sacct_submit(c, sorted(ids)).items():
                submits[(c, jid)] = ts
        except budget.BudgetError as e:
            problems.append(f"cannot read Submit times: {e}")
    for r, commit, t_gate, pairs in todo:
        for c, jid in pairs:
            ts = submits.get((c, jid))
            if not ts:
                problems.append(f"{r['look_id']}: job {c}:{jid} has no sacct record")
                continue
            early = min(ts)
            if early < t_gate:
                problems.append(f"{r['look_id']}: job {c}:{jid} Submit {_utc(early)} precedes "
                                f"gate open {_utc(t_gate)}")
    return problems


def count(repo: Path) -> int:
    return sum(r["status"] in SPENT for r in read_looks(repo))


def update(repo: Path, look_id: str, job_ids: str | None, result_path: str | None,
           status: str | None, prereg_commit: str | None, fetch: bool = True) -> dict:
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
    if prereg_commit is not None:
        if fetch:
            _fetch(repo)
        row["prereg_commit"] = resolve_commit(repo, row, prereg_commit)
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
            print(f"gate open: look {a.look}, registration {c[:10]} is on {REMOTE}/{BRANCH}; "
                  f"commit the gate_open_utc of {LOOKS_REL} with the look's jobs")
        elif a.cmd == "update":
            row = update(repo, a.look, a.job_ids, a.result_path, a.status, a.prereg_commit,
                         fetch=not a.no_fetch)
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
    except (PreregError, budget.BudgetError) as e:
        print(f"REFUSED: {e}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
