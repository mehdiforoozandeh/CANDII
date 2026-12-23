"""Copy into sources/ the inputs of the deck that are not files of this vault on this branch.

`crux deck --verify` can only re-read files inside the vault, so the build reads these copies.
  1. Result files of two lead branches (read with `git show`, byte for byte).
  2. The rows of the imputation-correction-calibration board and our two older blind rows, from
     `leaderboard/` at the repository root (outside the vault), reduced to their metrics, plus
     the rank that `tools/leaderboard.py position` prints.
sources/SNAPSHOT.json records the commit of every branch file. Run from the repository root:

    PYTHONPATH=$PWD/src:$PWD python cruxvault/presentations/t434-minicandi-architecture/snapshot.py
"""
import glob, json, pathlib, subprocess, sys

HERE = pathlib.Path(__file__).resolve().parent
REPO = HERE.parents[2]
OUT = HERE / "sources"
OUT.mkdir(exist_ok=True)
git = lambda *a: subprocess.run(["git", *a], cwd=REPO, check=True, capture_output=True).stdout  # noqa: E731

BRANCH_FILES = [
    ("origin/exp/t434-lead-xcell-blendfix", "cruxvault/results/t434/leads/xcell-blendfix/tables/gw_board.tsv", "blendfix_gw_board.tsv"),
    ("origin/exp/t434-lead-xcell-blendfix", "cruxvault/results/t434/leads/xcell-blendfix/factors_gw.json", "blendfix_factors_gw.json"),
    ("origin/exp/t434-lead-xcell-blendfix", "cruxvault/results/t434/leads/xcell-blendfix/RESULT.md", "blendfix_RESULT.md"),
    ("origin/exp/t434-lead-xcell-diagnosis", "cruxvault/results/t434/leads/xcell-diagnosis/RESULT.md", "diagnosis_RESULT.md"),
    ("origin/exp/t434-lead-height-shift", "cruxvault/results/t434/leads/height-shift/DIAGNOSIS.md", "heightshift_DIAGNOSIS.md"),
]
snap = {"branch_files": []}
for br, path, name in BRANCH_FILES:
    (OUT / name).write_bytes(git("show", f"{br}:{path}"))
    snap["branch_files"].append({"copy": f"sources/{name}", "branch": br, "path": path,
                                 "commit": git("rev-parse", br).decode().strip()})

reg = json.loads((REPO / "leaderboard/registry.json").read_text())["schema_metrics"]["icc_v1"]
rows = {}
for f in sorted(glob.glob(str(REPO / "leaderboard/schema_rows/icc.p256/*/*.json"))):
    r = json.loads(pathlib.Path(f).read_text())
    rows[r["method"]] = {"file": str(pathlib.Path(f).relative_to(REPO)), "kind": r["kind"], "n_seeds": r["n_seeds"],
                         "label": r.get("label", ""), "capabilities": r.get("capabilities"),
                         "metrics": {k: {"mean": v["mean"], "sd": v["sd"]} for k, v in r["metrics"].items()}}
pos = subprocess.run([sys.executable, "tools/leaderboard.py", "position", "--board", "icc.p256",
                      "--method", "miniCANDI-ensemble3"], cwd=REPO, capture_output=True, text=True, check=True).stdout.split()
eic = {}
for f in sorted(glob.glob(str(REPO / "leaderboard/schema_rows/eic.challenge/*/mini*.json"))):
    r = json.loads(pathlib.Path(f).read_text())
    view = pathlib.Path(f).parent.name
    eic[view] = {"file": str(pathlib.Path(f).relative_to(REPO)), "label": r.get("label", ""), "date": r.get("date"),
                 "position": r["position"], "n_entries": r["n_entries"], "combined_rank": r["combined_rank"], "n_rows_in_view": len(glob.glob(str(pathlib.Path(f).parent / "*.json")))}
(OUT / "leaderboard_rows.json").write_text(json.dumps(
    {"icc_schema_metrics": reg, "icc_rows": rows, "icc_position_ensemble3": int(pos[0]),
     "icc_position_command": "python tools/leaderboard.py position --board icc.p256 --method miniCANDI-ensemble3",
     "eic_minicandi_rows": eic}, indent=1, sort_keys=True) + "\n")
import shutil
RS = REPO / "cruxvault/INSTRUCTIONS/t434_final_recipe/run_state/longrun"
for name in ("DECISIONS.md", "LOG.md", "STATE.md"):          # the run-state files change often: keep the copy read here
    shutil.copyfile(RS / name, OUT / f"longrun_{name}")
# The log rotates when it grows: an older part holds settled rows word for word. Copy every part,
# or a rotation silently drops claims the deck quotes and the build breaks for the wrong reason.
for old_part in sorted(OUT.glob("longrun_LOG-*.md")):
    old_part.unlink()
snap["log_parts"] = []
for part in sorted((RS / "log").glob("LOG-*.md")):
    shutil.copyfile(part, OUT / f"longrun_{part.name}")
    snap["log_parts"].append(f"sources/longrun_{part.name}")
snap["longrun_copied_from"] = "cruxvault/INSTRUCTIONS/t434_final_recipe/run_state/longrun/{DECISIONS,LOG,STATE}.md"
snap["leaderboard_head"] = git("rev-parse", "HEAD").decode().strip()
(OUT / "SNAPSHOT.json").write_text(json.dumps(snap, indent=1) + "\n")
print(json.dumps(snap, indent=1)); print(json.dumps(eic, indent=1)[:2500])
