"""t434 (plan I8, chunk C4b): row builders for the two schema boards of tools/leaderboard.py.

Every value in a row is read from a file the row's `provenance` names; nothing is typed in.

    P -m tools.t434.board_rows icc --scores s0.json [s1.json s2.json] --method M \
        --kind model|ablation|rival [--family F] [--label L] [--board B] --out row.json
    P -m tools.t434.board_rows eic --view validation|moesm2|moesm4 --board-stats board_stats.tsv \
        --board-tsv board_<view>.tsv --published <table.csv> --method M [--look ID] [--label L] \
        --out row.json
    P -m tools.t434.board_rows entrants --view V --published <table.csv> --out-dir DIR
    P -m tools.t434.board_rows first --published-dir DIR --work DIR [--date YYYY-MM-DD]

`icc`      one method's seed values of the 15 icc_v1 keys (cruxvault/results/t408/summarize.py:
           each value is the scorer's `macro`, the counts_log1p block's macro for the two specific
           metrics, and correction_crps_model_scale_error = macro(correction_crps_model) -
           macro(correction_crps_model_oracle_scaled)); mean and sample SD over seeds.
           --board names the icc_v1 board the row is built for (default icc.p256, tables
           eic_v1_3; icc.p256.v1_7 is the same board on tables eic_v1_7_acc34of34). The scores
           must carry that board's frozen eval-set and tables hashes; another board's are refused.
`eic`      one of our earlier challenge entries, from the board files its scoring wrote:
           validation: board_validation.tsv (score_entry.collect_validation) holds the
           leaderboard_position row and the per-experiment rows; blind: board_stats.tsv
           (tools/t399/board_stats.py, scope all_published) holds position and median nMSE,
           board_<view>.tsv (score_entry collect) the per-experiment rows. A blind row must name a
           look of cruxvault/results/t434/prereg/LOOKS.tsv registered for that view.
`entrants` the published entrants of one view, ranked alone in their published field (no entry
           added) by eic_score.global_ranks, the organizers' rule; position_range is the
           entrant's [best, worst] rank over the published bootstrap resamples (a tie spans its group).
`first`    builds and stamps (tools/leaderboard.py add) every first row of C4b.

Field definitions on eic rows (registry `schema_metrics.eic_position_v1`):
  position             the organizers' leaderboard position (global_ranks `position`)
  n_entries            the size of the field ranked (published entrants, plus the entry if any)
  combined_rank        the organizers' ranking statistic `rank_stat` (the second-best of the ten
                       bootstrap ranks)
  median_gwcorr        median over experiments of gwcorr (our entries: the value of the board
                       file; entrants: the mean over the published bootstraps)
  median_nmse          median over experiments of mse / var(truth); null for entrants (the
                       published tables carry no truth variance)
  mse1obs_median_rank  median over experiments of 1 + the number of published entrants with a
                       lower mse1obs (bootstrap mean), the rank the board files report
  floored_mean_raw_r2  null: no first row has a file with it
"""
from __future__ import annotations

import argparse
import csv
import datetime as dt
import hashlib
import json
import math
import re
import statistics
import subprocess
import sys
from pathlib import Path
from typing import Any, Dict, List, Mapping, Optional, Sequence

REPO = Path(__file__).resolve().parents[2]
TOOLS = REPO / "tools"
if str(TOOLS) not in sys.path:
    sys.path.insert(0, str(TOOLS))

import leaderboard as LB  # noqa: E402

ICC_BOARD = "icc.p256"
ICC_BOARD_V1_7 = "icc.p256.v1_7"   # the complete EIC dataset, tables eic_v1_7_acc34of34 (D270)
EIC_BOARD = "eic.challenge"
BOARD_STATS_PY = REPO / "tools/t399/board_stats.py"
LOOKS_TSV = REPO / "cruxvault/results/t434/prereg/LOOKS.tsv"

# summarize.py's derived key (the only one not read straight from the score json)
DERIVED = {"correction_crps_model_scale_error":
           ("correction_crps_model", "correction_crps_model_oracle_scaled")}

PUBLISHED_NAME = {"validation": "13059_2023_2915_MOESM6_ESM.csv",
                  "moesm2": "13059_2023_2915_MOESM2_ESM.csv",
                  "moesm4": "13059_2023_2915_MOESM4_ESM.csv"}
# Where the pinned tables live (cluster copies; tools/eic_entry/score_entry.py BOARDS, MOESM6).
PUBLISHED_HOME = {"validation": "fir:/project/def-maxwl/mforooz/ONION/eic/published/",
                  "moesm2": "nibi:/project/def-maxwl/mforooz/ONION/eic/published/",
                  "moesm4": "nibi:/project/def-maxwl/mforooz/ONION/eic/published/"}


class RowError(SystemExit):
    def __init__(self, msg: str) -> None:
        super().__init__(f"board_rows: {msg}")


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def rel(path: Path) -> str:
    path = Path(path).resolve()
    try:
        return str(path.relative_to(REPO))
    except ValueError:
        return str(path)


def board_spec(bid: str) -> Dict[str, Any]:
    boards = LB.load_json(LB.DEFAULT_ROOT / "boards.json")
    return LB.schema_boards(boards)[bid]


def icc_keys() -> List[str]:
    reg = LB.load_json(LB.DEFAULT_ROOT / "registry.json")
    return [m["key"] for m in LB.schema_metric_specs(reg, LB.ROW_SCHEMA_ICC)]


# ---------------------------------------------------------------------------------------- icc
def icc_macro(score: Mapping[str, Any], key: str) -> float:
    """summarize.py's `macro`: the counts_log1p block's macro where there is one."""
    if key in DERIVED:
        a, b = DERIVED[key]
        return icc_macro(score, a) - icc_macro(score, b)
    v = score[key]
    if "counts_log1p" in v:
        v = v["counts_log1p"]
    return float(v["macro"])


def manifest_sha(path: Path) -> Optional[str]:
    """The sha256 MANIFEST.tsv beside a results folder records for `path`, if any."""
    for d in (path.parent, path.parent.parent):
        man = d / "MANIFEST.tsv"
        if man.exists():
            key = str(path.resolve().relative_to(d.resolve()))
            for r in csv.DictReader(open(man), delimiter="\t"):
                if r.get("path") in (key, f"./{key}"):
                    return r.get("sha256")
    return None


def icc_boards() -> List[str]:
    """Every schema board that takes icc_v1 rows (one per tables version)."""
    boards = LB.load_json(LB.DEFAULT_ROOT / "boards.json")
    return sorted(b for b, s in LB.schema_boards(boards).items()
                  if s["row_schema"] == LB.ROW_SCHEMA_ICC)


def build_icc(scores: Sequence[Path], method: str, kind: str, family: Optional[str] = None,
              label: Optional[str] = None, board: str = ICC_BOARD) -> Dict[str, Any]:
    if board not in icc_boards():
        raise RowError(f"`{board}` is not an icc_v1 board ({', '.join(icc_boards())})")
    spec = board_spec(board)
    frozen = spec["frozen"]
    S = [LB.load_json(Path(p)) for p in scores]
    ev = {s.get("evalset_sha256") for s in S}
    tb = {s.get("tables_sha256") for s in S}
    if len(ev) != 1 or len(tb) != 1:
        raise RowError(f"the seeds were scored on more than one eval set or tables: {ev} {tb}")
    ev, tb = ev.pop(), tb.pop()
    if ev != frozen["regime_sha256"]:
        raise RowError(f"eval-set hash {ev} is not board `{board}`'s frozen "
                       f"{frozen['regime_sha256']}")
    if tb != frozen["store_manifest_hash"]:
        raise RowError(f"tables hash {tb} is not board `{board}`'s frozen "
                       f"{frozen['store_manifest_hash']}")
    for s, p in zip(S, scores):
        if s.get("predictor", "model") != "model" and kind != "rival":
            raise RowError(f"{p} scores predictor `{s.get('predictor')}`")
    n = len(S)
    metrics, missing = {}, []
    for key in icc_keys():
        try:
            vals = [icc_macro(s, key) for s in S]
        except (KeyError, TypeError, ValueError):
            missing.append(key)
            continue
        if not all(math.isfinite(v) for v in vals):
            missing.append(key)
            continue
        mean = sum(vals) / n
        sd = math.sqrt(sum((v - mean) ** 2 for v in vals) / (n - 1)) if n >= 2 else None
        metrics[key] = {"mean": mean, "sd": sd, "values": vals}
    shas = []
    for p in scores:
        got = sha256_file(Path(p))
        want = manifest_sha(Path(p))
        if want is not None and want != got:
            raise RowError(f"{p}: sha256 {got} differs from its MANIFEST.tsv entry {want}")
        shas.append(got)
    row: Dict[str, Any] = {
        "row_schema": LB.ROW_SCHEMA_ICC, "method": method, "kind": kind, "n_seeds": n,
        "metrics": metrics, "missing_metrics": missing,
        "provenance": {
            "builder": "tools/t434/board_rows.py icc",
            "score_jsons": [rel(Path(p)) for p in scores],
            "score_jsons_sha256": shas,
            "evalset_sha256": ev, "tables_sha256": tb,
            "runs": [s.get("run") for s in S],
            "ckpt_sha256": [(s.get("pred_store") or {}).get("ckpt_sha256") for s in S],
            "value_rule": "cruxvault/results/t408/summarize.py macro(); seed mean and sample SD",
        }}
    if family:
        row["family"] = family
    if label:
        row["label"] = label
    return row


# ---------------------------------------------------------------------------------------- eic
def read_tsv(path: Path) -> List[Dict[str, str]]:
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _median(xs: Sequence[float]) -> Optional[float]:
    return float(statistics.median(xs)) if xs else None


def _rank_stat_from_note(note: str) -> float:
    m = re.search(r"rank_stat ([0-9.eE+-]+)", note)
    if not m:
        raise RowError(f"no rank_stat in the leaderboard_position note: {note!r}")
    return float(m.group(1))


def check_look(view: str, look: Optional[str]) -> Optional[Dict[str, str]]:
    spec = board_spec(EIC_BOARD)
    blind = spec["views"][view]["blind"]
    if not blind:
        return None
    looks = LB.read_looks(LOOKS_TSV)
    if not look or look not in looks:
        raise RowError(f"a blind row names a look of {rel(LOOKS_TSV)}; {look!r} is not one")
    rec = looks[look]
    if rec.get("board") != view:
        raise RowError(f"look {look} is registered for {rec.get('board')}, not {view}")
    if rec.get("status") not in LB.LOOK_STATUSES:
        raise RowError(f"look {look} has status {rec.get('status')}")
    return rec


def build_eic(view: str, board_stats: Path, board_tsv: Path, published: Path, method: str,
              look: Optional[str] = None, label: Optional[str] = None,
              kind: str = "model") -> Dict[str, Any]:
    spec = board_spec(EIC_BOARD)
    if view not in spec["views"]:
        raise RowError(f"view {view} is not one of {sorted(spec['views'])}")
    rec = check_look(view, look)
    pub_sha = sha256_file(published)
    if pub_sha != spec["frozen"]["store_manifest_hash"][view]:
        raise RowError(f"{published}: sha256 {pub_sha} is not view {view}'s published table")
    per = [r for r in read_tsv(board_tsv) if r["board"] == view]
    if not per:
        raise RowError(f"{board_tsv} has no `{view}` rows")
    if view == "validation":
        pos = [r for r in per if r["measure"] == "leaderboard_position"]
        if len(pos) != 1:
            raise RowError(f"{board_tsv} needs one leaderboard_position row")
        position, n_entries = int(pos[0]["value"]), int(pos[0]["n_entrants"])
        rank_stat = _rank_stat_from_note(pos[0]["note"])
        nmse = [float(r["value"]) for r in per if r["measure"] == "nmse"]
        if Path(board_stats).resolve() != Path(board_tsv).resolve():
            raise RowError("the validation board file holds the position; pass it as both")
    else:
        st = [r for r in read_tsv(board_stats) if r["board"] == view]
        top = [r for r in st if r["scope"] == "all_published"]
        med = [r for r in st if r["scope"] == "median_nmse"]
        if len(top) != 1 or len(med) != 1:
            raise RowError(f"{board_stats} needs one all_published and one median_nmse `{view}` row")
        if top[0]["n_scored"] != top[0]["n_published_experiments"]:
            raise RowError(f"{board_stats}: {view} scored {top[0]['n_scored']} of "
                           f"{top[0]['n_published_experiments']} experiments")
        position, n_entries = int(top[0]["position"]), int(top[0]["n_teams"])
        rank_stat = float(top[0]["rank_stat"])
        nmse = None
        med_nmse = float(med[0]["position"])
    gw = [float(r["value"]) for r in per if r["measure"] == "gwcorr"]
    m1 = [float(r["rank_among_entrants"]) for r in per if r["measure"] == "mse1obs"]
    row = {"row_schema": LB.ROW_SCHEMA_EIC, "method": method, "kind": kind, "view": view,
           "position": position, "n_entries": n_entries, "combined_rank": rank_stat,
           "median_gwcorr": _median(gw),
           "median_nmse": _median(nmse) if nmse is not None else med_nmse,
           "mse1obs_median_rank": _median(m1), "floored_mean_raw_r2": None,
           "position_range": None, "look_id": look if rec else None,
           "provenance": {
               "builder": "tools/t434/board_rows.py eic",
               "board_stats": rel(board_stats), "board_stats_sha256": sha256_file(board_stats),
               "board_tsv": rel(board_tsv), "board_tsv_sha256": sha256_file(board_tsv),
               "published": PUBLISHED_HOME[view] + PUBLISHED_NAME[view],
               "published_sha256": pub_sha,
               "board_stats_py_sha256": sha256_file(BOARD_STATS_PY),
               "n_experiments": len(gw),
               "look": rec,
               "position_rule": ("score_entry.collect_validation: eic_score.global_ranks over the "
                                 "10 round-1 entries plus the entry, msevar not ranked")
               if view == "validation" else
               "tools/t399/board_stats.py scope all_published: eic_score.global_ranks over the "
               "25 published entrants plus the entry",
           }}
    if label:
        row["label"] = label
    return row


# ---------------------------------------------------------------------------------- entrants
def _eic():
    from onion_eval import eic_score as E
    return E


def read_published_rows(view: str, path: Path) -> List[Dict[str, Any]]:
    """Bootstrap rows of a view's published table, in eic_score's row shape."""
    E = _eic()
    if view != "validation":
        return E.read_published(str(path))
    rows = []
    with open(path) as fh:
        for r in csv.DictReader(fh):               # MOESM6, as score_entry.read_moesm6 reads it
            d = dict(team_id=r["team"], cell=r["cell_id"], assay=r["assay_id"],
                     bootstrap_id=int(r["bootstraip_id"]))
            d.update({m: float(r[m]) for m in E.MEASURES9})
            rows.append(d)
    return rows


def boot_ranks(rows: Sequence[Mapping[str, Any]],
               measures: Sequence[str]) -> Dict[Any, List[List[float]]]:
    """Per team, per bootstrap: [average rank (global_ranks' own), best and worst rank of its tie
    group]. The inner loop of eic_score.global_ranks."""
    from scipy.stats import rankdata
    E = _eic()
    teams = sorted({r["team_id"] for r in rows})
    groups: Dict[Any, Dict[int, list]] = {}
    for r in rows:
        groups.setdefault((r["cell"], r["assay"]), {}).setdefault(int(r["bootstrap_id"]), []).append(r)
    boots = sorted({int(r["bootstrap_id"]) for r in rows})
    per_boot = {b: {t: [] for t in teams} for b in boots}
    for key in groups:
        for b, sub in groups[key].items():
            n = len(sub)
            ranks = E.combined_ranks(sub, measures)
            seen = set()
            for r, rk in zip(sub, ranks):
                per_boot[b][r["team_id"]].append(min(0.5, rk / (n + 1)))
                seen.add(r["team_id"])
            for t in set(teams) - seen:
                per_boot[b][t].append(0.5)
    out: Dict[Any, List[List[float]]] = {t: [] for t in teams}
    for b in boots:
        items = sorted(per_boot[b].items(), key=lambda x: sum(x[1]))
        tot = [sum(x[1]) for x in items]
        for (t, _), r, lo, hi in zip(items, rankdata(tot), rankdata(tot, "min"),
                                     rankdata(tot, "max")):
            out[t].append([float(r), float(lo), float(hi)])
    return out


def entrant_slug(name: str) -> str:
    s = re.sub(r"[^A-Za-z0-9]+", "-", name).strip("-").lower()
    return f"eic2019-{s}"


def build_entrants(view: str, published: Path) -> List[Dict[str, Any]]:
    spec = board_spec(EIC_BOARD)
    E = _eic()
    pub_sha = sha256_file(published)
    if pub_sha != spec["frozen"]["store_manifest_hash"][view]:
        raise RowError(f"{published}: sha256 {pub_sha} is not view {view}'s published table")
    rows = read_published_rows(view, published)
    measures = E.MEASURES9 if view != "validation" else [m for m in E.MEASURES9 if m != "msevar"]
    g = E.global_ranks(rows, measures)
    br = boot_ranks(rows, measures)
    # per experiment, per team: bootstrap means of gwcorr and mse1obs
    acc: Dict[str, Dict[Any, Dict[str, List[float]]]] = {}
    for r in rows:
        d = acc.setdefault(r["cell"] + r["assay"], {}).setdefault(r["team_id"], {"g": [], "m": []})
        d["g"].append(r["gwcorr"])
        d["m"].append(r["mse1obs"])
    names = ({str(k): v for k, v in (spec.get("published_entrants") or {}).get(pub_sha, {}).items()}
             if view != "validation" else {})
    out = []
    for d in g:
        t = d["team_id"]
        ranks = [x[0] for x in br[t]]
        if abs(sorted(ranks)[1] - d["rank_stat"]) > 1e-12:
            raise RowError(f"bootstrap ranks of {t} disagree with global_ranks' rank_stat")
        rng = [int(min(x[1] for x in br[t])), int(max(x[2] for x in br[t]))]
        if not rng[0] <= d["position"] <= rng[1]:
            raise RowError(f"team {t}: position {d['position']} outside its bootstrap range {rng}")
        gw, m1 = [], []
        for exp, teams in acc.items():
            if t not in teams:
                continue
            gw.append(statistics.fmean(teams[t]["g"]))
            mine = statistics.fmean(teams[t]["m"])
            m1.append(1 + sum(1 for o, v in teams.items()
                              if o != t and statistics.fmean(v["m"]) < mine))
        name = names.get(str(t)) or (E.TEAM_NAME.get(t) if view != "validation" else str(t))
        if view != "validation" and str(t) not in names:
            raise RowError(f"team {t} is not in the board's published_entrants")
        out.append({
            "row_schema": LB.ROW_SCHEMA_EIC, "method": entrant_slug(str(name)),
            "kind": LB.EIC_ENTRANT, "view": view, "team_id": str(t), "label": str(name),
            "position": int(d["position"]), "n_entries": len(g),
            "combined_rank": float(d["rank_stat"]),
            "median_gwcorr": _median(gw), "median_nmse": None,
            "mse1obs_median_rank": _median(m1), "floored_mean_raw_r2": None,
            "position_range": rng, "look_id": None,
            "provenance": {
                "builder": "tools/t434/board_rows.py entrants",
                "published": PUBLISHED_HOME[view] + PUBLISHED_NAME[view],
                "published_sha256": pub_sha,
                "board_stats_py_sha256": sha256_file(BOARD_STATS_PY),
                "n_experiments": len(gw),
                "bootstrap_ranks": ranks,
                "position_rule": "eic_score.global_ranks over the published entrants alone "
                                 f"(measures: {' '.join(measures)}); position_range = [best, worst] "
                                 "bootstrap rank, a tie spanning its whole tie group",
            }})
    slugs = [r["method"] for r in out]
    if len(set(slugs)) != len(slugs):
        raise RowError(f"two entrants share a method slug: {slugs}")
    return out


# ------------------------------------------------------------------------------------- first
T408 = REPO / "cruxvault/results/t408/scores"
VAL45 = REPO / "cruxvault/results/t390/val_boards_final45/rcp_s0_depthcap/board_validation.tsv"
TM = REPO / "cruxvault/results/t406/truthmatched"

FIRST_ICC = [
    ("minicandi-unet-ext-counts", "t401", "miniCANDI on extension counts (train only)", "minicandi"),
    ("max-head-on-minicandi-unet-train-only", "t408", "Max head on miniCANDI U-Net (train only)",
     "mm_head"),
]
OURS_EIC = [
    ("validation", "minicandi-seed0-chip-depthcap-20m", "t390",
     "miniCANDI seed 0, 20 M ChIP-seq depth cap (validation, 45 of 45)", VAL45, VAL45, None),
    ("moesm2", "minicandi-t401-seed0-cap50m-truthmatched", "t406",
     "miniCANDI t401 seed 0, 50 M cap, truth-matched render", TM / "board_stats.tsv",
     TM / "board_moesm2.tsv", "t406_truthmatched_moesm2"),
    ("moesm4", "minicandi-t401-seed0-cap50m-truthmatched", "t406",
     "miniCANDI t401 seed 0, 50 M cap, truth-matched render", TM / "board_stats.tsv",
     TM / "board_moesm4.tsv", "t406_truthmatched_moesm4"),
]
SCORE_DATES = {"t401": "2026-12-08", "t408": "2026-12-08", "t390": "2026-11-25",
               "t406": "2026-12-10"}


def stamp(row_json: Path, board: str, method: str, version: str, date: str) -> None:
    cmd = [sys.executable, str(TOOLS / "leaderboard.py"), "add", str(row_json), "--board", board,
           "--method", method, "--version", version, "--date", date, "--force"]
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0:
        raise RowError(f"leaderboard add {method}@{version}: {r.stderr.strip() or r.stdout}")


def cmd_first(a: argparse.Namespace) -> int:
    pub_dir, work = Path(a.published_dir), Path(a.work)
    work.mkdir(parents=True, exist_ok=True)
    n = 0
    for method, version, label, arm in FIRST_ICC:
        row = build_icc([T408 / f"{arm}_seed{k}.json" for k in (0, 1, 2)], method, "model",
                        label=label)
        p = work / f"icc_{method}.json"
        p.write_text(LB.dump_json(row))
        stamp(p, ICC_BOARD, method, version, SCORE_DATES[version])
        n += 1
    for view, method, version, label, stats, tsv, look in OURS_EIC:
        row = build_eic(view, stats, tsv, pub_dir / PUBLISHED_NAME[view], method, look, label)
        p = work / f"eic_{view}_{method}.json"
        p.write_text(LB.dump_json(row))
        stamp(p, EIC_BOARD, method, version, SCORE_DATES[version])
        n += 1
    for view in ("validation", "moesm2", "moesm4"):
        for row in build_entrants(view, pub_dir / PUBLISHED_NAME[view]):
            p = work / f"ent_{view}_{row['method']}.json"
            p.write_text(LB.dump_json(row))
            stamp(p, EIC_BOARD, row["method"], "published-2023", a.date)
            n += 1
    print(f"stamped {n} rows")
    return 0


# --------------------------------------------------------------------------------------- CLI
def main(argv: Optional[Sequence[str]] = None) -> int:
    p = argparse.ArgumentParser(prog="board_rows", description=__doc__.splitlines()[0])
    sub = p.add_subparsers(dest="cmd", required=True)
    i = sub.add_parser("icc")
    i.add_argument("--scores", nargs="+", required=True)
    i.add_argument("--method", required=True)
    i.add_argument("--kind", choices=LB.ICC_KINDS, required=True)
    i.add_argument("--family")
    i.add_argument("--label")
    i.add_argument("--board", default=ICC_BOARD,
                   help=f"the icc_v1 board the row is for (default {ICC_BOARD}; "
                        f"{ICC_BOARD_V1_7} for tables eic_v1_7_acc34of34)")
    i.add_argument("--out", required=True)
    e = sub.add_parser("eic")
    e.add_argument("--view", required=True, choices=sorted(PUBLISHED_NAME))
    e.add_argument("--board-stats", required=True)
    e.add_argument("--board-tsv", required=True)
    e.add_argument("--published", required=True)
    e.add_argument("--method", required=True)
    e.add_argument("--look")
    e.add_argument("--label")
    e.add_argument("--kind", default="model", choices=["model", "ablation"])
    e.add_argument("--out", required=True)
    n = sub.add_parser("entrants")
    n.add_argument("--view", required=True, choices=sorted(PUBLISHED_NAME))
    n.add_argument("--published", required=True)
    n.add_argument("--out-dir", required=True)
    f = sub.add_parser("first")
    f.add_argument("--published-dir", required=True)
    f.add_argument("--work", required=True)
    f.add_argument("--date", default=dt.date.today().isoformat())
    a = p.parse_args(argv)
    if a.cmd == "icc":
        if a.kind == "ablation" and not a.family:
            p.error("an ablation names --family")
        row = build_icc([Path(s) for s in a.scores], a.method, a.kind, a.family, a.label,
                        a.board)
        Path(a.out).write_text(LB.dump_json(row))
    elif a.cmd == "eic":
        row = build_eic(a.view, Path(a.board_stats), Path(a.board_tsv), Path(a.published),
                        a.method, a.look, a.label, a.kind)
        Path(a.out).write_text(LB.dump_json(row))
    elif a.cmd == "entrants":
        out = Path(a.out_dir)
        out.mkdir(parents=True, exist_ok=True)
        for row in build_entrants(a.view, Path(a.published)):
            (out / f"{row['method']}.json").write_text(LB.dump_json(row))
    else:
        return cmd_first(a)
    return 0


if __name__ == "__main__":
    sys.exit(main())
