"""t434 holiday blind entries on Fir: the frozen scorer with its Nibi paths moved to Fir.

The frozen scorer (/scratch/mforooz/t399/entry/code; its 42 files are md5-equal on Fir and Nibi)
names the blind truth, the truth caches, the published tables and the entrant scores by Nibi
paths. Those files were copied to Fir by Globus with checksum verification on 2026-12-22, into
/scratch/mforooz/t434/holiday_blind/scorer. This module changes the path constants only; no
scoring code and no number is changed. Run from a kit (cwd = kit, PYTHONPATH = kit/src:kit).

    python holiday_blind_scorer.py paths                         existence of every path (no data read)
    python holiday_blind_scorer.py score <entry dir> <board> <track> <raw.npy>
    python holiday_blind_scorer.py collect <entry dir> <scorer code dir>
"""
import os
import runpy
import sys
from pathlib import Path

S = Path("/scratch/mforooz/t434/holiday_blind/scorer")
TRUTH2 = "/project/def-maxwl/mforooz/DATA_EIC_SYNAPSE/blind_truth"   # the 51 released bigWigs
os.environ["EIC_CLUSTER"] = "fir"
from tools.t406 import common as C          # noqa: E402
from tools.t406 import conversion as CV     # noqa: E402

SE = CV.frozen()[0]
E = SE.E
PUB2, PUB4 = str(S / "published" / E.MOESM2_NAME), str(S / "published" / E.MOESM4_NAME)
E.ORIGINAL_TRUTH, E.DEFAULT_PUBLISHED, E.DEFAULT_PUBLISHED_MOESM2 = TRUTH2, PUB4, PUB2
SE.BOARDS["moesm2"].update(truth=TRUTH2, cache=S / "moesm2_cache_pe", published=PUB2)
SE.BOARDS["moesm4"].update(truth=str(S / "moesm4_truth_qnorm"), cache=S / "moesm4_cache_qnorm",
                           published=PUB4)
SE.ENTRANTS_MOESM4 = S / "moesm4_cache_qnorm" / "scores"
SE.ENTRANTS_MOESM2 = S / "entrants_moesm2_pe"
SE.REF_SCORES["moesm2"] = S / "moesm2_scores" / "L6.tsv"
SE.QN_REF = str(S / "qnorm_ref")
C.QNORM_CACHE = str(S / "moesm4_cache_qnorm")


def paths(targets=None) -> int:
    need = [SE.SIZES, SE.FRAGLEN, SE.TABLES, SE.MOESM6, PUB2, PUB4, SE.ENTRANTS_MOESM2,
            SE.ENTRANTS_MOESM4, SE.REF_SCORES["moesm2"], SE.QN_REF]
    for b in ("moesm2", "moesm4"):
        need += [SE.BOARDS[b]["truth"], SE.BOARDS[b]["cache"] / "truth", SE.BOARDS[b]["cache"] / "var"]
    tracks = sorted(p.stem for p in Path(TRUTH2).glob("C*M*.bigwig"))
    for b in ("moesm2", "moesm4"):
        need += [SE.BOARDS[b]["cache"] / "truth" / t for t in tracks]
        need += [Path(SE.BOARDS[b]["truth"]) / f"{t}.bigwig" for t in tracks]
    bad = [str(p) for p in need if not Path(p).exists()]
    print(f"{len(need) - len(bad)} of {len(need)} paths exist; {len(tracks)} tracks")
    for p in bad:
        print("MISSING", p)
    return 1 if bad or len(tracks) != 51 else 0


def _run(fn, argv):
    old, sys.argv = sys.argv, argv
    try:
        rc = fn()
    except SystemExit as e:
        rc = e.code
    finally:
        sys.argv = old
    if rc not in (0, None):
        sys.exit(f"{argv[:3]} ended {rc}")


def main() -> int:
    mode = sys.argv[1]
    if mode == "paths":
        return paths()
    if mode == "score":
        out, board, track, raw = Path(sys.argv[2]), sys.argv[3], sys.argv[4], Path(sys.argv[5])
        SE.score(out, board, track, raw)
        return 0
    if mode == "collect":
        out, code = sys.argv[2], sys.argv[3]
        _run(SE.main, ["score_ext.py", "collect", "--out", out, "--board", "blind"])
        _run(lambda: runpy.run_module("tools.t406.fair_protocol", run_name="__main__"),
             ["fair_protocol.py", "relabel-moesm4", "--out", out])
        _run(lambda: runpy.run_path("tools/t399/board_stats.py", run_name="__main__"),
             ["board_stats.py", code, out])
        return 0
    sys.exit("mode must be paths, score or collect")


if __name__ == "__main__":
    sys.exit(main())
