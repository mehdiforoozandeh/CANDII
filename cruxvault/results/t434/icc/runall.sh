#!/bin/bash
# t434 C9: ICC scores of the 3 base train-only seeds (O/runs_t434/base_mm_nd_trainonly/seed{0,1,2})
# on the 256-region confirmation set, same-view pass, as t408 scored its arms. From any directory:
#
#   bash runall.sh            push kit T434C9 if Fir lacks it; submit the probe (shard 0 of seed 0)
#                             when it is not recorded, else every job name not yet in JOBS.tsv
#                             (slurm/t434/submit_icc.sh: budget gate, never resubmits); pull each
#                             finished scores.json to scores/<run>_seed<k>.json (eval-set hash
#                             checked); write ICC.md once all 3 are here
#   bash runall.sh --status   one line per JOBS.tsv row (sacct state, elapsed), then the score
#                             files present; exits 0
# ssh exit 69 or 255: the tunnel is down; run `hpc up fir`, then rerun.
set -euo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REPO=$(cd "$HERE/../../../.." && pwd)
JOBS=$HERE/JOBS.tsv
KIT=/project/def-maxwl/mforooz/onion_kit/T434C9
O=/project/def-maxwl/mforooz/ONION
RUN=base_mm_nd_trainonly
SEEDS=(0 1 2)
EV_SHA=4ece1ab354f2aa2ef488a3be16094943158b7ddcc95aafffafe45be4005ab7cb
SSH=(ssh -o BatchMode=yes)
PY=(env PYTHONPATH="$REPO/src" /Users/mforooz/miniforge3/envs/candii/bin/python)

case "${1:-}" in
  --status)
    if [ -f "$JOBS" ]; then
      ids=$(tail -n +2 "$JOBS" | cut -f3 | paste -sd, -)
      acct=$("${SSH[@]}" fir "sacct -j $ids -X -n -P -o JobID,State,Elapsed" 2>/dev/null) || acct=""
      printf '%s\n' "$acct" | awk -F'|' 'NR==FNR{if(NF>=3)s[$1]=$2" "$3; next}
        FNR>1{print $1, $2, $3, ($3 in s ? s[$3] : "UNKNOWN"), "cap=" $7, "submitted=" $8}' - FS='\t' "$JOBS"
    else
      echo "icc: no JOBS.tsv yet"
    fi
    n=0; for s in "${SEEDS[@]}"; do [ -s "$HERE/scores/${RUN}_seed$s.json" ] && n=$((n + 1)); done
    echo "icc: $n of ${#SEEDS[@]} score files pulled"
    exit 0 ;;
  "") ;;
  *) echo "usage: runall.sh [--status]" >&2; exit 2 ;;
esac

rc=0; "${SSH[@]}" fir "test -d $KIT/tools/onion_eval" 2>/dev/null || rc=$?
if [ "$rc" = 255 ] || [ "$rc" = 69 ]; then echo "tunnel to fir is down: run 'hpc up fir'" >&2; exit 69; fi
if [ "$rc" != 0 ]; then (cd "$REPO" && bash tools/onion_kit/push_kit.sh --cluster fir T434C9); fi

# 1. submit: the probe first; the batch once the probe is recorded
if ! { [ -f "$JOBS" ] && grep -q "^t434_icc_${RUN}_s0_p0	" "$JOBS"; }; then
  bash "$REPO/slurm/t434/submit_icc.sh" "$RUN" 0 probe
else
  for s in "${SEEDS[@]}"; do bash "$REPO/slurm/t434/submit_icc.sh" "$RUN" "$s"; done
fi

# 2. pull each finished score file once; a wrong eval-set hash is an error, never kept
mkdir -p "$HERE/scores"
for s in "${SEEDS[@]}"; do
  f=$HERE/scores/${RUN}_seed$s.json
  [ -s "$f" ] && continue
  src=$O/runs_t434/$RUN/seed$s/p256_sv/scores.json
  "${SSH[@]}" fir "test -s $(dirname "$src")/SCORED" 2>/dev/null || continue
  rsync -q -e 'ssh -o BatchMode=yes' "fir:$src" "$f.tmp"
  got=$(python3 -c 'import json,sys; print(json.load(open(sys.argv[1]))["evalset_sha256"])' "$f.tmp")
  if [ "$got" != "$EV_SHA" ]; then
    rm -f "$f.tmp"; echo "seed $s: evalset_sha256 $got, want $EV_SHA" >&2; exit 1
  fi
  mv "$f.tmp" "$f"; echo "pulled scores/${RUN}_seed$s.json"
done

# 3. ICC.md, once all seeds are here
for s in "${SEEDS[@]}"; do [ -s "$HERE/scores/${RUN}_seed$s.json" ] || { echo "icc runall: waiting on jobs"; exit 0; }; done
[ -s "$HERE/ICC.md" ] && { echo "icc runall: done"; exit 0; }
LOOKS=$(cd "$REPO" && "${PY[@]}" -m tools.t434.prereg count)
python3 - "$HERE" "$RUN" "$LOOKS" <<'EOF'
"""ICC.md: seed mean and SD of the 15 t408 headline metrics, base against the two t408 arms."""
import json, pathlib, statistics as st, sys

here, run, looks = pathlib.Path(sys.argv[1]), sys.argv[2], sys.argv[3]
t408 = json.loads((here / "../../t408/summary.json").read_text())
METRICS = t408["metrics"]          # key -> axis, direction, minicandi [3], mm_head [3]
SEEDS = (0, 1, 2)


def macro(d, k):  # as cruxvault/results/t408/summarize.py
    if k == "correction_crps_model_scale_error":
        return macro(d, "correction_crps_model") - macro(d, "correction_crps_model_oracle_scaled")
    v = d[k]
    if "counts_log1p" in v:
        v = v["counts_log1p"]
    return float(v["macro"])


S = [json.loads((here / f"scores/{run}_seed{s}.json").read_text()) for s in SEEDS]
sha = {d["evalset_sha256"] for d in S}
t408_sha = json.loads((here / "../../t408/scores/mm_head_seed0.json").read_text())["evalset_sha256"]
assert sha == {t408_sha}, (sha, t408_sha)
assert len(METRICS) == 15, len(METRICS)
f = lambda x: f"{x:.4g}"
ms = lambda v: (st.mean(v), st.stdev(v))
rows, n_beats = [], {"minicandi": [0, 0], "mm_head": [0, 0]}
for k, m in METRICS.items():
    b = [macro(d, k) for d in S]
    bm, bs = ms(b)
    cells = [f"{f(bm)} ± {f(bs)}"]
    for arm in ("minicandi", "mm_head"):
        am, asd = ms(m[arm])
        floor = 2 * max(bs, asd)
        delta = bm - am
        if m["direction"] == "ge1":  # a lower-bound check: only pass (>= 1) against fail counts
            better = None if (bm >= 1) == (am >= 1) else bm >= 1
            verdict = ("both pass" if bm >= 1 else "both fail") if better is None else None
        elif abs(delta) <= floor:
            better, verdict = None, "tie"
        else:
            better, verdict = (delta > 0) == (m["direction"] == "up"), None
        if verdict is None:
            verdict = "better" if better else "worse"
            n_beats[arm][0 if better else 1] += 1
        cells += [f"{f(am)} ± {f(asd)}", f"{delta:+.4g} ({verdict}; 2 SD {f(floor)})"]
    rows.append(f"| {k} | {m['axis']} | {m['direction']} | " + " | ".join(cells) + " |")
seed_vals = {k: [macro(d, k) for d in S] for k in METRICS}
(here / "ICC.md").write_text("\n".join([
    "# t434 C9: ICC scores of the base (train-only, 3 seeds)",
    "",
    f"Run `O/runs_t434/{run}/seed{{0,1,2}}`, scored on the 256-region confirmation set, same-view pass "
    f"(eval set sha256 `{sha.pop()}`), by `slurm/t434/submit_icc.sh` (job ids: `JOBS.tsv`). "
    "The two reference arms are t408's 3 seeds each (`cruxvault/results/t408/summary.json`): "
    "miniCANDI head (t401) and Max's head (t408). Values are the scorer's `macro`, as t408's "
    "`summarize.py` reads them. Mean ± SD is over 3 seeds (sample SD).",
    "",
    "Noise rule: a difference counts only when |base mean - arm mean| > 2 x the larger of the two "
    "seed SDs; else it is a tie. Direction `ge1` is a lower-bound check: >= 1 passes, and only pass against fail counts.",
    "",
    "| metric | axis | direction | base | miniCANDI head | base - miniCANDI | Max head | base - Max head |",
    "|---|---|---|---|---|---|---|---|",
    *rows,
    "",
    f"Above the noise: against the miniCANDI head, base better on {n_beats['minicandi'][0]} and worse on "
    f"{n_beats['minicandi'][1]} of 15; against Max's head, better on {n_beats['mm_head'][0]} and worse on "
    f"{n_beats['mm_head'][1]} of 15.",
    "",
    "Per-seed values (seeds 0, 1, 2):",
    "",
    *[f"- {k}: " + ", ".join(f"{x:.6g}" for x in v) for k, v in seed_vals.items()],
    "",
    f"Blind looks so far: {looks}",
    "",
]))
print("wrote ICC.md")
EOF
echo "icc runall: done"
