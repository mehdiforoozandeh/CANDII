#!/bin/bash
# t434 evalkit: rebuild REFERENCE.md from the score files of the plain model (login node; reads small json files).
set -euo pipefail
KIT=${EVALKIT_HOME:-/project/compbio-lab/mfa76/explore/evalkit}
PY=${PY:-/project/compbio-lab/mfa76/envs/t412/bin/python}
cd $KIT/out
PLAIN=$(ls plain_s*.json)
{
cat $KIT/REFERENCE_head.md
echo; echo "## 2. Resolution of each measure"; echo
$PY $KIT/resolution.py --plain $PLAIN --effect "twice the training windows=plain2x_s0.json,plain2x_s1.json:plain_s0.json,plain_s1.json" --field $KIT/refs/average_training_signal.json
echo; echo "## 3. Rank table: every plain seed, the two twice-the-windows checkpoints and the references"
$PY $KIT/rank.py $PLAIN plain2x_s0.json plain2x_s1.json
echo; echo "## 4. Wall time per run (seconds; from the score files)"; echo
echo "| file | wall | waiting for windows | forward | count-to-signal | signal measures | count measures, summed over 3 worker processes |"; echo "|---|---|---|---|---|---|---|"
$PY - <<'PYEOF'
import json, glob
for f in sorted(glob.glob("*.json")):
    d = json.load(open(f)); s = d["seconds"]
    print(f"| {f} | {d['wall_seconds']:.0f} | {s['wait_for_windows']:.0f} | {s['forward']:.0f} | {s['convert']:.0f} | {s['signal_metrics']:.0f} | {s['count_metrics_in_workers']:.0f} |")
PYEOF
} > $KIT/REFERENCE.md
echo "wrote $KIT/REFERENCE.md"
