#!/bin/bash
# Build or refresh the four sandbox folders of the search agents (outside the repository
# checkout). Each holds only: the brief, one stance, space.json, arch.json, nine code files, and
# the score tables so far. No data, no tracks, no blind-board file, no credential, no run state.
#   bash make_agent_folders.sh            (run from anywhere; safe to rerun: requests are kept)
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
REPO=$(cd "$HERE/../../../../.." && pwd)
ROOT="/Users/mforooz/Desktop/research/libbrechteam@sfu/.orchestrate-wt/CANDII/t434-hpo-gemini"
for i in 1 2 3 4; do
  D="$ROOT/agent$i"
  mkdir -p "$D/code" "$D/scores" "$D/requests" "$D/reasons"
  cp "$HERE/agent_kit/README.md" "$D/README.md"
  cp "$HERE/agent_kit/STANCE_$i.md" "$D/STANCE.md"
  cp "$HERE/space.json" "$D/space.json"
  cp "$REPO/cruxvault/presentations/t434-minicandi-architecture/arch.json" "$D/arch.json"
  for f in rungs/unet.py components.py mm_head.py losses.py train.py dataset.py contract.py \
           covariates.py trunk_film.py; do
    cp "$REPO/tools/minicandi/$f" "$D/code/$(basename "$f")"
  done
  for f in "$HERE"/scores_round*.tsv "$HERE"/NOISE.md; do
    [ -f "$f" ] && cp "$f" "$D/scores/" || true
  done
done
find "$ROOT" -type f | wc -l
