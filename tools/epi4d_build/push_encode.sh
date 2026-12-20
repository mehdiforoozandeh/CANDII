#!/bin/bash
# Send the step E code kit (git archive of HEAD) to Nibi and Solar: <code>/<sha>/ of
# configs/epi4d_build/encode_<cluster>.json. Refuses a tree with uncommitted tracked changes.
#   tools/epi4d_build/push_encode.sh nibi|solar
set -euo pipefail
CL=${1:?nibi|solar}
REPO=$(git rev-parse --show-toplevel)
[ -z "$(git -C "$REPO" status --porcelain --untracked-files=no)" ] || { echo "commit first" >&2; exit 1; }
SHA=$(git -C "$REPO" rev-parse HEAD)
CODE=$(python3 -c "import json;print(json.load(open('$REPO/configs/epi4d_build/encode_$CL.json'))['code'])")
TMP=$(mktemp -d); trap 'rm -rf "$TMP"' EXIT
git -C "$REPO" archive --format=tar HEAD tools/epi4d tools/onion_data tools/t112 tools/epi4d_build configs/epi4d_build \
  slurm/epi4d slurm/epi4d_build | tar -x -C "$TMP"
ssh -o BatchMode=yes "$CL" "mkdir -p '$CODE/$SHA'"
rsync -rlt -e 'ssh -o BatchMode=yes' "$TMP/" "$CL:$CODE/$SHA/"
echo "$CODE/$SHA"
