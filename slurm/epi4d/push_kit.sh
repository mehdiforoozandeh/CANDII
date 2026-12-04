#!/bin/bash
# Send the Epi4D code kit of HEAD to a cluster (t405, chunk C12). Run from the laptop.
#
#   push_kit.sh <cluster> [--dry-run]
#
# The kit is `git archive HEAD` of the paths below, unpacked at <code>/<sha>/ on the cluster, where
# <code> is the `code` key of configs/epi4d/<cluster>.json and <sha> is the full HEAD commit. The
# script refuses a tree with uncommitted changes to tracked files, so the kit always equals a commit.
# It also makes the `logs` directory of the config, which sbatch --output needs.
# Transport: when the config's sbatch_flags pin a node (-w / --nodelist; Solar, whose root is
# node-local), the tar stream goes through `hpc run <cluster> "srun <sbatch_flags> ... tar -x"`
# so it lands on that node. Otherwise the tree goes by rsync over ssh with BatchMode (rule 8 allows
# only mkdir and file transfer on a login node). Exit 69 from hpc means the tunnel is down.
set -euo pipefail
CL=${1:?usage: push_kit.sh <cluster> [--dry-run]}
DRY=${2:-}
PATHS=(tools/epi4d tools/onion_data tools/t112 configs/epi4d configs/epi4d_v1 slurm/epi4d)

REPO=$(git rev-parse --show-toplevel)
if [ -n "$(git -C "$REPO" status --porcelain --untracked-files=no)" ]; then
  echo "push_kit.sh: refused: the tree has uncommitted changes to tracked files; commit first" >&2
  git -C "$REPO" status --short --untracked-files=no >&2
  exit 1
fi
CFG="$REPO/configs/epi4d/$CL.json"
[ -f "$CFG" ] || { echo "push_kit.sh: no config $CFG" >&2; exit 2; }
SHA=$(git -C "$REPO" rev-parse HEAD)

eval "$(python3 - "$CFG" <<'PY'
import json, shlex, sys
c = json.load(open(sys.argv[1]))
print(f"CODE={shlex.quote(c['code'].rstrip('/'))}")
print(f"LOGS={shlex.quote(c['logs'])}")
f = c["sbatch_flags"]
print("FLAGS=(" + " ".join(shlex.quote(x) for x in f) + ")")
pinned = any(x in ("-w", "--nodelist") or x.startswith("--nodelist=") for x in f)
print(f"PINNED={int(pinned)}")
PY
)"
DEST="$CODE/$SHA"
echo "kit $SHA -> $CL:$DEST (pinned node: $PINNED)"

run() {  # hpc run with the exit-69 rule
  local rc=0
  hpc run "$CL" "$1" || rc=$?
  [ $rc -eq 69 ] && { echo "push_kit.sh: hpc exit 69: the tunnel is down; run 'hpc up $CL'" >&2; exit 69; }
  return $rc
}

if [ "$PINNED" = 1 ]; then
  REMOTE="srun $(printf '%q ' "${FLAGS[@]}")-n 1 -c 1 --mem=1G --time=00:10:00 -J e4b_push_kit bash -c $(printf '%q' "mkdir -p '$DEST' '$LOGS' && tar -x -C '$DEST' && echo unpacked \$(find '$DEST' -type f | wc -l) files")"
  if [ "$DRY" = --dry-run ]; then
    echo "git archive --format=tar HEAD ${PATHS[*]} | hpc run $CL $REMOTE"
    exit 0
  fi
  git -C "$REPO" archive --format=tar HEAD "${PATHS[@]}" | run "$REMOTE"
else
  if [ "$DRY" = --dry-run ]; then
    echo "hpc run $CL mkdir -p $DEST $LOGS"
    echo "rsync -rlt -e 'ssh -o BatchMode=yes' <git archive of ${PATHS[*]}>/ $CL:$DEST/"
    exit 0
  fi
  TMP=$(mktemp -d "${TMPDIR:-/tmp}/epi4d_kit.XXXXXX")
  trap 'rm -rf "$TMP"' EXIT
  git -C "$REPO" archive --format=tar HEAD "${PATHS[@]}" | tar -x -C "$TMP"
  run "mkdir -p '$DEST' '$LOGS'"
  rsync -rlt -e 'ssh -o BatchMode=yes' "$TMP/" "$CL:$DEST/"
  echo "rsynced $(find "$TMP" -type f | wc -l | tr -d ' ') files"
fi
echo "$SHA"
