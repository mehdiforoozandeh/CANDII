#!/bin/bash
# t434 rivals: run every <rival folder>/runall.sh one level below, in name order.
# No arguments; `--status` is passed on. Each child skips what exists and never resubmits.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
for child in */runall.sh; do
  [ -e "$child" ] || continue
  echo "== rivals/${child%/runall.sh}"
  bash "$child" ${@+"$@"}
done
