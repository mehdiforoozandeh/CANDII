#!/usr/bin/env bash
# Status of step C1 (laptop only, no jobs): rows of each output and the CP2 check.
cd "$(dirname "$0")/../../configs/epi4d_build" || exit 1
for f in build_list_chipatlas.tsv split.tsv split_changes.tsv removed.tsv counts.tsv; do printf '%-28s %s rows\n' "$f" "$(($(wc -l <"$f") - 1))"; done
python3 -c "import json; print(json.dumps(json.load(open('c1_summary.json'))['cp2'], indent=1))"
