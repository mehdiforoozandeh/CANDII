#!/bin/bash
# Rebuilds tables.md and numbers.json from the rows in rows/ (no arguments). The rows come from
# Fir: `bash collect_on_fir.sh` there, then copy /scratch/mforooz/t434/proto/height/*.tsv to rows/.
set -euo pipefail
cd "$(dirname "$0")"
python analyze.py > /dev/null
