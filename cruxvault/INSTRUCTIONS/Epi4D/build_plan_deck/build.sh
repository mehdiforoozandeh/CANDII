#!/bin/zsh
# Rebuild the deck, run the crux deck checks, and render ../Epi4D_build_plan_deck.pdf (one slide per page, 16:9).
set -e
HERE=${0:A:h}; PY=/Users/mforooz/miniforge3/envs/candii/bin/python; CRUX=$HOME/.claude/skills/crux/scaffold/crux.py
CHROME="/Applications/Google Chrome.app/Contents/MacOS/Google Chrome"
$PY $HERE/build_deck.py
cd $HERE/../../..
$PY $CRUX deck --verify INSTRUCTIONS/Epi4D/build_plan_deck/index.html --strict
$PY $CRUX deck --lint INSTRUCTIONS/Epi4D/build_plan_deck/index.html
$CHROME --headless=new --disable-gpu --no-pdf-header-footer \
  --print-to-pdf=$HERE/../Epi4D_build_plan_deck.pdf "file://$HERE/index.html" 2>&1 | grep "written"
