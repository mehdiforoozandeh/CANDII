#!/bin/zsh
# Rebuild the deck and the data matrix, run the crux deck checks, and render the files:
#   ../Epi4D_vision_deck.pdf   one slide per page, 16:9
#   ../Epi4D_data_matrix.pdf   the standalone data matrix, one wide vector page
#   ../Epi4D_data_matrix.png   the same, 4,000 px wide
set -e
HERE=${0:A:h}; PY=/Users/mforooz/miniforge3/envs/candii/bin/python; CRUX=$HOME/.claude/skills/crux/scaffold/crux.py
CHROME="/Applications/Google Chrome.app/Contents/MacOS/Google Chrome"
$PY $HERE/reduce.py                    # ../evidence/tables -> data/split_reduction.json
$PY $HERE/build_matrix.py              # the matrix tables -> data/matrix_panels.json, data_matrix.html
$PY $HERE/build_deck.py                # asserts every number against VISION.md, writes index.html
cd $HERE/../../..                      # cruxvault/: the crux engine resolves the vault from here
$PY $CRUX deck --verify INSTRUCTIONS/Epi4D/deck/index.html --strict
$PY $CRUX deck --lint INSTRUCTIONS/Epi4D/deck/index.html
$CHROME --headless=new --disable-gpu --no-pdf-header-footer \
  --print-to-pdf=$HERE/../Epi4D_vision_deck.pdf "file://$HERE/index.html" 2>&1 | grep "written"
read W H < $HERE/data/matrix_size.txt  # the page size that build_matrix.py chose
$CHROME --headless=new --disable-gpu --no-pdf-header-footer \
  --print-to-pdf=$HERE/../Epi4D_data_matrix.pdf "file://$HERE/data_matrix.html" 2>&1 | grep "written"
$CHROME --headless=new --disable-gpu --hide-scrollbars --force-device-scale-factor=1 --window-size=$W,$H \
  --screenshot=$HERE/../Epi4D_data_matrix.png "file://$HERE/data_matrix.html" 2>&1 | grep "written"
