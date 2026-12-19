#!/bin/zsh
# Refresh this folder from its sources. Run from the repo worktree root, no arguments.
# Sources of truth: the deck under cruxvault/presentations/t434-minicandi-architecture (this branch),
# and each test's folder on its own branch origin/exp/t434-lead-<slug>.
set -e
T=cruxvault/INSTRUCTIONS/miniCANDI
git fetch -q origin
mkdir -p $T/architecture_deck
cp cruxvault/presentations/t434-minicandi-architecture/index.html $T/architecture_deck/index.html
cp cruxvault/presentations/t434-minicandi-architecture/SOURCES.md $T/architecture_deck/SOURCES.md
cp cruxvault/presentations/t434-minicandi-architecture/arch.json $T/architecture_deck/arch.json
for pair in hpo:hyperparameter_search dna-encoder:sequence_encoder_redesign xcell-stats:cross_cell_statistics_inputs pe-fold:paired_end_fold coarse-loss:coarse_scale_loss; do
  slug=${pair%%:*}; name=${pair##*:}
  rm -rf $T/$name; mkdir -p $T/$name
  git archive "origin/exp/t434-lead-$slug" "cruxvault/results/t434/leads/$slug" | tar -x -C $T/$name --strip-components=5
  git rev-parse "origin/exp/t434-lead-$slug" > $T/$name/SNAPSHOT_COMMIT.txt
done
date -u +"%Y-%m-%dT%H:%MZ" > $T/SNAPSHOT_TIME.txt
