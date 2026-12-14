#!/bin/bash
# fetch_results.sh: copy the conduction-suite results (figures, summaries, per-run results
# and logs; not the large TEMP fields) from Talapas to this Mac. Run on the Mac:
#
#   bash fetch_results.sh                 Talapas user name = your Mac user name
#   TALAPAS_USER=name bash fetch_results.sh
#
# Settings: TALAPAS_USER, HOST, SUITE (path on Talapas), DEST (folder on the Mac).
set -eu
TALAPAS_USER=${TALAPAS_USER:-$USER}
HOST=${HOST:-login.talapas.uoregon.edu}
SUITE=${SUITE:-/projects/dufeklab/$TALAPAS_USER/SISTERS/CONDUCTION_SUITE}
DEST=${DEST:-$HOME/Magma_Dynamics_Work/CONDUCTION_SUITE_talapas}
mkdir -p "$DEST"
# keep the folder structure; take only small result files (the include rules are read in order)
rsync -av --prune-empty-dirs \
  --include='*/' \
  --include='FIGURES/***' \
  --include='SUMMARY' --include='profiles.txt' --include='VERSION' \
  --include='VALIDATION_RESULT' --include='VALIDATION_LOG' --include='VALIDATION' \
  --include='INPUT' --include='RUN_LOG' \
  --exclude='tables/***' --exclude='build/***' --exclude='*' \
  "$TALAPAS_USER@$HOST:$SUITE/" "$DEST/"
echo
echo "copied to $DEST"
du -sh "$DEST"
find "$DEST" -name '*.png' | sed "s|$DEST/||" | sort
