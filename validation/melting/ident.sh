#!/bin/bash
# ident.sh SRC DST ML [EXE] -- rerun the regression case SRC (its INPUT, TOPO, SPHERE) as DST with SILL_ROOM 0 1 0,
# ERUPT_ROOM 0 1 0 (the defaults) and MELT_LINEAR ML appended
set -eu
W=$HOME/Magma_Dynamics_Work; src=$1; dst=$2; ml=$3; exe=${4:-$W/SISTERS_surface/modular/melting.exe}
rm -rf "$dst"; mkdir -p "$dst"
cp "$src/INPUT" "$dst/"; for f in TOPO SPHERE; do [ -f "$src/$f" ] && cp "$src/$f" "$dst/"; done
cd "$dst"
printf 'SILL_ROOM (weights up down side)\n0 1 0\nERUPT_ROOM (weights floor roof side)\n0 1 0\nMELT_LINEAR\n%s\n' $ml >> INPUT
for f in $W/talapas_repo_tables/*; do case ${f##*/} in MAXTEMP_*) continue;; esac; ln -s "$f" .; done
s=$(date +%s); OMP_NUM_THREADS=2 "$exe" > stdout 2> stderr || true
echo "exit after $(( $(date +%s) - s )) s" >> stdout
