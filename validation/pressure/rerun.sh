#!/bin/bash
# rerun.sh SRC DST EXE PM -- rerun an earlier test directory SRC (its INPUT, TOPO, SPHERE) as DST with PRESSURE_MODE PM.
# Missing optional INPUT lines are added with their default values first, so only PRESSURE_MODE changes.
set -eu
W=$HOME/Magma_Dynamics_Work; src=$1; dst=$2; exe=$3; pm=$4
rm -rf "$dst"; mkdir -p "$dst"
cp "$src/INPUT" "$dst/"; for f in TOPO SPHERE; do [ -f "$src/$f" ] && cp "$src/$f" "$dst/"; done
cd "$dst"; n=$(wc -l < INPUT)
[ $n -lt 112 ] && printf 'BOTTOM_BC\n0\nBOTTOM_FLUX (W/m2)\n0.0\nSIDE_BC\n0\nRADIOGENIC\n0\nGEOTHERM\n0\nAIR_THICKNESS (m)\n0.0\nAIR_TEMPERATURE (C)\n0.0\n' >> INPUT
[ $n -lt 116 ] && printf 'TOPO_FILE\nnone\nLAYER_REFERENCE\n0\n' >> INPUT
printf 'PRESSURE_MODE\n%s\n' $pm >> INPUT
for f in $W/talapas_repo_tables/*; do case ${f##*/} in MAXTEMP_*) continue;; esac; ln -s "$f" .; done
s=$(date +%s); OMP_NUM_THREADS=2 "$exe" > stdout 2> stderr || true
echo "exit after $(( $(date +%s) - s )) s" >> stdout
