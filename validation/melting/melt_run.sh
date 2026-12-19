#!/bin/bash
# melt_run.sh NAME MELT_LINEAR [EXE] -- the focused eruption test n_er (80^3 cells of 562.5 m, explosive, no air)
# with SILL_ROOM 0 1 0, ERUPT_ROOM 0 1 0 and MELT_LINEAR appended (MELT_LINEAR "none": the lines left out).
# Env NSTEP and NOUT change the number of steps (150) and the writeout interval (150); env SOLMIN "650 100"
# appends SOLIDUS_MIN SOLIDUS_DT_MAX; env BASE sets the INPUT to start from.
set -eu
W=$HOME/Magma_Dynamics_Work; R=$(cd "$(dirname "$0")" && pwd)
d=$1; ml=$2; exe=${3:-$W/SISTERS_surface/modular/melting.exe}
base=${BASE:-$W/SURFACE_DEV/room/c_n_er/INPUT}
rm -rf "$R/$d"; mkdir -p "$R/$d"; cd "$R/$d"
awk -v ns=${NSTEP:-} -v no=${NOUT:-} 'NR==18&&ns{print ns;next} NR==20&&no{print no;next} {print}' "$base" > INPUT
if [ "$ml" != none ]; then
 printf 'SILL_ROOM (weights up down side)\n0 1 0\nERUPT_ROOM (weights floor roof side)\n0 1 0\n' >> INPUT
 printf 'MELT_LINEAR (0 table curves, 1 linearized)\n%s\n' "$ml" >> INPUT
 [ -n "${SOLMIN:-}" ] && printf 'SOLIDUS_MIN SOLIDUS_DT_MAX (C)\n%s\n' "$SOLMIN" >> INPUT
fi
for f in $W/talapas_repo_tables/*; do case ${f##*/} in MAXTEMP_*) continue;; esac; ln -s "$f" .; done
s=$(date +%s); OMP_NUM_THREADS=2 "$exe" > stdout 2> stderr || true
echo "exit after $(( $(date +%s) - s )) s" >> stdout
