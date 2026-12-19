#!/bin/bash
# erupt_run.sh NAME NAIR EFF "FLOOR ROOF SIDE" [EXE] -- the focused eruption test n_er (80^3 cells of 562.5 m, 150
# steps, explosive) with NAIR air rows added above its ground (BASE_Y and HEIGHT grow), EFF 1 effusive / 2 explosive,
# PRESSURE_MODE 1, SILL_ROOM (env SROOM, default "0 1 0") and the ERUPT_ROOM weights appended (weights "none": line
# left out = default). Env NSTEP and NOUT change the number of steps (150) and the writeout interval (150).
set -eu
W=$HOME/Magma_Dynamics_Work; R=$(cd "$(dirname "$0")" && pwd)
d=$1; na=$2; eff=$3; w=$4; exe=${5:-$W/SISTERS_surface/modular/melting.exe}
rm -rf "$R/$d"; mkdir -p "$R/$d"; cd "$R/$d"
awk -v by=$((80+na)) -v h=$(echo "562.5*(80+$na)" | bc) -v air=$(echo "562.5*$na" | bc) -v eff=$eff -v ns=${NSTEP:-} -v no=${NOUT:-} \
 'NR==4{print by;next} NR==18&&ns{print ns;next} NR==20&&no{print no;next} NR==10{print h;next} NR==88{print eff;next} prev~/^AIR_THICKNESS/{print air;prev=$0;next} {print;prev=$0}' \
 $W/SURFACE_DEV/room/c_n_er/INPUT > INPUT
printf 'SILL_ROOM (weights up down side)\n%s\n' "${SROOM:-0 1 0}" >> INPUT
[ "$w" != none ] && printf 'ERUPT_ROOM (weights floor roof side)\n%s\n' "$w" >> INPUT
for f in $W/talapas_repo_tables/*; do case ${f##*/} in MAXTEMP_*) continue;; esac; ln -s "$f" .; done
s=$(date +%s); OMP_NUM_THREADS=2 "$exe" > stdout 2> stderr || true
echo "exit after $(( $(date +%s) - s )) s" >> stdout
