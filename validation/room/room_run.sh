#!/bin/bash
# room_run.sh NAME NAIR KIND "UP DOWN SIDE" [EXE] -- distributed run of run_topo.sh (40 x (245+NREL+NAIR) x 40, 400
# sills, random_run off), then rerun with PRESSURE_MODE 1 and SILL_ROOM weights appended. KIND none = flat,
# cone = 20-row (4.5 km) cone. NAIR air rows above the highest ground.
set -eu
T=$HOME/Magma_Dynamics_Work/SURFACE_DEV/topo; R=$(cd "$(dirname "$0")" && pwd)
d=$1; na=$2; kind=$3; w=$4; exe=${5:-$HOME/Magma_Dynamics_Work/SISTERS_surface/modular/melting.exe}
nr=0; [ "$kind" != none ] && nr=20
# build the INPUT (and TOPO) with run_topo.sh's recipe but without running it: run it with /usr/bin/true
"$T/run_topo.sh" "$R/$d" /usr/bin/true dist $nr $na $kind > /dev/null
cd "$R/$d"; printf 'PRESSURE_MODE\n1\nSILL_ROOM (weights up down side)\n%s\n' "$w" >> INPUT
s=$(date +%s); OMP_NUM_THREADS=2 "$exe" > stdout 2> stderr || true
echo "exit after $(( $(date +%s) - s )) s" >> stdout
