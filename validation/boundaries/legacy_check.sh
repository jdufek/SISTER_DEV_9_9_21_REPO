#!/bin/bash
# legacy_check.sh DIR EXE [extra INPUT lines file] -- 80^3, 40-step full-model run, random_run off (repeatable) with the repo tables
set -eu
W=$HOME/Magma_Dynamics_Work; d=$1; exe=$2
rm -rf "$d"; mkdir -p "$d"; cd "$d"
awk 'NR==2||NR==4||NR==6{print "80";next} NR==18{print "40";next} NR==20{print "40";next} NR==80{print "0";next} NR==82{print "999999";next} {print}' \
  $W/CUBE_SUITE_V2_OMP_RESULTS/runs/Felsic_F10_W3km_R1_modular/INPUT > INPUT
[ -n "${3:-}" ] && cat "$3" >> INPUT
for f in $W/talapas_repo_tables/*; do ln -s "$f" .; done
OMP_NUM_THREADS=${T:-4} "$exe" > stdout 2> stderr; echo "exit $?" >> stdout
