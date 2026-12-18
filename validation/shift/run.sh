#!/bin/bash
# run.sh DIR EXE STEPS 'AWK-OVERRIDES' -- 80^3 full-model run, random_run off (repeatable), repo tables
set -eu
W=$HOME/Magma_Dynamics_Work; d=$1; exe=$2; n=$3; ov=${4:-}
rm -rf "$d"; mkdir -p "$d"; cd "$d"
awk "NR==2||NR==4||NR==6{print \"80\";next} NR==18||NR==20{print \"$n\";next} NR==80{print \"0\";next} NR==82{print \"999999\";next} $ov {print}" \
  $W/CUBE_SUITE_V2_OMP_RESULTS/runs/Felsic_F10_W3km_R1_modular/INPUT > INPUT
for f in $W/talapas_repo_tables/*; do case ${f##*/} in MAXTEMP_*) continue;; esac; ln -s "$f" .; done
OMP_NUM_THREADS=2 "$exe" > stdout 2> stderr; echo "exit $?" >> stdout
