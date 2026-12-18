#!/bin/bash
# SURFACE_DEV copy (2026-12-18): surface-dev build, new boundaries BOTTOM_BC=1 SIDE_BC=1 RADIOGENIC=1, GEOTHERM=${GEOTHERM:-1}; R=SURFACE_DEV/sphere/$c$SUFFIX.
# make_run.sh COMPOSITION (felsic|mafic) -- set up and start a sphere-cooling run in SPHERE_COOLING/<composition>.
# Model: surface-dev branch build (SISTERS_surface/modular/melting_surface.exe).
# INPUT: the cube suite's own (Felsic|Mafic)_F10_W3km_R1 INPUT, run 4000 steps of 50 yr (200 kyr), 3-D output
# written once at the end. Tables: the repo tables, with the compositions that differ for this suite rebuilt
# on the Mac from Annika's INPUT_COMPOSITION files (tables_<composition>/comp<n>); row 1 (5% melt) of each
# rebuilt TEMPERATURE_TABLE is set to row 2 - 2 C, as in the Talapas tables the suite used.
# NOFILL="2" copies those TEMPERATURE_TABLEs unchanged (felsic comp2 is built by the VR driver, whose row 1 is
# a real MELTS value matching the suite: solidus 730.1 C).
# SKIP="11" keeps the repo table for those compositions (material 11 has no cells in a sphere run).
set -eu
c=$1; C=$(echo ${c:0:1} | tr a-z A-Z)${c:1}
W=$HOME/Magma_Dynamics_Work; R=$W/SURFACE_DEV/sphere/$c${SUFFIX:-}
rm -rf "$R"; mkdir -p "$R"; cd "$R"
awk 'NR==18{print "4000";next} NR==20{print "4000";next} {print}' \
    $W/CUBE_SUITE_V2_OMP_RESULTS/runs/${C}_F10_W3km_R1_modular/INPUT > INPUT
printf "BOTTOM_BC\n1\nBOTTOM_FLUX (W/m2)\n0.0\nSIDE_BC\n1\nRADIOGENIC\n1\nGEOTHERM\n${GEOTHERM:-1}\n" >> INPUT
printf 'radius (m)\n2000.0\ndepth of the center below the surface (m)\n8000.0\nprofile output every N steps\n20\n' > SPHERE
for f in $W/talapas_repo_tables/*; do ln -s "$f" .; done
for d in $W/SPHERE_COOLING/tables_$c/comp*; do
  n=${d##*comp}
  case " ${SKIP:-} " in *" $n "*) echo "composition $n: repo table (SKIP)" >> TABLES_REBUILT; continue;; esac
  for f in "$d"/*_"$n"; do
    b=$(basename "$f"); [ -L "$b" ] || continue
    rm "$b"
    if [ "$b" = TEMPERATURE_TABLE_$n ] && [[ " ${NOFILL:-} " != *" $n "* ]]; then
      awk 'NR==2{for(i=1;i<=NF;i++) r[i]=($i>0 ? $i-2.0 : $i)} NR==1{for(i=1;i<=NF;i++) o[i]=$i} {a[NR]=$0}
           END{s=""; for(i=1;i<=10;i++) s=s sprintf("%10.4f", (r[i]>0 ? r[i] : o[i])); print s; for(k=2;k<=NR;k++) print a[k]}' "$f" > "$b"
    else cp -p "$f" "$b"; fi
    echo "$b from $d" >> TABLES_REBUILT
  done
done
echo "$(date) start" > RUN_LOG
( s=$(date +%s); OMP_NUM_THREADS=${THREADS:-5} $W/SISTERS_surface/modular/melting_surface.exe > stdout 2> stderr
  echo "$(date) exit $? after $(( $(date +%s) - s )) s" >> RUN_LOG ) &
