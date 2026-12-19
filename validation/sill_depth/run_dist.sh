#!/bin/bash
# run_dist.sh NAME EXE NAIR INJECT_HEIGHT -- distributed sills (no mush box) on the 55 km column
# (40 x 245+NAIR x 40 cells of 225 m, Moho 45 km below the surface), an intrusion every step, 400 steps,
# random_run off, GEOTHERM=1, BOTTOM_BC=1, SIDE_BC=1, RADIOGENIC=1, NAIR air rows at 0 C.
set -eu
W=$HOME/Magma_Dynamics_Work; d=$1; exe=$2; na=$3; ih=$4
by=$((245+na)); h=$(echo "55125+225*$na" | bc); air=$(echo "225*$na" | bc)
rm -rf "$d"; mkdir -p "$d"; cd "$d"
awk -v by=$by -v h=$h -v ih=$ih 'NR==2||NR==6{print "40";next} NR==4{print by;next} NR==8||NR==12{print "9000.";next} NR==10{print h".";next}
     NR==14{print "1";next} NR==18||NR==20{print "400";next} NR==24||NR==32{print "45000.";next} NR==40||NR==42||NR==46{print "4000.0";next}
     NR==50{print ih;next} NR==52{print "2000.0";next} NR==62||NR==70{print "4500.0";next} NR==76{print "0";next}
     NR==80{print "0";next} NR==82{print "999999";next} {print}' \
  $W/CUBE_SUITE_V2_OMP_RESULTS/runs/Felsic_F10_W3km_R1_modular/INPUT > INPUT
printf 'BOTTOM_BC\n1\nBOTTOM_FLUX (W/m2)\n0.0\nSIDE_BC\n1\nRADIOGENIC\n1\nGEOTHERM\n1\nAIR_THICKNESS (m)\n%s\nAIR_TEMPERATURE (C)\n0.0\n' $air >> INPUT
for f in $W/talapas_repo_tables/*; do case ${f##*/} in MAXTEMP_*) continue;; esac; ln -s "$f" .; done
s=$(date +%s); OMP_NUM_THREADS=2 "$exe" > stdout 2> stderr
echo "exit $? after $(( $(date +%s) - s )) s" >> stdout
