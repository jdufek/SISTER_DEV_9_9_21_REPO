#!/bin/bash
# run_air.sh NAME NAIR RADIUS -- 55 km rock column (40 x 245 x 40 cells of 225 m, Moho 45 km below the surface)
# with NAIR air rows on top (air at 0 C), GEOTHERM=1, BOTTOM_BC=1, SIDE_BC=1, RADIOGENIC=1, 4000 steps of 50 yr.
# RADIUS > 0: a sphere of that radius (m) centered 8 km below the ground surface; <= 0: no intrusion at all.
set -eu
W=$HOME/Magma_Dynamics_Work; d=$1; na=$2; r=$3
by=$((245+na)); h=$(echo "55125+225*$na" | bc); air=$(echo "225*$na" | bc)
rm -rf "$d"; mkdir -p "$d"; cd "$d"
awk -v by=$by -v h=$h 'NR==2||NR==6{print "40";next} NR==4{print by;next} NR==8||NR==12{print "9000.";next} NR==10{print h".";next}
     NR==18||NR==20{print "4000";next} NR==24||NR==32{print "45000.";next} NR==40||NR==42||NR==46{print "4000.0";next}
     NR==52{print "2000.0";next} NR==62||NR==70{print "4500.0";next} {print}' \
  $W/CUBE_SUITE_V2_OMP_RESULTS/runs/Felsic_F10_W3km_R1_modular/INPUT > INPUT
printf 'BOTTOM_BC\n1\nBOTTOM_FLUX (W/m2)\n0.0\nSIDE_BC\n1\nRADIOGENIC\n1\nGEOTHERM\n1\nAIR_THICKNESS (m)\n%s\nAIR_TEMPERATURE (C)\n0.0\n' $air >> INPUT
printf 'radius (m)\n%s\ndepth of the center below the surface (m)\n8000.0\nprofile output every N steps\n100\n' $r > SPHERE
for f in $W/talapas_repo_tables/*; do case ${f##*/} in MAXTEMP_*) continue;; esac; ln -s "$f" .; done
s=$(date +%s); OMP_NUM_THREADS=2 $W/SISTERS_surface/modular/melting_surface.exe > stdout 2> stderr
echo "exit $? after $(( $(date +%s) - s )) s" >> stdout
