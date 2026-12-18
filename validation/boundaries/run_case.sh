#!/bin/bash
# run_case.sh NAME BOTTOM_BC BOTTOM_FLUX SIDE_BC RADIOGENIC [GEOTHERM] -- no-intrusion run on the 55 km test domain:
# 40 x 245 x 40 cells of 225 m (9 x 55.125 x 9 km), flat surface, Moho 45 km (10.125 km mantle), 4000 steps of 50 yr.
# Intrusions are off through the sphere test mode with a radius of -1 m (no sphere cells); its y profile through
# the domain center is written every 100 steps.
set -eu
W=$HOME/Magma_Dynamics_Work; d=$1
rm -rf "$d"; mkdir -p "$d"; cd "$d"
awk 'NR==2||NR==6{print "40";next} NR==4{print "245";next} NR==8||NR==12{print "9000.";next} NR==10{print "55125.";next}
     NR==18||NR==20{print "4000";next} NR==24||NR==32{print "45000.";next} NR==40||NR==42||NR==46{print "4000.0";next}
     NR==52{print "2000.0";next} NR==62||NR==70{print "4500.0";next} {print}' \
  $W/CUBE_SUITE_V2_OMP_RESULTS/runs/Felsic_F10_W3km_R1_modular/INPUT > INPUT
printf 'BOTTOM_BC\n%s\nBOTTOM_FLUX (W/m2)\n%s\nSIDE_BC\n%s\nRADIOGENIC\n%s\nGEOTHERM\n%s\n' $2 $3 $4 $5 ${6:-0} >> INPUT
printf 'radius (m)\n-1.0\ndepth of the center below the surface (m)\n8000.0\nprofile output every N steps\n100\n' > SPHERE
for f in $W/talapas_repo_tables/*; do ln -s "$f" .; done
s=$(date +%s); OMP_NUM_THREADS=2 $W/SISTERS_surface/modular/melting_surface.exe > stdout 2> stderr
echo "exit $? after $(( $(date +%s) - s )) s" >> stdout
