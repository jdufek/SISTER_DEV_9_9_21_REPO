#!/bin/bash
# run_topo.sh NAME EXE MODE NREL NAIR KIND [LAYER_REFERENCE]
# 40 x (245+NREL+NAIR) x 40 cells of 225 m: 45 km crust and 10.125 km mantle below the LOWEST ground, NREL rows of
# relief (TOPO kind from make_topo.py; KIND none = no TOPO file), NAIR air rows above the highest ground (0 C).
# GEOTHERM=1, BOTTOM_BC=1, SIDE_BC=1, RADIOGENIC=1, random_run off.
#  MODE cool: no intrusion (sphere test with radius -1), 4000 steps of 50 yr, sections written at the end.
#  MODE dist: a distributed sill every step (no mush box), 400 steps.
set -eu
W=$HOME/Magma_Dynamics_Work; T=$(cd "$(dirname "$0")" && pwd)
d=$1; exe=$2; mode=$3; nr=$4; na=$5; kind=$6; lr=${7:-0}
by=$((245+nr+na)); h=$((225*by)); air=$((225*na))
rm -rf "$d"; mkdir -p "$d"; cd "$d"
if [ "$mode" = cool ]; then
 awk -v by=$by -v h=$h 'NR==2||NR==6{print "40";next} NR==4{print by;next} NR==8||NR==12{print "9000.";next} NR==10{print h".";next}
     NR==18||NR==20{print "4000";next} NR==24||NR==32{print "45000.";next} NR==40||NR==42||NR==46{print "4000.0";next}
     NR==52{print "2000.0";next} NR==62||NR==70{print "4500.0";next} NR==80{print "0";next} NR==82{print "999999";next} {print}' \
  $W/CUBE_SUITE_V2_OMP_RESULTS/runs/Felsic_F10_W3km_R1_modular/INPUT > INPUT
 printf 'radius (m)\n-1.0\ndepth of the center below the surface (m)\n8000.0\nprofile output every N steps\n100\n' > SPHERE
else
 awk -v by=$by -v h=$h 'NR==2||NR==6{print "40";next} NR==4{print by;next} NR==8||NR==12{print "9000.";next} NR==10{print h".";next}
     NR==14{print "1";next} NR==18||NR==20{print "400";next} NR==24||NR==32{print "45000.";next} NR==40||NR==42||NR==46{print "4000.0";next}
     NR==50{print "0.0";next} NR==52{print "2000.0";next} NR==62||NR==70{print "4500.0";next} NR==76{print "0";next}
     NR==80{print "0";next} NR==82{print "999999";next} {print}' \
  $W/CUBE_SUITE_V2_OMP_RESULTS/runs/Felsic_F10_W3km_R1_modular/INPUT > INPUT
fi
tf=none; if [ "$kind" != none ]; then /usr/bin/python3 "$T/make_topo.py" $kind $nr; tf=TOPO; fi
printf 'BOTTOM_BC\n1\nBOTTOM_FLUX (W/m2)\n0.0\nSIDE_BC\n1\nRADIOGENIC\n1\nGEOTHERM\n1\nAIR_THICKNESS (m)\n%s\nAIR_TEMPERATURE (C)\n0.0\nTOPO_FILE\n%s\nLAYER_REFERENCE\n%s\n' $air $tf $lr >> INPUT
for f in $W/talapas_repo_tables/*; do case ${f##*/} in MAXTEMP_*) continue;; esac; ln -s "$f" .; done
s=$(date +%s); OMP_NUM_THREADS=2 "$exe" > stdout 2> stderr || true
echo "exit after $(( $(date +%s) - s )) s" >> stdout
