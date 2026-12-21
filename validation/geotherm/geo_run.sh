#!/bin/bash
# geo_run.sh NAME GEOTHERM BOTTOM_BC SIDE_BC RADIOGENIC AIR_M [NSTEP NOUT] -- the d_flat test (40x255x40, 225 m rows)
# with the given starting-geotherm and boundary options and NSTEP steps (default 1), writeout every NOUT.
# No intrusions (sphere test mode, radius -1 m; center profile every 100 steps in SPHERE_PROFILES). Env TOPO: a TOPO file.
# Env RAD, SD, PEVERY: sphere radius (m; -1 none), center depth (m), profile interval. Env MT, MD, TR ("u l m" m/yr), UCD: MELTS_THERMO, MELTS_DENSITY, TECTONIC_RATES, UPPER_CRUST_DEPTH, TW ("u l m" m): TECTONIC_WIDTHS, TE (m): ELASTIC_THICKNESS (with SPIN). Env DT: time step (yr). Env NX NZ WX WZ: BASE_X, BASE_Z, WIDTH, ZWIDTH (m, with a decimal point) for a wider grid. Env SED ("fill rate", with SPIN): SEDIMENT_FILL, SEDIMENT_RATE; SEDTE: SEDIMENT_TE_MIN (m, default 1000; 0 local Airy for the sediment load). Env NY: BASE_Y (225 m rows kept: HEIGHT = 225*NY) for a deeper grid.
set -eu
W=$HOME/Magma_Dynamics_Work; R=$(cd "$(dirname "$0")" && pwd)
d=$1; g=$2; bb=$3; sb=$4; rg=$5; air=$6; ns=${7:-1}; no=${8:-1}
rm -rf "$R/$d"; mkdir -p "$R/$d"; cd "$R/$d"
topo=none; [ -n "${TOPO:-}" ] && { cp "$TOPO" TOPO; topo=TOPO; }
awk -v ny="${NY:-}" -v nx="${NX:-}" -v nz="${NZ:-}" -v wx="${WX:-}" -v wz="${WZ:-}" -v dt="${DT:-}" -v topo=$topo -v g=$g -v bb=$bb -v sb=$sb -v rg=$rg -v air=$air -v ns=$ns -v no=$no '
 NR==4 && ny!=""{print ny;next} NR==10 && ny!=""{print 225*ny".";next} NR==2 && nx!=""{print nx;next} NR==6 && nz!=""{print nz;next} NR==8 && wx!=""{print wx;next} NR==12 && wz!=""{print wz;next}
 (NR==30 || NR==48) && wx!=""{print 3*wx/nx;next}
 NR==16 && dt!=""{print (index(dt,".")?dt:dt".0");next} NR==18{print ns;next} NR==20{print no;next}
 prev~/^GEOTHERM/{print g;prev=$0;next} prev~/^BOTTOM_BC/{print bb;prev=$0;next} prev~/^SIDE_BC/{print sb;prev=$0;next}
 prev~/^RADIOGENIC/{print rg;prev=$0;next} prev~/^AIR_THICKNESS/{print air;prev=$0;next}
 prev~/^TOPO_FILE/{print topo;prev=$0;next} {print;prev=$0}' \
 $W/SURFACE_DEV/melt/m0_d_flat/INPUT > INPUT
# env SPIN="YEARS DT" (and COND, default 0 = mineral/temperature model): append the optional lines through SPINUP_YEARS and SPINUP_DT (defaults for the others)
if [ -n "${SPIN:-}" ]; then set -- $SPIN; printf 'SOLIDUS_MIN SOLIDUS_DT_MAX\n650.0 50.0\nTABLE_P1\n1.0 1.0 1.0 1.0 1.0 1.0 1.0\nCONDUCTIVITY\n%s\nMELT_CONDUCTIVITY\n1.5\nSPINUP_YEARS\n%s\nSPINUP_DT\n%s\nMANTLE_HEAT_FLOW (W/m2)\n%s\nMELTS_THERMO\n%s\nMELTS_DENSITY\n%s\nTECTONIC_RATES\n%s\nUPPER_CRUST_DEPTH\n%s\nTECTONIC_WIDTHS\n%s\nELASTIC_THICKNESS\n%s\n' ${COND:-0} $1 $2 ${QM:-0.030} ${MT:-1} ${MD:-1} "${TR:-0 0 0}" ${UCD:-15000} "${TW:-0 0 0}" ${TE:-0} >> INPUT; fi
# env SED="FILL RATE" (with SPIN): append FEEDER_DIKE (off) and SEDIMENT_FILL SEDIMENT_RATE (m/yr)
if [ -n "${SED:-}" ]; then printf 'FEEDER_DIKE FEEDER_WIDTH (m) FEEDER_ZFRAC\n0 100 0.25\nSEDIMENT_FILL SEDIMENT_RATE (m/yr)\n%s\nCOLLAPSE_MODE\n1\nSEDIMENT_TE_MIN (m)\n%s\n' "$SED" "${SEDTE:-1000}" >> INPUT; fi
printf 'radius (m)\n%s\ndepth of the center below the surface (m)\n%s\n' ${RAD:--1.0} ${SD:-8000.0} > SPHERE; printf 'profile output every N steps\n%s\n' ${PEVERY:-100} >> SPHERE
for f in $W/talapas_repo_tables/*; do case ${f##*/} in MAXTEMP_*) continue;; esac; ln -s "$f" .; done
OMP_NUM_THREADS=4 ${EXE:-$W/SISTERS_surface/modular/melting.exe} > stdout 2> stderr || true
