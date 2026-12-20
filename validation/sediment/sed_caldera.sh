#!/bin/bash
# sed_caldera.sh NAME "FILL RATE" [TE] -- the roof-down explosive eruption test (erupt/e_roof: 80^3 cells of 562.5 m,
# 20 air rows, ERUPT_ROOM 0 1 0) run for NSTEP (default 600) steps of 50 yr with the optional lines through
# SEDIMENT_FILL appended (defaults for the rest; FILL 0 = the same run without sediment); TE: ELASTIC_THICKNESS (m).
set -eu
W=$HOME/Magma_Dynamics_Work; R=$(cd "$(dirname "$0")" && pwd)
d=$1; sed=$2; te=${3:-0}
rm -rf "$R/$d"; mkdir -p "$R/$d"; cd "$R/$d"
awk -v ns=${NSTEP:-600} -v no=${NOUT:-100} 'NR==18{print ns;next} NR==20{print no;next} {print}' $W/SURFACE_DEV/erupt/e_roof/INPUT > INPUT
printf 'MELT_LINEAR\n0\nSOLIDUS_MIN SOLIDUS_DT_MAX\n650.0 50.0\nTABLE_P1\n1.0 1.0 1.0 1.0 1.0 1.0 1.0\nCONDUCTIVITY\n0\nMELT_CONDUCTIVITY\n1.5\nSPINUP_YEARS\n0\nSPINUP_DT\n0\nMANTLE_HEAT_FLOW (W/m2)\n0.030\nMELTS_THERMO\n1\nMELTS_DENSITY\n1\nTECTONIC_RATES\n0 0 0\nUPPER_CRUST_DEPTH\n15000\nTECTONIC_WIDTHS\n0 0 0\nELASTIC_THICKNESS\n%s\nFEEDER_DIKE FEEDER_WIDTH (m) FEEDER_ZFRAC\n0 100 0.25\nSEDIMENT_FILL SEDIMENT_RATE (m/yr)\n%s\n' $te "$sed" >> INPUT
for f in $W/talapas_repo_tables/*; do case ${f##*/} in MAXTEMP_*) continue;; esac; ln -s "$f" .; done
s=$(date +%s); OMP_NUM_THREADS=2 ${EXE:-$W/SISTERS_surface/modular/melting.exe} > stdout 2> stderr || true
echo "exit after $(( $(date +%s) - s )) s" >> stdout
