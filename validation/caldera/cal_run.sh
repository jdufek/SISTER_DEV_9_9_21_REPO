#!/bin/bash
# cal_run.sh NAME "FILL RATE" [TE] -- caldera test (2026-12-20): the modern flat deck (melt/m0_d_flat: 225 m cells,
# continuous geotherm, radiogenic heat, MELTS tables, mantle below 45 km, 10 air rows) on an 18 x 18 km footprint
# (80 x 255 x 80 cells) with a 6 x 6 x 2 km mush body (material 11, 1000 C) whose top is 4 km deep at the center,
# sills fed only into the mush area, explosive eruptions (checked every step, at least 0.1 km3) closed roof down,
# SEDIMENT_FILL and SEDIMENT_RATE (m/yr) from "FILL RATE", TE: ELASTIC_THICKNESS (m). Env NSTEP (default 2000 steps of
# 50 yr = 100 kyr), NOUT (writeout, default 500), FREQ (average steps between sills, default 3: the eruption check is skipped in a step with a sill and the step before one), MUSHT (C, 1000), COLLAPSE (COLLAPSE_MODE: 1 roof block, default; 0 per column), SEDTE (SEDIMENT_TE_MIN, m, default 1000; 0 local Airy for the sediment load).
set -eu
W=$HOME/Magma_Dynamics_Work; R=$(cd "$(dirname "$0")" && pwd)
d=$1; sed=$2; te=${3:-0}
rm -rf "$R/$d"; mkdir -p "$R/$d"; cd "$R/$d"
python3 - "$W/SURFACE_DEV/melt/m0_d_flat/INPUT" "${NSTEP:-2000}" "${NOUT:-500}" "${FREQ:-3}" "${MUSHT:-1000}" <<'PY' > INPUT
import sys
src,ns,no,fr,mt=sys.argv[1:]
L=open(src).read().split('\n')
set_={'BASE_X':'80','BASE_Z':'80','WIDTH (REAL':'18000.','ZWIDTH':'18000.','TIMESTEPS':ns,'FREQUENCY OF WRITEOUT':no,
 'FREQUENCY (INTEGER)':fr,'FLAG for calculating initial mush':'1','Intrusion distance from western':'6000.0',
 'Intrusion width EW':'6000.0','Intrusion depth':'4000.0','Intrusion thickness':'2000.0',
 'Intrusion distance from southern':'6000.0','!Intrusion NS Width':'6000.0','Initial Mush Temperature':mt+'.0',
 'Switch for intrusion only in to mush':'1','Flag for temperature control':'1',
 'Frequency for checking for eruption':'1','Minimum Eruption Volume':'100000000.','Effusive (1) or Explosive':'2'}
out=[];i=0
while i<len(L):
    out.append(L[i])
    for k,v in set_.items():
        if L[i].startswith(k) and i+1<len(L):
            out.append(v); i+=1; break
    i+=1
print('\n'.join(out).rstrip('\n'))
PY
printf 'SOLIDUS_MIN SOLIDUS_DT_MAX\n650.0 50.0\nTABLE_P1\n1.0 1.0 1.0 1.0 1.0 1.0 1.0\nCONDUCTIVITY\n0\nMELT_CONDUCTIVITY\n1.5\nSPINUP_YEARS\n0\nSPINUP_DT\n0\nMANTLE_HEAT_FLOW (W/m2)\n0.030\nMELTS_THERMO\n1\nMELTS_DENSITY\n1\nTECTONIC_RATES\n0 0 0\nUPPER_CRUST_DEPTH\n15000\nTECTONIC_WIDTHS\n0 0 0\nELASTIC_THICKNESS\n%s\nFEEDER_DIKE FEEDER_WIDTH (m) FEEDER_ZFRAC\n0 100 0.25\nSEDIMENT_FILL SEDIMENT_RATE (m/yr)\n%s\nCOLLAPSE_MODE\n%s\nSEDIMENT_TE_MIN (m)\n%s\n' $te "$sed" ${COLLAPSE:-1} ${SEDTE:-1000} >> INPUT
for f in $W/talapas_repo_tables/*; do case ${f##*/} in MAXTEMP_*) continue;; esac; ln -s "$f" .; done
s=$(date +%s); OMP_NUM_THREADS=${OMP:-2} ${EXE:-$W/SISTERS_surface/modular/melting.exe} > stdout 2> stderr || true
echo "exit after $(( $(date +%s) - s )) s" >> stdout
