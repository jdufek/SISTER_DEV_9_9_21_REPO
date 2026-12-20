#!/bin/bash
# ident.sh SRC DST ML [EXE] -- rerun the regression case SRC (its INPUT, TOPO, SPHERE) as DST with SILL_ROOM 0 1 0,
# ERUPT_ROOM 0 1 0 (the defaults) and MELT_LINEAR ML appended
set -eu
W=$HOME/Magma_Dynamics_Work; src=$1; dst=$2; ml=$3; exe=${4:-$W/SISTERS_surface/modular/melting.exe}
rm -rf "$dst"; mkdir -p "$dst"
cp "$src/INPUT" "$dst/"; for f in TOPO SPHERE; do [ -f "$src/$f" ] && cp "$src/$f" "$dst/"; done
cd "$dst"
printf 'SILL_ROOM (weights up down side)\n0 1 0\nERUPT_ROOM (weights floor roof side)\n0 1 0\nMELT_LINEAR\n%s\n' $ml >> INPUT
# env FD "flag width zfrac" (2026-12-20): also TECTONIC_WIDTHS, ELASTIC_THICKNESS and FEEDER_DIKE FEEDER_WIDTH FEEDER_ZFRAC (with MT).
# env MT (2026-12-19): also append the later optional lines with their defaults and MELTS_THERMO MT
if [ -n "${MT:-}" ]; then printf 'SOLIDUS_MIN SOLIDUS_DT_MAX\n650.0 50.0\nTABLE_P1\n1.0 1.0 1.0 1.0 1.0 1.0 1.0\nCONDUCTIVITY\n%s\nMELT_CONDUCTIVITY\n1.5\nSPINUP_YEARS\n0\nSPINUP_DT\n0\nMANTLE_HEAT_FLOW (W/m2)\n0.030\nMELTS_THERMO\n%s\nMELTS_DENSITY\n%s\nTECTONIC_RATES\n%s\nUPPER_CRUST_DEPTH\n%s\n' ${COND:-0.0} $MT ${MD:-1} "${TR:-0 0 0}" ${UCD:-15000} >> INPUT; if [ -n "${FD:-}" ]; then printf 'TECTONIC_WIDTHS\n0 0 0\nELASTIC_THICKNESS\n0\nFEEDER_DIKE FEEDER_WIDTH (m) FEEDER_ZFRAC\n%s\n' "$FD" >> INPUT; fi; fi
for f in $W/talapas_repo_tables/*; do case ${f##*/} in MAXTEMP_*) continue;; esac; ln -s "$f" .; done
s=$(date +%s); OMP_NUM_THREADS=2 "$exe" > stdout 2> stderr || true
echo "exit after $(( $(date +%s) - s )) s" >> stdout
