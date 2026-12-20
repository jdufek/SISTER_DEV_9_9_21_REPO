#!/bin/bash
# flex_examples.sh -- flexural isostasy of a rift neck (2026-12-20): the rf_same rift of rift_examples.sh (150 km x 57 km
# x 4 km grid, 5 mm/yr in every layer, 4 Myr, Gaussian zones 15 km) with elastic thickness Te (ELASTIC_THICKNESS, m):
# 0 (local Airy; must match rf_same), 10 m (flexure code in the Airy limit), 5, 15 and 30 km; and the narrow-mantle
# rift (20/20/8 km) with Te 15 km.
cd "$(dirname "$0")"
run(){ NX=150 NZ=4 WX=150000. WZ=4000. DT=500 SPIN="0 0" TR="0.005 0.005 0.005" TW="$2" TE=$3 PEVERY=500 \
       ./geo_run.sh $1 1 1 1 1 4500 8000 2000; }
run fx_te0      "15000 15000 15000" 0 &
run fx_te10m    "15000 15000 15000" 10 &
run fx_te5      "15000 15000 15000" 5000 &
run fx_te15     "15000 15000 15000" 15000 &
run fx_te30     "15000 15000 15000" 30000 &
run fx_narrow15 "20000 20000 8000" 15000 &
wait
