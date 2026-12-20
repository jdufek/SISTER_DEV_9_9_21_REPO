#!/bin/bash
# rift_examples.sh -- localized (rift-neck) extension without intrusions (2026-12-19): 150 km x 57 km x 4 km grid
# (1 km x 225 m x 1 km cells), 4.5 km of air, 500-yr steps, 4 Myr, 5 mm/yr opening in every layer (20 km in all);
# Gaussian thinning zones (TECTONIC_WIDTHS, m) per layer: upper crust, lower crust, mantle.
cd "$(dirname "$0")"
run(){ NX=150 NZ=4 WX=150000. WZ=4000. DT=500 SPIN="0 0" TR="0.005 0.005 0.005" TW="$2" PEVERY=500 \
       ./geo_run.sh $1 1 1 1 1 4500 8000 2000; }
run rf_same        "15000 15000 15000" &
run rf_mantle_narrow "20000 20000 8000" &
run rf_mantle_wide "15000 15000 40000" &
run rf_lower_wide  "15000 35000 15000" &
wait
