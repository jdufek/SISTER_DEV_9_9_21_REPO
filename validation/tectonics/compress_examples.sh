#!/bin/bash
# compress_examples.sh -- localized compression without intrusions (2026-12-20): the rift_examples.sh grid made deeper for the
# crustal root (150 km x 67.5 km x 4 km; 1 km x 225 m x 1 km cells, 300 rows), 4.5 km of air, 500-yr steps, 4 Myr,
# -2.5 mm/yr in every layer (10 km of shortening, half the rifts' opening); Gaussian zones (TECTONIC_WIDTHS, m) and
# elastic thickness (ELASTIC_THICKNESS, m).
cd "$(dirname "$0")"
run(){ NY=300 NX=150 NZ=4 WX=150000. WZ=4000. DT=500 SPIN="0 0" TR="-0.0025 -0.0025 -0.0025" TW="$2" TE=$3 PEVERY=500 \
       ./geo_run.sh $1 1 1 1 1 4500 8000 2000; }
run cp_same          "15000 15000 15000" 0 &
run cp_same_te15     "15000 15000 15000" 15000 &
run cp_lower_wide    "15000 35000 15000" 0 &
run cp_mantle_narrow "20000 20000 8000" 0 &
wait
