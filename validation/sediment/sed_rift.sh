#!/bin/bash
# sed_rift.sh -- the localized rift rf_same (150 x 255 x 4 cells, 1 km x 225 m x 1 km; 5 mm/yr opening, Gaussian
# widths 15 km in every layer, 4 Myr, no intrusions) with sedimentation; runs in ../geotherm (geo_run.sh).
cd "$(dirname "$0")/../geotherm"
run(){ NX=150 NZ=4 WX=150000. WZ=4000. DT=500 SPIN="0 0" TR="0.005 0.005 0.005" TW="15000 15000 15000" PEVERY=500 \
       TE=${3:-0} SED="$2" ./geo_run.sh $1 1 1 1 1 4500 8000 2000; }
run rs_none "0 0.001" & run rs_half "0.5 0.001" & run rs_full "1.0 0.001" & run rs_half_te15 "0.5 0.001" 15000 &
run rs_slow "1.0 0.0002" & wait
