#!/bin/bash
# tect_examples.sh -- extension/compression examples without intrusions (2026-12-19): d_flat grid (9 km x 57 km,
# 225 m cells), 4.5 km of air, 500-yr steps, 2 Myr; rates (m/yr) upper crust, lower crust, mantle. 1.5 mm/yr across
# the 9 km width is a strain rate of 5.3e-15 1/s (about 15 mm/yr spread over a 90 km rift). tx_fast: stress test,
# 5 mm/yr for 1 Myr. tx_k3: the uniform case with constant properties, for the 1-D check (tect_check_1d.py).
cd "$(dirname "$0")"
run(){ DT=500 SPIN="0 0" TR="$2" PEVERY=100 ./geo_run.sh $1 1 1 1 1 4500 ${3:-4000} 1000; }
run tx_none    "0 0 0" &
run tx_uniform "0.0015 0.0015 0.0015" &
run tx_mantle  "0.0015 0.0015 0.003" &
run tx_lower   "0.00075 0.00225 0.0015" &
wait
run tx_compr   "-0.0005 -0.0005 -0.0005" &
run tx_fast    "0.005 0.005 0.005" 2000 &
COND=3.0 MT=0 MD=0 run tx_k3 "0.0015 0.0015 0.0015" &
wait
