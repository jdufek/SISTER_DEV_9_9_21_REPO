#!/bin/bash
# cal_examples.sh -- caldera sediment examples (cal_run.sh), 100 kyr: no sediment; half fill at 0.02 m/yr with local
# Airy and with flexure (Te 10 km); full fill with flexure.
cd "$(dirname "$0")"
OMP=2 ./cal_run.sh cal_none "0 0.02" & OMP=2 ./cal_run.sh cal_half "0.5 0.02" &
OMP=2 ./cal_run.sh cal_half_te10 "0.5 0.02" 10000 & OMP=2 ./cal_run.sh cal_full_te10 "1.0 0.02" 10000 & wait
