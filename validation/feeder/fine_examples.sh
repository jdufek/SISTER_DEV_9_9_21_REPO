#!/bin/bash
# fine_examples.sh -- feeder dikes on a resolved grid (2026-12-20): the d_flat regression case refined to 150 m cells in
# x and z (BASE_X = BASE_Z = 60 over 9 km), so the 500 m DIKE WIDTH is 3 cells (FEEDER_MIN_CELLS); 400 steps of 50 yr.
# h_off: FEEDER_DIKE 0; h_on600: FEEDER_DIKE 1, mean z length 600 m (at most the sill's z length, 800 m at most here).
cd "$(dirname "$0")"
rm -rf fine_src; mkdir fine_src; cp ../room/s_d_flat/INPUT fine_src/
for f in TOPO SPHERE; do [ -f ../room/s_d_flat/$f ] && cp ../room/s_d_flat/$f fine_src/; done
awk 'NR==2||NR==6{print 60; next}{print}' ../room/s_d_flat/INPUT > fine_src/INPUT
MT=1 FD="0 0"   ../melt/ident.sh fine_src h_off 0 &
MT=1 FD="1 600" ../melt/ident.sh fine_src h_on600 0 &
wait
