#!/bin/bash
# fine_examples.sh -- feeder dikes on a resolved grid (2026-12-20): the d_flat regression case on a 3 km x 3 km domain with
# 30 m cells in x and z (BASE_X = BASE_Z = 100; 225 m rows as before), injection zone 2 km; 400 steps of 50 yr.
# The feeder is the most whole x cells within FEEDER_WIDTH 100 m (3 cells, 90 m) and FEEDER_ZFRAC 0.25 of its sill's
# z length (sills 500-800 m, so 4-7 cells, 120-210 m). q_off: FEEDER_DIKE 0; q_on: FEEDER_DIKE 1.
cd "$(dirname "$0")"
rm -rf fine_src; mkdir fine_src
awk 'NR==2||NR==6{print 100; next} NR==8||NR==12{print "3000."; next} NR==40||NR==42{print "2000.0"; next} {print}' \
    ../room/s_d_flat/INPUT > fine_src/INPUT
MT=1 FD="0 100 0.25" ../melt/ident.sh fine_src q_off 0 &
MT=1 FD="1 100 0.25" ../melt/ident.sh fine_src q_on 0 &
wait
