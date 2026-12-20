#!/bin/bash
# reg_off.sh -- the 10 regression cases with the build before the feeder dike (p_) and with FEEDER_DIKE 0 (o_; FEEDER_WIDTH 100, FEEDER_ZFRAC 0.25)
cd "$(dirname "$0")"; P=${PREV:?path of the previous build}
C="n_def n_er n_sed n_tup n_dist n_dair d_flat d_step d_cone d_cone_lr1"
for c in $C; do MT=1 ../melt/ident.sh ../room/s_$c p_$c 0 $P & MT=1 FD="0 100 0.25" ../melt/ident.sh ../room/s_$c o_$c 0 &
 while [ $(jobs -r | wc -l) -ge 4 ]; do sleep 1; done; done; wait
for c in $C; do ../room/cmpdir.sh p_$c o_$c; done
