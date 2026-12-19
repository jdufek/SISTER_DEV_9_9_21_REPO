#!/bin/bash
# run_reg.sh -- the 10 regression cases with MELT_LINEAR 1 (compared with the step-6 build, ../room/s_*) and 0
cd "$(dirname "$0")"; R=../room
C="n_def n_er n_sed n_tup n_dist n_dair d_flat d_step d_cone d_cone_lr1"
for c in $C; do for ml in 1 0; do ./ident.sh $R/s_$c m${ml}_$c $ml & done; while [ $(jobs -r | wc -l) -ge 4 ]; do sleep 1; done; done; wait
for c in $C; do $R/cmpdir.sh $R/s_$c m1_$c; done
for c in $C; do printf "%-12s total melt at the end (km3): linear %8.2f  table %8.2f   run time %s s / %s s\n" $c \
 $(tail -1 m1_$c/TotalMelt | awk '{print $1/1e9}') $(tail -1 m0_$c/TotalMelt | awk '{print $1/1e9}') \
 "$(tail -1 m1_$c/stdout|cut -d' ' -f3)" "$(tail -1 m0_$c/stdout|cut -d' ' -f3)"; done
