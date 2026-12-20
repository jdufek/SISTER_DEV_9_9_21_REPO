#!/bin/bash
# reg_on.sh -- the 10 regression cases with FEEDER_DIKE 1, mean z length 600 m (f_); compare with FEEDER_DIKE 0 (o_)
cd "$(dirname "$0")"
C="n_def n_er n_sed n_tup n_dist n_dair d_flat d_step d_cone d_cone_lr1"
for c in $C; do MT=1 FD="1 600" ../melt/ident.sh ../room/s_$c f_$c 0 &
 while [ $(jobs -r | wc -l) -ge 4 ]; do sleep 1; done; done; wait
for c in $C; do printf "%-11s exit: %-14s melt end (km3): off %7.3f on %7.3f | intruded (km3): off %7.3f on %7.3f | %s\n" $c \
 "$(tail -1 f_$c/stdout)" $(tail -1 o_$c/TotalMelt | awk '{print $1/1e9}') $(tail -1 f_$c/TotalMelt | awk '{print $1/1e9}') \
 $(awk '{s+=$2} END {print s/1e9}' o_$c/fort.99997123 2>/dev/null || echo 0) $(awk '{s+=$2} END {print s/1e9}' f_$c/fort.99997123 2>/dev/null || echo 0) \
 "$(grep feeder f_$c/SILL_ROOM_SUMMARY | awk '{print $NF}' | tr '\n' ' ')"; done
