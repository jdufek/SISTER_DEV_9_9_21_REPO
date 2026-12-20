#!/bin/bash
# run_reg_thermo.sh -- the 10 regression cases with the table curves (MELT_LINEAR 0), MELTS_THERMO 0 (t0_*: constants;
# includes the TABLE_P1 fix, material 1 columns 1-10 kbar) and 1 (t1_*: MELTS cp and latent heat), 2026-12-19
cd "$(dirname "$0")"; R=../room
C="n_def n_er n_sed n_tup n_dist n_dair d_flat d_step d_cone d_cone_lr1"
for c in $C; do for mt in 0 1; do MT=$mt ./ident.sh $R/s_$c t${mt}_$c 0 & done; while [ $(jobs -r | wc -l) -ge 4 ]; do sleep 1; done; done; wait
for c in $C; do printf "%-12s total melt at the end (km3): constants %8.2f  MELTS %8.2f   run time %s s / %s s\n" $c \
 $(tail -1 t0_$c/TotalMelt | awk '{print $1/1e9}') $(tail -1 t1_$c/TotalMelt | awk '{print $1/1e9}') \
 "$(tail -1 t0_$c/stdout|cut -d' ' -f3)" "$(tail -1 t1_$c/stdout|cut -d' ' -f3)"; done
