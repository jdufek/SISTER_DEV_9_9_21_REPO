#!/bin/bash
# run_reg_k3.sh -- the 10 regression cases, table curves, constant solid conductivity 3.0 W/m/K, MELTS_THERMO 0
# (k3t0_*) and 1 (k3t1_*), 2026-12-19; with t0_*, t1_* (run_reg_thermo.sh, conductivity from composition and T)
cd "$(dirname "$0")"; R=../room
C="n_def n_er n_sed n_tup n_dist n_dair d_flat d_step d_cone d_cone_lr1"
for c in $C; do for mt in 0 1; do COND=3.0 MT=$mt ./ident.sh $R/s_$c k3t${mt}_$c 0 & done; while [ $(jobs -r | wc -l) -ge 4 ]; do sleep 1; done; done; wait
