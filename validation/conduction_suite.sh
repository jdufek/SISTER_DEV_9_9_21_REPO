#!/bin/bash
# conduction_suite.sh: 3-D heat-conduction validation of the modular model (branch
# conduction-validation). Each run is a folder with INPUT, a VALIDATION file (which switches
# the model to pure conduction: constant properties, no latent heat, no intrusions) and the
# thermodynamics tables; validation_compare.py checks TEMP against the exact solution.
#
#   ./conduction_suite.sh setup     build the model, make the run folders and the tables folder
#   ./conduction_suite.sh submit    Talapas: one job for the tables, then one job per run
#   ./conduction_suite.sh status    one line per run: state, last step, result
#   ./conduction_suite.sh compare   compare every finished run; summary in SUITE/SUMMARY
#   ./conduction_suite.sh local     run every folder here, one after another (Mac checks)
#   ./conduction_suite.sh list      print the case table
#
# On Talapas (login node), once the branch is on GitHub:
#   cd /projects/dufeklab/<user>/SISTERS/SISTER_DEV_12_1_25_REPO_GIT
#   git fetch origin && git worktree add ../SISTERS_validation conduction-validation
#   cd ../SISTERS_validation/validation && ./conduction_suite.sh setup && ./conduction_suite.sh submit
# Results: ./conduction_suite.sh status, then ./conduction_suite.sh compare (writes SUMMARY).
#
# What is checked: "scheme" errors compare the model with what its method (implicit steps in
# x, then y, then z) gives exactly, so they must be at round-off; the errors against the exact
# solutions of the heat equation are the method's own error, which must shrink as dx^2 and dt.
#
# Settings (environment): SET=full|quick (quick: small grids for the Mac), SUITE, SRC, COMPILER,
# FFLAGS, TABLES_FROM (a folder holding comp*.exe and INPUT_COMPOSITION_*, or finished
# *_TABLE_* files), PARTITION, ACCOUNT, WALLTIME.
set -u
SET=${SET:-full}
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
SELF=$HERE/$(basename "${BASH_SOURCE[0]}")
SRC=${SRC:-$(cd "$HERE/.." && pwd)}                 # worktree of branch conduction-validation
SUITE=${SUITE:-$SRC/../CONDUCTION_SUITE}
# compiler: COMPILER, not FC (the Intel module sets FC=ifx in the environment, and ifx has no
# -parallel, which would give a one-core build)
COMPILER=${COMPILER:-ifort}
FFLAGS=${FFLAGS:-"-convert big_endian -parallel"}
IFORT_MODULE=${IFORT_MODULE:-intel-oneapi-compilers/2023.1.0}
TABLES_FROM=${TABLES_FROM:-/projects/dufeklab/shared/Annika/TS_Gravity/FELSIC/Felsic_Submit}
PARTITION=${PARTITION:-compute}
ACCOUNT=${ACCOUNT:-dufeklab}
WALLTIME=${WALLTIME:-23:00:00}
PYTHON=${PYTHON:-python3}
PYMODULE=${PYMODULE:-python3/3.10.13}

# Rock properties for every case (kappa = k/(rho*cp) = 1.01e-6 m^2/s)
K=3.0; RHO=2700.0; CP=1100.0

# Case table. type: 1 sine mode, 2 hot cube, 3 steady linear profile, 4 melting with latent
# heat (1-D in depth: heated from the bottom). The side walls use the model's own boundary,
# the average temperature of each depth layer from the previous step, which lags the profile;
# the horizontal cells are kept wide (5 km, or 1 km in _N40) so the walls barely couple to
# the cells away from them, and pass/fail is judged on the cells away from the side walls.
# name               type  nx  ny  nz   width   height  zwidth   dt_yr  steps nwrite  cube_m depth_m
case_table() {
if [ "$SET" = quick ]; then cat <<'EOF'
sine_N25_dt400       1     25  25  25   5000.   5000.   5000.    400.   25     5      0      0
sine_N50_dt100       1     50  50  50   5000.   5000.   5000.    100.   100    20     0      0
sine_N50_dt200       1     50  50  50   5000.   5000.   5000.    200.   50     10     0      0
sine_noncubic        1     40  60  50   4000.   9000.   5000.    50.    100    20     0      0
steady_N40           3     40  40  40   10000.  10000.  10000.   1000.  50     10     0      0
cube1km_N100         2     100 100 100  25000.  25000.  25000.   50.    200    40     1000   5500
melt_dy100           4     8   100 8    40000.  10000.  40000.   40.    500    100    0      0
melt_dy50            4     8   200 8    40000.  10000.  40000.   10.    2000   400    0      0
EOF
else cat <<'EOF'
sine_N25_dt400       1     25  25  25   5000.   5000.   5000.    400.   25     5      0      0
sine_N50_dt100       1     50  50  50   5000.   5000.   5000.    100.   100    20     0      0
sine_N100_dt25       1     100 100 100  5000.   5000.   5000.    25.    400    80     0      0
sine_N200_dt6.25     1     200 200 200  5000.   5000.   5000.    6.25   1600   320    0      0
sine_N50_dt200       1     50  50  50   5000.   5000.   5000.    200.   50     10     0      0
sine_N50_dt50        1     50  50  50   5000.   5000.   5000.    50.    200    40     0      0
sine_N50_dt25        1     50  50  50   5000.   5000.   5000.    25.    400    80     0      0
sine_noncubic        1     40  60  50   4000.   9000.   5000.    50.    200    40     0      0
sine_noncubic_N200   1     160 240 200  4000.   9000.   5000.    3.125  3200   640    0      0
steady_N200          3     200 200 200  50000.  50000.  50000.   100.   1000   200    0      0
cube1km_N200         2     200 200 200  50000.  50000.  50000.   50.    2600   200    1000   5500
cube3km_N200         2     200 200 200  50000.  50000.  50000.   50.    2600   200    3000   5500
cube5km_N200         2     200 200 200  50000.  50000.  50000.   50.    2600   200    5000   5500
cube1km_N200_dt10    2     200 200 200  50000.  50000.  50000.   10.    2600   200    1000   5500
cube1km_N200_dx125   2     200 200 200  25000.  25000.  25000.   50.    2600   200    1000   5500
melt_dy100           4     8   100 8    40000.  10000.  40000.   40.    500    100    0      0
melt_dy50            4     8   200 8    40000.  10000.  40000.   10.    2000   400    0      0
melt_dy25            4     8   400 8    40000.  10000.  40000.   2.5    8000   1600   0      0
melt_dy50_dt40       4     8   200 8    40000.  10000.  40000.   40.    500    100    0      0
melt_dy50_N40        4     40  200 40   40000.  10000.  40000.   10.    2000   400    0      0
EOF
fi
}
names() { case_table | awk '{print $1}'; }

# the thermodynamics tables the model reads (read_thermo_tables.f90)
TABLE_FILES="TEMPERATURE_TABLE MELT_DENSITY_TABLE SOLID_DENSITY_TABLE WATER OXIDE1 OXIDE2 OXIDE3 OXIDE4 OXIDE5 OXIDE6 OXIDE7 OXIDE8 OXIDE9 OXIDE10 OXIDE11 OXIDE12 OXIDE13 OXIDE14 OXIDE15 OXIDE16"
TABLE_SETS="1 2 3 4 5 6 11"

write_input() {   # <template INPUT> <out> name type nx ny nz w h z dt steps nwrite cube depth
  # The template's depths and horizontal lengths (crust layers, intrusion and extraction boxes,
  # sill sizes...) are for its own domain; validation mode does not use them, but set-up still
  # does (init_properties indexes arrays by them), so they are scaled to the test domain: a
  # 5 km tall domain with the 34 km crust base gave rho(-145) and random crashes at exit.
  local tpl=$1 out=$2; shift 2
  awk -v nx=$3 -v ny=$4 -v nz=$5 -v w=$6 -v h=$7 -v z=$8 -v dt=$9 -v st=${10} -v nw=${11} '
    NR==8{W0=$1} NR==10{H0=$1} NR==12{Z0=$1}
    {line[NR]=$0}
    END{
      fy=h/H0; fx=w/W0; fz=z/Z0
      split("24 28 32 34 36 50 66 92 112 114",vy," "); for(i in vy) sc[vy[i]]=fy
      split("30 40 46 48 52 104 106",vx," ");          for(i in vx) sc[vx[i]]=fx
      split("42 108 110",vz," ");                      for(i in vz) sc[vz[i]]=fz
      for(n=1;n<=NR;n++){
        if(n==2)print nx; else if(n==4)print ny; else if(n==6)print nz
        else if(n==8)print w; else if(n==10)print h; else if(n==12)print z
        else if(n==16)print dt; else if(n==18)print st; else if(n==20)print nw
        else if(n in sc){split(line[n],f," "); printf "%.1f\n", f[1]*sc[n]}
        else print line[n]
      }
    }' "$tpl" > "$out"
}

write_validation() {   # <out> type cube depth
  local tbot=1000.0 ttop=0.0 t0=100.0
  # melting case: solid at 500 C heated from a 1200 C base; melting range 700-1100 C
  [ "$2" = 4 ] && { tbot=1200.0; t0=500.0; }
  cat > "$1" <<EOF
case (1 sine mode, 2 hot cube, 3 steady linear profile)
$2
conductivity k (W/m/K)
$K
density (kg/m^3)
$RHO
heat capacity cp (J/kg/K)
$CP
background temperature T0 (C)
$t0
excess temperature of the sine mode or cube (C)
500.0
cube width (m)
$3
cube center depth below the top of the domain (m)
$4
bottom temperature for case 3 (C)
$tbot
top temperature for case 3 (C)
$ttop
EOF
  [ "$2" = 4 ] && cat >> "$1" <<EOF
solidus for case 4 (C)
700.0
liquidus for case 4 (C)
1100.0
latent heat for case 4 (J/kg)
4.0e5
EOF
  return 0
}

do_build() {
  mkdir -p "$SUITE"
  if [ "$COMPILER" = ifort ]; then   # same compiler as cube_suite.sh and as run.sh loads at run time
    module load $IFORT_MODULE >/dev/null 2>&1
    command -v ifort >/dev/null || { echo "ifort not found (module load $IFORT_MODULE)"; exit 1; }
  fi
  rm -rf "$SUITE/build" "$SUITE/conduction.exe"   # always a clean build with this compiler
  (cd "$SRC/modular" && make FC="$COMPILER" FFLAGS="$FFLAGS" EXE="$SUITE/conduction.exe" BUILD="$SUITE/build") || exit 1
  echo "$COMPILER $FFLAGS" >> "$SUITE/VERSION.build"
  git -C "$SRC" log -1 --format='%H %s' > "$SUITE/VERSION"
  git -C "$SRC" status --short -- modular validation >> "$SUITE/VERSION"
}

do_tables() {   # fill SUITE/tables with comp*.exe + INPUT_COMPOSITION_*, or finished tables
  local t=$SUITE/tables
  mkdir -p "$t"
  if ls "$t"/TEMPERATURE_TABLE_1 >/dev/null 2>&1; then return; fi
  [ -n "$TABLES_FROM" ] || { echo "set TABLES_FROM to a folder with comp*.exe and INPUT_COMPOSITION_* (or *_TABLE_* files)"; exit 1; }
  if ls "$TABLES_FROM"/TEMPERATURE_TABLE_1 >/dev/null 2>&1; then
    for n in $TABLE_SETS; do for b in $TABLE_FILES; do cp "$TABLES_FROM/${b}_$n" "$t/"; done; done
  else
    cp "$TABLES_FROM"/comp*.exe "$TABLES_FROM"/INPUT_COMPOSITION_* "$t/"
  fi
}

do_setup() {
  do_build
  do_tables
  local tpl=$SRC/INPUT
  case_table | while read -r name type nx ny nz w h z dt steps nw cube depth; do
    local d=$SUITE/$name
    mkdir -p "$d"
    write_input "$tpl" "$d/INPUT" "$name" "$type" $nx $ny $nz $w $h $z $dt $steps $nw $cube $depth
    write_validation "$d/VALIDATION" "$type" "$cube" "$depth"
    for n in $TABLE_SETS; do for b in $TABLE_FILES; do ln -sf ../tables/${b}_$n "$d/${b}_$n"; done; done
    write_runscript "$d" "$name"
  done
  echo "$(names | wc -l | tr -d ' ') run folders in $SUITE (set $SET)"
}

write_runscript() {
  cat > "$1/run.sh" <<EOF
#!/bin/bash
#SBATCH --job-name=cond_$2
#SBATCH --partition=$PARTITION
#SBATCH --account=$ACCOUNT
#SBATCH --time=$WALLTIME
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=40
#SBATCH --mem=16G
#SBATCH --output=run.out
#SBATCH --error=run.err
cd "\$SLURM_SUBMIT_DIR"
module load $IFORT_MODULE >/dev/null 2>&1
export OMP_NUM_THREADS=\${SLURM_NTASKS_PER_NODE:-40}
echo "start \$(date)  host \$(hostname)  OMP_NUM_THREADS \$OMP_NUM_THREADS" > RUN_LOG
s=\$(date +%s)
../conduction.exe > stdout.txt 2> stderr.txt
echo "exit \$? after \$(( \$(date +%s) - s )) s; last step \$(tail -n 1 TIMESTEPS 2>/dev/null)" >> RUN_LOG
# keep TEMP and the logs; delete the rest of the model's output
find . -maxdepth 1 -type f ! -name TEMP ! -name INPUT ! -name VALIDATION ! -name 'VALIDATION_*' \\
  ! -name RUN_LOG ! -name run.sh ! -name 'run.*' ! -name 'std*.txt' ! -name TIMESTEPS -delete
module load $PYMODULE >/dev/null 2>&1
$PYTHON $HERE/validation_compare.py "\$PWD" >> RUN_LOG 2>&1
EOF
}

do_submit() {
  command -v sbatch >/dev/null || { echo "sbatch not found (Talapas only; use 'local' here)"; exit 1; }
  local dep=
  if ! ls "$SUITE"/tables/TEMPERATURE_TABLE_1 >/dev/null 2>&1; then
    dep=$(cd "$SUITE/tables" && sbatch --parsable --partition=$PARTITION --account=$ACCOUNT \
      --time=2:00:00 --ntasks=1 --mem=8G --job-name=cond_tables --output=tables.out --error=tables.err \
      --wrap='for n in 1 2 3 4 5 6 11; do exe=$(ls comp$n.exe comp${n}_*.exe 2>/dev/null | head -n 1); ./$exe > out$n; done')
    echo "tables job $dep"
    dep="--dependency=afterok:$dep"
  fi
  for name in $(names); do
    local d=$SUITE/$name
    [ -f "$d/SUBMITTED" ] && continue
    j=$(cd "$d" && sbatch --parsable $dep run.sh) && echo "$j" > "$d/SUBMITTED" && echo "$name $j"
  done
}

do_local() {   # run every folder on this machine, one at a time
  for name in $(names); do
    local d=$SUITE/$name
    [ -f "$d/TEMP" ] && grep -q '^exit 0' "$d/RUN_LOG" 2>/dev/null && continue
    echo "running $name"
    (cd "$d" && s=$(date +%s) && ../conduction.exe > stdout.txt 2> stderr.txt; \
      echo "exit $? after $(( $(date +%s) - s )) s" > RUN_LOG)
  done
  do_compare
}

do_status() {
  for name in $(names); do
    local d=$SUITE/$name st=new
    [ -f "$d/SUBMITTED" ] && st="submitted $(cat "$d/SUBMITTED")"
    [ -f "$d/RUN_LOG" ] && st=$(grep '^exit' "$d/RUN_LOG" | tail -n 1)
    local r=$(tail -n 1 "$d/VALIDATION_RESULT" 2>/dev/null | sed 's/^# //')
    printf '%-22s %-40s %s\n' "$name" "$st" "$r"
  done
}

do_compare() {
  command -v module >/dev/null 2>&1 && module load $PYMODULE >/dev/null 2>&1
  local dirs=
  for name in $(names); do [ -f "$SUITE/$name/TEMP" ] && dirs="$dirs $SUITE/$name"; done
  $PYTHON "$HERE/validation_compare.py" $dirs | tee "$SUITE/SUMMARY"
  $PYTHON "$HERE/convergence.py" "$SUITE" | tee -a "$SUITE/SUMMARY"
  # figures (needs matplotlib) into SUITE/FIGURES, with SUITE/FIGURES/results.csv
  $PYTHON "$HERE/convergence_figures.py" "$SUITE" || echo "figures skipped (matplotlib missing?)"
}

case "${1:-}" in
  setup) do_setup ;;
  build) do_build ;;
  submit) do_submit ;;
  local) do_local ;;
  status) do_status ;;
  compare) do_compare ;;
  list) case_table ;;
  *) sed -n 2,17p "$SELF" ;;
esac
