# Makefile for the modular magma dynamics model (MM_2)
#
#   make                 build melting.exe with gfortran (Mac default)
#   make FC=ifort        build with ifort, production flags (Talapas)
#   make check           build melting_check.exe: bounds / NaN checking, for debugging
#   make -j8             compile in parallel
#   make clean           remove objects, module files and executables
#
# Every subroutine shares the model variables through MODULE run (run_mod.f90),
# and ran2 through MODULE utilities, so those two are compiled first; the melting curves are in MODULE
# melt_curve (2026-12-19).

# ---------------------------------------------------------------- compiler
ifeq ($(origin FC),default)
  FC = gfortran
endif

ifneq (,$(findstring ifort,$(FC))$(findstring ifx,$(FC)))
  # production flags on Talapas
  MODDIR_FLAG = -module
  # OpenMP (2026-12-15): the heat sweeps are parallel; threads from OMP_NUM_THREADS. -parallel
  # (auto-parallelization) left them serial and is dropped so the two do not compete.
  FFLAGS ?= -convert big_endian -qopenmp
  CHECKFLAGS ?= -convert big_endian -O0 -g -check all -traceback -fpe0
else
  MODDIR_FLAG = -J
  FFLAGS ?= -O2 -fconvert=big-endian -ffree-line-length-none -fopenmp
  CHECKFLAGS ?= -O0 -g -fconvert=big-endian -ffree-line-length-none \
                -fcheck=all -fbacktrace -ffpe-trap=invalid,zero,overflow
endif

ifeq ($(shell uname),Darwin)
  export MACOSX_DEPLOYMENT_TARGET ?= 14.0
endif

EXE ?= melting.exe
# objects and .mod files go in $(BUILD), not in the source folder
BUILD ?= build

# ---------------------------------------------------------------- sources
# modules first
MODS = run_mod.f90 utilities.f90 melt_curve.f90

# set-up, in the order they are called
SETUP = open_run_files.f90 read_thermo_tables.f90 read_input.f90 \
        setup_intrusion_schedule.f90 allocate_arrays.f90 open_output_files.f90 \
        set_material_constants.f90 conductivity.f90 init_properties.f90 init_melt_fraction.f90 \
        init_coefficients.f90 init_diking.f90 sphere.f90 boundaries.f90 shift.f90 air.f90 surface.f90 pressure.f90 accommodation.f90

# one time step, in the order they are called
STEP  = step_random_numbers.f90 tectonic_adjustment.f90 tectonics.f90 intrude_dikes_sills.f90 \
        chamber.f90 stress.f90 eruption.f90 sediment.f90 erosion.f90 creep.f90 fastrun.f90 record_intrusion_flux.f90 \
        prepare_heat_solve.f90 heat_solve_x.f90 heat_solve_y.f90 heat_solve_z.f90 \
        update_properties.f90 write_output.f90 melt_statistics.f90 hf_output.f90

OTHER = finalize_run.f90 dike_writer.f90 main.f90

SRCS = $(MODS) $(SETUP) $(STEP) $(OTHER)
OBJS = $(addprefix $(BUILD)/,$(SRCS:.f90=.o))
MODOBJS = $(BUILD)/run_mod.o $(BUILD)/utilities.o $(BUILD)/melt_curve.o
SUBOBJS = $(filter-out $(MODOBJS),$(OBJS))

# ---------------------------------------------------------------- rules
all: $(EXE)

$(EXE): $(OBJS)
	$(FC) $(FFLAGS) -o $@ $(OBJS)

$(BUILD)/%.o: %.f90 | $(BUILD)
	$(FC) $(FFLAGS) $(MODDIR_FLAG) $(BUILD) -c $< -o $@

$(BUILD):
	mkdir -p $(BUILD)

# module dependencies: every subroutine uses run (and some use utilities)
$(SUBOBJS): $(MODOBJS)
$(BUILD)/melt_curve.o: $(BUILD)/run_mod.o

# debug build, with its own object folder
check:
	$(MAKE) BUILD=build_check FFLAGS="$(CHECKFLAGS)" EXE=melting_check.exe

clean:
	rm -rf build build_check melting.exe melting_check.exe

.PHONY: all check clean
