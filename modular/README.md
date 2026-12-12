# MM_2 magma dynamics model: modular version

This is the same model as `../Sisters_BIN_2.f90`, split into one file per stage.
The files are combined with `make`.

## Build

```
make              # gfortran -> melting.exe (Mac)
make FC=ifort     # ifort with the production flags (-convert big_endian -parallel)
make -j8          # compile in parallel
make check        # melting_check.exe: bounds / NaN checks, for debugging
make clean
```

Object and module files go into `build/` (or `build_check/`). Run `melting.exe` in a folder
that contains `INPUT` and the 140 tables, exactly as with the monolithic version.

## Structure

All model variables live in `MODULE run` (`run_mod.f90`). Every subroutine starts with
`USE run`, so the subroutines take no arguments and share all variables, as in the
original program. `ran2` (the seeded random generator) lives in `MODULE utilities`.

`main.f90` calls the stages in this order:

| Stage | File | What it does |
|---|---|---|
| set-up | `open_run_files.f90` | open `INPUT`, the eruption / extraction logs, diagnostic and parameter-echo files; record the start time |
| | `read_thermo_tables.f90` | read the MELTS lookup tables (compositions 1-6, 11) |
| | `read_input.f90` | read `INPUT` |
| | `setup_intrusion_schedule.f90` | random-run switch, intrusion frequency, sill geometry |
| | `allocate_arrays.f90` | allocate the grid arrays |
| | `open_output_files.f90` | open the field and time-series output files |
| | `set_material_constants.f90` | thermal constants, grid spacing, melting-curve parameters |
| | `init_properties.f90` | initial geotherm, composition, porosity, material switch, k / cp / density |
| | `init_melt_fraction.f90` | initial melt fraction |
| | `init_coefficients.f90` | k and cp for the initial melt; finite-volume coefficients (alpha, beta, `ap0`, `Sp`) |
| | `init_diking.f90` | initialize the random diking routine |
| each time step | `step_random_numbers.f90` | per-step random numbers and `ran2` seeds |
| | `tectonic_adjustment.f90` | rifting / compression and sedimentation |
| | `intrude_dikes_sills.f90` | place dikes and sills |
| | `melt_transport.f90` | optional extraction of lower-crust melt and its re-intrusion (volume conserved) |
| | `eruption.f90` | eruption check and melt removal |
| | `record_intrusion_flux.f90` | intrusion flux / volume; reset k, cp, density |
| | `prepare_heat_solve.f90` | max temperature, melt totals, `ap0` |
| | `heat_solve_x.f90`, `heat_solve_y.f90`, `heat_solve_z.f90` | conduction sweeps along x, y, z with melt-fraction update |
| | `update_properties.f90` | update k, cp, density; roll melt fractions to the next step |
| | `write_output.f90` | periodic 3-D field output |
| | `melt_statistics.f90` | melt volumes, depth statistics, time series |
| | `hf_output.f90` | high-frequency output for forward geophysics |
| end | `finalize_run.f90` | final volume flux, `MAXTEMP`, elapsed time |

`dike_writer.f90` (`DikeWriter`) is not called; it is kept for reference.

## Changes since `sisters-modular-v1`

The tag `sisters-modular-v1` is the mechanical split, with results identical to the monolithic
code. Later changes, which alter results:

- **Sill placement in mush mode** (INPUT line 76 = 1), in `intrude_dikes_sills.f90`:
  - Each sill center is drawn at random within `START_WIDTH` to `START_WIDTH + INTRUSION_WIDTH`
    in x, and within the matching z values (INPUT lines 62, 64, 70, 72). Previously the centers
    were drawn around the middle of the domain.
  - The dike still leans by -5 to +4 cells over the domain height. Its line is now chosen so
    that it reaches the sill center at the sill depth.
  - Sill depth is random, with the whole sill between `START_DEPTH` and `START_DEPTH` + intrusion
    thickness (INPUT lines 66 and 68). Previously every sill sat one cell above `START_DEPTH`.
  - A dike that meets melt above `CRITICAL_MELT` lower down still stops there. The sill center
    is then kept inside the x-z box.
  - Each sill is logged in `INTRUSION_LOCATION`.
  - `INTRUSION_VOLUME` and `M_VOLUME` no longer count mush-mode sill cells twice.
- **Melt extraction**, in `melt_transport.f90`, set by new INPUT lines 99-114 (the monolithic
  code reads only the first 98 lines, so it can use the same INPUT):
  - The extraction can be switched on or off, and the minimum volume is now set in INPUT
    (previously 1 km^3 in the code).
  - Melt is collected from the lowest 10 km of the crust, under the sill box (mush mode) or in
    the injection region (otherwise). When the drainable melt exceeds the minimum, every basalt
    cell above melt fraction 0.4 is drained to 0.4 and 1131 C, as before.
  - The drained volume is re-intruded as fully molten composition-11 cells, in a near-square
    sill centered at random in the INPUT re-intrusion region. Volume carried over: less than one
    column's worth goes to the next extraction.
  - The column beneath the new sill is pushed down, so no existing melt is overwritten.
  - `EXTRACT_BALANCE` logs each step's extracted, re-intruded and carried volumes.
  - Previously the melt was re-intruded at 40-50 km depth, below the Moho, and its volume was
    not conserved.

## How it was made

Phase 1 is a purely mechanical split of `Sisters_BIN_2.f90` at commit 3a8d90d. Each
subroutine's header gives the original line range. Only two kinds of edit were made:

- The `IF (JUNK) THEN ... END IF` wrapper around the first part of the time step was
  removed. `JUNK` is set `.TRUE.` on the line before, so that code always ran.
- `== .TRUE.` / `== .FALSE.` became `.eqv.`. The meaning is identical, and gfortran
  now builds without a sed step.

Check: a 10-step run of the production `INPUT` gives all 337 output files byte-for-byte
identical to the monolithic build (gfortran -O2). The only difference is `ELLAPSED_TIME`.
