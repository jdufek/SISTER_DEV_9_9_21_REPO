PROGRAM MM_2
!------------------------------------------------------------------------!
!MagmaSimulator 3D
!2025 version adapted for more control of intrusion and eruption parameters
!Improved handling of thermodynamic data
!Multilayer LDM Model with new densities 11/27/19
!Better control of random seed
!_______________________________________________________________________!
!
! Modular version: the program is split into subroutines that share all
! variables through MODULE run (run_mod.f90). Build with make (see Makefile).
!----------------------------------------------------------------------------!
USE run
USE melt_curve, ONLY: init_melt_curves   ! table melting curves (2026-12-19)
IMPLICIT NONE

!---------------------------- set-up ---------------------------------------!
CALL open_run_files
CALL read_thermo_tables
CALL read_input
CALL setup_intrusion_schedule
CALL allocate_arrays
CALL open_output_files
CALL set_material_constants
CALL init_melt_curves   ! melting curves from the tables, SOLIDUS_INFO (2026-12-19)
CALL init_conductivity  ! rock conductivity from the MELTS mineral modes, CONDUCTIVITY_INFO (2026-12-19)
CALL init_surface       ! ground surface and Moho row of each column; TOPO file (2026-12-18)
CALL init_properties
CALL init_air           ! air rows above JSURF (2026-12-18); nothing without air
CALL init_geotherm       ! GEOTHERM=1: continuous steady starting geotherm (2026-12-18)
CALL init_pressure       ! lithostatic pressure of every cell; PRESSURE_MODE (2026-12-18)
CALL init_accommodation  ! SILL_ROOM weights (up, down, side) for sills (2026-12-18)
CALL init_melt_fraction
CALL init_sphere         ! sphere-cooling test, only if a file SPHERE exists (2026-12-18)
CALL init_coefficients
CALL init_tectonics      ! extension/compression, TECTONICS_INFO (2026-12-19)
CALL init_sediment       ! sedimentation, SEDIMENT_INFO (2026-12-20)
CALL init_erosion        ! surface diffusion, EROSION_INFO (2026-12-30)
CALL init_creep          ! lower-crust creep, CREEP_INFO (2026-12-30)
CALL init_boundaries     ! boundary options (2026-12-18); the original boundaries unless INPUT sets them
CALL spinup_geotherm     ! SPINUP_YEARS>0: conduction before step 1 (2026-12-19)
CALL init_diking
CALL init_chamber       ! CHAMBER_MODE 1: overpressure bodies, CHAMBER_* files (2026-12-21)
CALL init_stress        ! STRESS_MODE 1: tectonic stress SIGT, STRESS_* files (2026-12-24)
CALL init_fastrun       ! supply flux, thermal output regions and files (2026-12-31)

!---------------------------- time steps -----------------------------------!
DO ZZ=1,TIMESTEPS
  CALL tm_lap(0)          ! (2026-12-31) step timers, TIMING (fastrun.f90)
  CALL step_random_numbers
  CALL tectonics          ! extension/compression along x (2026-12-19); also in the sphere test (no intrusions)
  CALL stress_step        ! STRESS_MODE 1: tectonic stress, Maxwell relaxation and frictional cap (2026-12-24)
  CALL tm_lap(1)
  CALL update_surface
  IF (.NOT. SPHERE) THEN   ! the sphere-cooling test has no intrusion, eruption or tectonics
  CALL tectonic_adjustment
  CALL update_surface     ! Moho row and top rock row of each column after tectonics (2026-12-18)
  CALL tm_lap(2)
  CALL intrude_dikes_sills
  CALL update_surface     ! after sills made room: Moho pushed down, ground pushed up (2026-12-18)
  CALL tm_lap(3)
  CALL eruption
  CALL update_surface     ! Moho row (and ground) after eruption moved material (2026-12-18)
  CALL tm_lap(4)
  END IF
  CALL erosion            ! EROSION_KAPPA>0: diffusion of the ground surface (2026-12-30)
  CALL update_surface
  CALL sedimentation      ! SEDIMENT_FILL>0: basins and calderas partly filled, with their load (2026-12-20)
  CALL update_surface
  CALL creep              ! CREEP_ETA>0: lower-crust flow, columns exchange cells at the base (2026-12-30)
  CALL update_surface
  CALL tm_lap(5)
  CALL update_pressure    ! pressure from the current materials (2026-12-18)
  CALL record_intrusion_flux
  CALL tm_lap(6)
  CALL prepare_heat_solve
  CALL tm_lap(7)
  CALL heat_solve_x
  CALL heat_solve_y
  CALL heat_solve_z
  CALL tm_lap(8)
  CALL set_edges          ! edge cells with SIDE_BC>0 (2026-12-18)
  CALL update_properties
  CALL tm_lap(9)
  CALL write_output
  CALL tm_lap(10)
  CALL melt_statistics
  CALL hf_output
  IF (SPHERE) CALL sphere_output(ZZ)
  CALL tm_lap(11)
  CALL thermal_output     ! THERMAL_DT / SLICE_DT > 0: compact thermal output (2026-12-31)
  CALL tm_lap(12)
  IF (MOD(ZZ,1000)==0) CALL tm_write
END DO
CALL tm_write

CALL finalize_run

END PROGRAM MM_2
