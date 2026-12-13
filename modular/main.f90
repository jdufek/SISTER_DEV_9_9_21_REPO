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
IMPLICIT NONE

!---------------------------- set-up ---------------------------------------!
CALL open_run_files
CALL read_thermo_tables
CALL read_input
CALL setup_intrusion_schedule
CALL allocate_arrays
CALL open_output_files
CALL set_material_constants
CALL init_properties
CALL init_melt_fraction
CALL init_coefficients
CALL init_diking
CALL init_validation     ! conduction test mode, only if a file VALIDATION exists

!---------------------------- time steps -----------------------------------!
DO ZZ=1,TIMESTEPS
  CALL step_random_numbers
  IF (.NOT. VALIDATION) THEN
    CALL tectonic_adjustment
    CALL intrude_dikes_sills
    CALL melt_transport
    CALL eruption
  END IF
  CALL record_intrusion_flux
  IF (VALIDATION) CALL hold_validation_properties   ! undo the property resets above and in write_output
  CALL prepare_heat_solve
  CALL heat_solve_x
  CALL heat_solve_y
  CALL heat_solve_z
  CALL update_properties
  CALL write_output
  CALL melt_statistics
  CALL hf_output
END DO

CALL finalize_run

END PROGRAM MM_2
