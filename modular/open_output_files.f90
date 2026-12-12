!----------------------------------------------------------------------------!
! open_output_files: Open the field and time-series output files
! Moved verbatim from Sisters_BIN_2.f90 lines 1224-1393 (commit 3a8d90d).
!----------------------------------------------------------------------------!
SUBROUTINE open_output_files
USE run
IMPLICIT NONE
Open(11,File='TEMP',form='unformatted')


OPEN(11100,FILE='TEMP_F',form='unformatted')
OPEN(11101,FILE='TIMESTEPS_F')

OPEN(1110022,FILE='TEMP_HF',form='unformatted')
OPEN(1110122,FILE='TIMESTEPS_HF')

OPEN(12,File='FREQ_CHECK')
Open(61,File='MAFIC_MELT',form='unformatted')
OPEN(4,File='temp_prof')
OPEN(11111,File='temp_deptha')
OPEN(11112,FILE='temp_depthb')
OPEN(11113,FILE='temp_horiza')
OPEN(49999,FILE='MELT_SIO2',form='unformatted')
OPEN(49999100,FILE='MELT_SIO2_F',form='unformatted')

OPEN(499991002,FILE='MELT_SIO2_HF',form='unformatted')

OPEN(50000,FILE='MELT_AL2O3',form='unformatted')
OPEN(50001,FILE='MELT_CAO',form='unformatted')
OPEN(50002,FILE='MELT_NA2O',form='unformatted')
OPEN(50002100,FILE='MELT_NA2O_F',form='unformatted')

OPEN(500021002,FILE='MELT_NA2O_HF',form='unformatted')

OPEN(50003,FILE='MELT_K2O',form='unformatted')
OPEN(50003100,FILE='MELT_K2O_F',form='unformatted')

OPEN(500031002,FILE='MELT_K2O_HF',form='unformatted')

OPEN(50004,FILE='MELT_H2O',form='unformatted')
OPEN(50004100,FILE='MELT_H2O_F',form='unformatted')

OPEN(500041002,FILE='MELT_H2O_HF',form='unformatted')

OPEN(50005,FILE='Zrsat',form='unformatted')
OPEN(50006,FILE='MELT_ZR',form='unformatted')
OPEN(50007,FILE='ZrsatDif',form='unformatted')
OPEN(50008,FILE='MELT_TIO2',form='unformatted')

OPEN(69999,FILE='MELT_SIO2_2D',form='unformatted')
OPEN(70000,FILE='MELT_AL2O3_2D',form='unformatted')
OPEN(70001,FILE='MELT_CAO_2D',form='unformatted')
OPEN(70002,FILE='MELT_NA2O_2D',form='unformatted')
OPEN(70003,FILE='MELT_K2O_2D',form='unformatted')
OPEN(70004,FILE='MELT_H2O_2D',form='unformatted')
OPEN(70005,FILE='MELT_TEMP_2D',form='unformatted')
OPEN(70006,FILE='MELT_FRAC_2D',form='unformatted')
!OPEN(700052,FILE='LATEST_TEMP',status="replace")


OPEN(70006100,FILE='MELT_FRAC_2D_F',form='unformatted')

OPEN(700061002,FILE='MELT_FRAC_2D_HF',form='unformatted')

OPEN(70007,FILE='DENSITY_2D',form='unformatted')

OPEN(70007100,FILE='DENSITY_2D_F',form='unformatted')

OPEN(700071002,FILE='DENSITY_2D_HF',form='unformatted')

OPEN(90007,FILE='COMP_2D',form='unformatted')
OPEN(100007,FILE='TEMP_2D',form='unformatted')


OPEN(70008,FILE='PRESSURE',form='unformatted')
OPEN(70008100,FILE='PRESSURE_F',form='unformatted')

OPEN(700081002,FILE='PRESSURE_HF',form='unformatted')

OPEN(70009,FILE='PRESSURE_2D',form='unformatted')
OPEN(70010,FILE='DENSITY',form='unformatted')
OPEN(7001050,FILE='DENSITY0',form='unformatted')
OPEN(7001051,FILE='POROSITY0',form='unformatted')
OPEN(70010100,FILE='DENSITY_F',form='unformatted')

OPEN(700101002,FILE='DENSITY_HF',form='unformatted')
OPEN(700101,FILE='MELT_DENSITY',form='unformatted')

OPEN(7001011,FILE='MELT_DENSITY_F',form='unformatted')
OPEN(70010112,FILE='MELT_DENSITY_HF',form='unformatted')

OPEN(700102,FILE='SOLID_DENSITY',form='unformatted')
OPEN(7001021,FILE='SOLID_DENSITY_F',form='unformatted')
OPEN(70010212,FILE='SOLID_DENSITY_HF',form='unformatted')


OPEN(70011,FILE='MELT_ZR_2D',form='unformatted')
OPEN(70012,FILE='ZrsatDif_2D',form='unformatted')
OPEN(70013,FILE='VOLUMECHANGE',form='unformatted')
OPEN(70014,FILE='VOLUMECHANGE_2D',form='unformatted')
OPEN(70015,FILE='PRESSURECHANGE',form='unformatted')
OPEN(70016,FILE='PRESSURECHANGE_2D',form='unformatted')
OPEN(70017,FILE='MU',form='unformatted')
OPEN(70018,FILE='MU_2D',form='unformatted')
OPEN(70019,FILE='MELT_TIO2_2D',form='unformatted')


OPEN(169999,FILE='MELT_SIO2_2Dcut')
OPEN(170000,FILE='MELT_AL2O3_2Dcut')
OPEN(170001,FILE='MELT_CAO_2Dcut')
OPEN(170002,FILE='MELT_NA2O_2Dcut')
OPEN(170003,FILE='MELT_K2O_2Dcut')
OPEN(170004,FILE='MELT_H2O_2Dcut')
OPEN(170005,FILE='MELT_TEMP_2Dcut')
OPEN(170006,FILE='MELT_FRAC_2Dcut')
OPEN(170007,FILE='DENSITY_2Dcut')
OPEN(170009,FILE='PRESSURE_2Dcut')
OPEN(170010,FILE='VOLUMECHANGE_2Dcut')
OPEN(170011,FILE='PRESSURECHANGE_2Dcut')
OPEN(170012,FILE='MU_2Dcut')
OPEN(170013,FILE='COMPRESS_2Dcut')
OPEN(170014,FILE='MELT_TIO2_2Dcut')



Open(111,File='COMPOSITION',form='unformatted')
Open(222,File='COMPOSITION_F',form='unformatted')
Open(2222,File='COMPOSITION_HF',form='unformatted')
Open(112,File='COMPOSITION_CHECK')
Open(1122,File='Location_check')
Open(1123,File='errordike_check')
Open(113,File='Composition_b')
Open(114,File='Composition_d')
Open(115,File='Composition_a')
Open(1144,File='Comp_ZZ')
!OPEN(601,File='DENSITY')
OPEN(602,File='HEAT_CAPACITY')
OPEN(603,File='CONDUCTIVITY')



Open(161,File='CRUSTAL_MELT')

Open(211,File='MM1')

Open(261,File='SS1')

Open(311,File='TotalMMMelt')
Open(312,File='TotalSSMelt')

Open(497,File='TotalSMelt')
Open(498,File='TotalMMelt')
Open(499,File='TotalSMeltStart')
Open(500,File='TotalMMeltStart')
Open(501,File='TotalM')
Open(502,File='FLUX')
Open(503,File='TempCheck')
Open(504,File='mindistance')
Open(505,File='avgdistance')
Open(506,File='areainterface')

OPEN(9999,FILE='MAXTEMP_2')
OPEN(1001,FILE='MAXTEMP_1')

OPEN(10000,FILE='TIMESTEPS')
OPEN(99999,FILE='CHECK_INTRUSION')
OPEN(20001,FILE='MAGMATIC_EXTENSION')
OPEN(20002,FILE='MAGMATIC_THICKENING')

OPEN(13,FILE='Melt_frac_check')
OPEN(781,FILE='Density_check')

OPEN(7991,FILE='S_VOLUME')
OPEN(7992,FILE='M_VOLUME')
OPEN(7993,FILE='S_FLUX_AVG')
OPEN(7994,FILE='M_FLUX_AVG')

END SUBROUTINE open_output_files
