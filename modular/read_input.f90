!----------------------------------------------------------------------------!
! read_input: Read the run parameters from INPUT
! Moved verbatim from Sisters_BIN_2.f90 lines 856-1003 (commit 3a8d90d).
!----------------------------------------------------------------------------!
SUBROUTINE read_input
USE run
IMPLICIT NONE
INTEGER::opt_ios   ! (2026-12-18) status of the optional boundary lines
CHARACTER(LEN=256)::ms_line   ! (2026-12-26) the MUSH_STEER line (values after MUSH_STEER may be left out)
INTEGER::opt_i     ! (2026-12-24) loop index for the old-rule check generator warm-up
CHARACTER(LEN=400)::opt_line   ! (2026-12-23) a whole optional line, read before parsing
OPEN(400001,FILE='HEAT_FLOW')

REWIND(1000)

READ(1000,400) DUMMY_CHAR
READ(1000,200) BASE_X
READ(1000,400) DUMMY_CHAR
READ(1000,200) BASE_Y
READ(1000,400) DUMMY_CHAR
READ(1000,200) BASE_Z
READ(1000,400) DUMMY_CHAR
READ(1000,300) WIDTH
READ(1000,400) DUMMY_CHAR
READ(1000,300) HEIGHT
READ(1000,400) DUMMY_CHAR
READ(1000,300) WIDTHZ
READ(1000,400) DUMMY_CHAR
READ(1000,200) FREQUENCY_RANGE
READ(1000,400) DUMMY_CHAR
READ(1000,300) DeltaTime
READ(1000,400) DUMMY_CHAR
READ(1000,200) TIMESTEPS
READ(1000,400) DUMMY_CHAR
READ(1000,200) FREQ_WRITEOUT
READ(1000,400) DUMMY_CHAR
READ(1000,200) random_seed1
READ(1000,400) DUMMY_CHAR
READ(1000,300) BASE_CRUST
READ(1000,400) DUMMY_CHAR
READ(1000,300) gradient
READ(1000,400) DUMMY_CHAR
READ(1000,300) SILL_THICKNESS
READ(1000,400) DUMMY_CHAR
READ(1000,300) SILL_LENGTH
READ(1000,400) DUMMY_CHAR
READ(1000,300) BASEMENT_PLUTONS
READ(1000,400) DUMMY_CHAR
READ(1000,300) SUBVOLCANIC_PLUTONS
READ(1000,400) DUMMY_CHAR
READ(1000,300) META_VOLCANICS
READ(1000,400) DUMMY_CHAR
READ(1000,300) NEO_VOLCANICS
READ(1000,400) DUMMY_CHAR
READ(1000,300) INJECT_WIDTH
READ(1000,400) DUMMY_CHAR
READ(1000,300) INJECT_WIDTHZ
READ(1000,400) DUMMY_CHAR
READ(1000,300) TECTONIC_RATE
READ(1000,400) DUMMY_CHAR
READ(1000,300) TECTONIC_REGION
READ(1000,400) DUMMY_CHAR
READ(1000,300) DIKE_WIDTH
READ(1000,400) DUMMY_CHAR
READ(1000,300) INJECT_HEIGHT
READ(1000,400) DUMMY_CHAR
READ(1000,300) SED_REGION
READ(1000,400) DUMMY_CHAR
READ(1000,300) SED_RATE
READ(1000,400) DUMMY_CHAR
READ(1000,300) CRITICAL_MELT
READ(1000,400) DUMMY_CHAR
READ(1000,300) FOCUS_FACTOR

!Flag for calculating initial mush
READ(1000,400) DUMMY_CHAR
READ(1000,200) FLAG_MUSH    !Set to 1 for mush calculation

!Intrusion distance from western wall, in km
READ(1000,400) DUMMY_CHAR
READ(1000,300) START_WIDTH

!Intrusion width
READ(1000,400) DUMMY_CHAR
READ(1000,300) INTRUSION_WIDTH

!Intrusion depth, in km
READ(1000,400) DUMMY_CHAR
READ(1000,300) START_DEPTH

!Intrusion thickness, in km
READ(1000,400) DUMMY_CHAR
READ(1000,300) INTRUSION_DEPTH

!Intrusion distance from southern wall, in km
READ(1000,400) DUMMY_CHAR
READ(1000,300) START_WIDTHZ

!Intrusion NS Width, in km
READ(1000,400) DUMMY_CHAR
READ(1000,300) INTRUSION_WIDTHZ

!Intrusion Temperature
READ(1000,400) DUMMY_CHAR
READ(1000,300) INTRUSION_TEMPERATURE

!Flag for intrusion into mush region
READ(1000,400) DUMMY_CHAR
READ(1000,200) FLAG_MUSH_INTRUSION    !Set to 1 for mush calculation

!Flag for enforced mush temperature
READ(1000,400) DUMMY_CHAR
READ(1000,200) FLAG_TEMPCONT   !Set to 1 for temp control (0 to build up mush)

!Flag for random_run
READ(1000,400) DUMMY_CHAR
READ(1000,200) FLAG_RANDOM_RUN   !Set to 1 for random_run (1 for fully random)

!Timestep after which is random (if above this value -- flag above needs to be
!set to 0
READ(1000,400) DUMMY_CHAR
READ(1000,200) FLAG_RANDOM_TIME

!Frequency to consider eruption
READ(1000,400) DUMMY_CHAR
READ(1000,200) FREQUENCY_ERUPT_CHECK

!Minimum volume to erupt
READ(1000,400) DUMMY_CHAR
READ(1000,300) MIN_ERUPT_VOLUME

!Effusive (1) or Explosive (2)?
READ(1000,400) DUMMY_CHAR
READ(1000,200) EFF_EXP

!How Freqeuent to check for extration in the lower crust?
READ(1000,400) DUMMY_CHAR
READ(1000,200) EXTRACT_FREQUENCY

!Height above Moho for eruption possibility
READ(1000,400) DUMMY_CHAR
READ(1000,300) HT_MOHO_ERUPT

!HF_START
READ(1000,400) DUMMY_CHAR
READ(1000,200) HF_START

!HF_END
READ(1000,400) DUMMY_CHAR
READ(1000,200) HF_END

!HF_END
READ(1000,400) DUMMY_CHAR
READ(1000,200) HF_FREQUENCY

! (2026-12-18) Optional boundary settings, each a label line then a value (see run_mod.f90).
! Older INPUT files end above. (2026-12-19) Defaults for future runs: BOTTOM_BC 1 (starting temperature),
! RADIOGENIC 1 and GEOTHERM 1 (steady starting geotherm kept by the solver); were 0, 0, 0 (the original code).
! SIDE_BC default 1 (sides held at the starting temperature) since 2026-12-19, was 0.
READ(1000,400,IOSTAT=opt_ios) DUMMY_CHAR
IF (opt_ios==0) READ(1000,*,IOSTAT=opt_ios) BOTTOM_BC
IF (opt_ios/=0) BOTTOM_BC=1
IF (opt_ios==0) READ(1000,400,IOSTAT=opt_ios) DUMMY_CHAR
IF (opt_ios==0) READ(1000,*,IOSTAT=opt_ios) BOTTOM_FLUX
IF (opt_ios/=0) BOTTOM_FLUX=0.0
IF (opt_ios==0) READ(1000,400,IOSTAT=opt_ios) DUMMY_CHAR
IF (opt_ios==0) READ(1000,*,IOSTAT=opt_ios) SIDE_BC
IF (opt_ios/=0) SIDE_BC=1
IF (opt_ios==0) READ(1000,400,IOSTAT=opt_ios) DUMMY_CHAR
IF (opt_ios==0) READ(1000,*,IOSTAT=opt_ios) RADIOGENIC
IF (opt_ios/=0) RADIOGENIC=1
IF (opt_ios==0) READ(1000,400,IOSTAT=opt_ios) DUMMY_CHAR
IF (opt_ios==0) READ(1000,*,IOSTAT=opt_ios) GEOTHERM
IF (opt_ios/=0) GEOTHERM=1
IF (opt_ios==0) READ(1000,400,IOSTAT=opt_ios) DUMMY_CHAR
IF (opt_ios==0) READ(1000,*,IOSTAT=opt_ios) AIR_THICKNESS
IF (opt_ios/=0) AIR_THICKNESS=0.0
IF (opt_ios==0) READ(1000,400,IOSTAT=opt_ios) DUMMY_CHAR
IF (opt_ios==0) READ(1000,*,IOSTAT=opt_ios) AIR_TEMP
IF (opt_ios/=0) AIR_TEMP=0.0
! (2026-12-18) topography: a TOPO file name (or none) and LAYER_REFERENCE (surface.f90)
IF (opt_ios==0) READ(1000,400,IOSTAT=opt_ios) DUMMY_CHAR
IF (opt_ios==0) READ(1000,'(A)',IOSTAT=opt_ios) TOPO_FILE
IF (opt_ios/=0) TOPO_FILE='none'
TOPO_FILE=ADJUSTL(TOPO_FILE)
USE_TOPO=(LEN_TRIM(TOPO_FILE)>0 .AND. TRIM(TOPO_FILE)/='none' .AND. TRIM(TOPO_FILE)/='NONE')
IF (opt_ios==0) READ(1000,400,IOSTAT=opt_ios) DUMMY_CHAR
IF (opt_ios==0) READ(1000,*,IOSTAT=opt_ios) LAYER_REFERENCE
IF (opt_ios/=0) LAYER_REFERENCE=0
! (2026-12-18) PRESSURE_MODE: 1 density-integrated lithostatic pressure (default), 0 the earlier 2700*g*depth
IF (opt_ios==0) READ(1000,400,IOSTAT=opt_ios) DUMMY_CHAR
IF (opt_ios==0) READ(1000,*,IOSTAT=opt_ios) PRESSURE_MODE
IF (opt_ios/=0) PRESSURE_MODE=1
! (2026-12-18, step 5) SILL_ROOM: weights up, down, side for the room a sill makes (default 0 1 0, push down)
IF (opt_ios==0) READ(1000,400,IOSTAT=opt_ios) DUMMY_CHAR
!(2026-12-30) optional 4th value: the share of the side rows pushed along z (ROOM_SIDE_Z); the line is read whole first
!IF (opt_ios==0) READ(1000,*,IOSTAT=opt_ios) ROOM_UP,ROOM_DOWN,ROOM_SIDE
IF (opt_ios==0) READ(1000,'(A)',IOSTAT=opt_ios) opt_line
IF (opt_ios==0) THEN
 READ(opt_line,*,IOSTAT=opt_ios) ROOM_UP,ROOM_DOWN,ROOM_SIDE,ROOM_SIDE_Z
 IF (opt_ios/=0) THEN
  ROOM_SIDE_Z=-1.0
  READ(opt_line,*,IOSTAT=opt_ios) ROOM_UP,ROOM_DOWN,ROOM_SIDE
 END IF
END IF
IF (opt_ios/=0) THEN
 ROOM_UP=0.0
 ROOM_DOWN=1.0
 ROOM_SIDE=0.0
 ROOM_SIDE_Z=-1.0
END IF
IF (ROOM_SIDE_Z>1.0) THEN
 WRITE(*,*) 'read_input: SILL_ROOM side share along z must be 0-1 (negative or left out: the default); INPUT has',ROOM_SIDE_Z
 STOP 1
END IF
! (2026-12-18, step 6) ERUPT_ROOM: weights floor up, roof down, sides in for eruptions (default 0 1 0, roof down)
IF (opt_ios==0) READ(1000,400,IOSTAT=opt_ios) DUMMY_CHAR
IF (opt_ios==0) READ(1000,*,IOSTAT=opt_ios) EROOM_FLOOR,EROOM_ROOF,EROOM_SIDE
IF (opt_ios/=0) THEN
 EROOM_FLOOR=0.0
 EROOM_ROOF=1.0
 EROOM_SIDE=0.0
END IF
! (2026-12-19) MELT_LINEAR: linearization of the melt fraction-temperature relationship (0, default: off, the
! MELTS table curves at the pressure of each cell; 1: the earlier straight lines)
IF (opt_ios==0) READ(1000,400,IOSTAT=opt_ios) DUMMY_CHAR
IF (opt_ios==0) READ(1000,*,IOSTAT=opt_ios) MELT_LINEAR
IF (opt_ios/=0) MELT_LINEAR=0
! SOLIDUS_MIN, SOLIDUS_DT_MAX (C): limits on the solidus below the lowest table point (default 650 50; 50 since 2026-12-19, was 100)
IF (opt_ios==0) READ(1000,400,IOSTAT=opt_ios) DUMMY_CHAR
IF (opt_ios==0) READ(1000,*,IOSTAT=opt_ios) SOLIDUS_MIN,SOLIDUS_DT_MAX
IF (opt_ios/=0) THEN
 SOLIDUS_MIN=650.0
 SOLIDUS_DT_MAX=50.0
END IF
! TABLE_P1 (kbar): pressure of table column 1 for materials 1,2,3,4,5,6,11 (default 1 1 1 1 1 1 1; 2026-12-19: was
! 6 for material 1, from the THERMO driver now at 6-15 kbar; the model's tables, PRESSURE_TABLE_1, are 1-10 kbar)
IF (opt_ios==0) READ(1000,400,IOSTAT=opt_ios) DUMMY_CHAR
IF (opt_ios==0) READ(1000,*,IOSTAT=opt_ios) TABLE_P1
IF (opt_ios/=0) TABLE_P1=(/1.0,1.0,1.0,1.0,1.0,1.0,1.0/)
! (2026-12-19) CONDUCTIVITY (W/m/K): K_ROCK; 0 (default) composition and temperature dependent from the MELTS
! mineral modes (conductivity.f90), >0 that one value for every solid
IF (opt_ios==0) READ(1000,400,IOSTAT=opt_ios) DUMMY_CHAR
IF (opt_ios==0) READ(1000,*,IOSTAT=opt_ios) K_ROCK
IF (opt_ios/=0) K_ROCK=0.0
! (2026-12-19) MELT_CONDUCTIVITY (W/m/K): K_MELT, the conductivity of melt of every material (default 1.5)
IF (opt_ios==0) READ(1000,400,IOSTAT=opt_ios) DUMMY_CHAR
IF (opt_ios==0) READ(1000,*,IOSTAT=opt_ios) K_MELT
IF (opt_ios/=0) K_MELT=1.5
! (2026-12-19) SPINUP_YEARS, SPINUP_DT (years): optional conduction before step 1 (default 0 0, none)
IF (opt_ios==0) READ(1000,400,IOSTAT=opt_ios) DUMMY_CHAR
IF (opt_ios==0) READ(1000,*,IOSTAT=opt_ios) SPINUP_YEARS
IF (opt_ios/=0) SPINUP_YEARS=0.0
IF (opt_ios==0) READ(1000,400,IOSTAT=opt_ios) DUMMY_CHAR
IF (opt_ios==0) READ(1000,*,IOSTAT=opt_ios) SPINUP_DT
IF (opt_ios/=0) SPINUP_DT=0.0
! (2026-12-19) MANTLE_HEAT_FLOW (W/m2): heat flow up through the base that anchors the starting geotherm (default 0.030)
IF (opt_ios==0) READ(1000,400,IOSTAT=opt_ios) DUMMY_CHAR
IF (opt_ios==0) READ(1000,*,IOSTAT=opt_ios) MANTLE_HEAT_FLOW
IF (opt_ios/=0) MANTLE_HEAT_FLOW=0.030
IF (MANTLE_HEAT_FLOW<0.0) THEN
 WRITE(*,*) 'read_input: MANTLE_HEAT_FLOW must not be negative:',MANTLE_HEAT_FLOW
 STOP
END IF
! (2026-12-19) MELTS_THERMO: 1 (default) heat capacity and latent heat from the MELTS tables, 0 the constants
IF (opt_ios==0) READ(1000,400,IOSTAT=opt_ios) DUMMY_CHAR
IF (opt_ios==0) READ(1000,*,IOSTAT=opt_ios) MELTS_THERMO
IF (opt_ios/=0) MELTS_THERMO=1
IF (MELTS_THERMO/=0 .AND. MELTS_THERMO/=1) THEN
 WRITE(*,*) 'read_input: MELTS_THERMO must be 0 or 1:',MELTS_THERMO
 STOP
END IF
! (2026-12-19) MELTS_DENSITY: 1 (default) density from the MELTS tables, 0 the constants
IF (opt_ios==0) READ(1000,400,IOSTAT=opt_ios) DUMMY_CHAR
IF (opt_ios==0) READ(1000,*,IOSTAT=opt_ios) MELTS_DENSITY
IF (opt_ios/=0) MELTS_DENSITY=1
IF (MELTS_DENSITY/=0 .AND. MELTS_DENSITY/=1) THEN
 WRITE(*,*) 'read_input: MELTS_DENSITY must be 0 or 1:',MELTS_DENSITY
 STOP
END IF
! (2026-12-19) TECTONIC_RATES (m/yr: upper crust, lower crust, mantle; + extension) and UPPER_CRUST_DEPTH (m)
IF (opt_ios==0) READ(1000,400,IOSTAT=opt_ios) DUMMY_CHAR
IF (opt_ios==0) READ(1000,*,IOSTAT=opt_ios) TECTONIC_RATES
IF (opt_ios/=0) TECTONIC_RATES=0.0
IF (opt_ios==0) READ(1000,400,IOSTAT=opt_ios) DUMMY_CHAR
IF (opt_ios==0) READ(1000,*,IOSTAT=opt_ios) UPPER_CRUST_DEPTH
IF (opt_ios/=0) UPPER_CRUST_DEPTH=15000.0
! (2026-12-19) TECTONIC_WIDTHS (m: Gaussian width of the thinning zone of the upper crust, lower crust, mantle; 0 uniform)
IF (opt_ios==0) READ(1000,400,IOSTAT=opt_ios) DUMMY_CHAR
IF (opt_ios==0) READ(1000,*,IOSTAT=opt_ios) TECTONIC_WIDTHS
IF (opt_ios/=0) TECTONIC_WIDTHS=0.0
! (2026-12-20) ELASTIC_THICKNESS (m: elastic thickness of the lithosphere for flexure; 0 local Airy isostasy)
IF (opt_ios==0) READ(1000,400,IOSTAT=opt_ios) DUMMY_CHAR
IF (opt_ios==0) READ(1000,*,IOSTAT=opt_ios) ELASTIC_THICKNESS
IF (opt_ios/=0) ELASTIC_THICKNESS=0.0
! (2026-12-20) FEEDER_DIKE (0 off, 1 on), FEEDER_WIDTH (m, largest x thickness of the feeder dike) and FEEDER_ZFRAC
! (its z length as a fraction of the sill's z length), one line
IF (opt_ios==0) READ(1000,400,IOSTAT=opt_ios) DUMMY_CHAR
IF (opt_ios==0) READ(1000,*,IOSTAT=opt_ios) FEEDER_DIKE,FEEDER_WIDTH,FEEDER_ZFRAC
IF (opt_ios/=0) THEN
 FEEDER_DIKE=0
 FEEDER_WIDTH=100.0
 FEEDER_ZFRAC=0.25
END IF
! (2026-12-20) SEDIMENT_FILL (fraction of the depression below the starting ground filled, 0 off) and SEDIMENT_RATE
! (m/yr, the fastest deposition), one line
IF (opt_ios==0) READ(1000,400,IOSTAT=opt_ios) DUMMY_CHAR
IF (opt_ios==0) READ(1000,*,IOSTAT=opt_ios) SEDIMENT_FILL,SEDIMENT_RATE
IF (opt_ios/=0) THEN
 SEDIMENT_FILL=0.0
 SEDIMENT_RATE=1.0D-3
END IF
! (2026-12-20) COLLAPSE_MODE: 1 coherent roof block (default), 0 per column (the earlier rule)
IF (opt_ios==0) READ(1000,400,IOSTAT=opt_ios) DUMMY_CHAR
IF (opt_ios==0) READ(1000,*,IOSTAT=opt_ios) COLLAPSE_MODE
IF (opt_ios/=0) COLLAPSE_MODE=1
IF (COLLAPSE_MODE/=0 .AND. COLLAPSE_MODE/=1) THEN
 WRITE(*,*) 'read_input: COLLAPSE_MODE must be 0 or 1:',COLLAPSE_MODE
 STOP
END IF
! (2026-12-20) SEDIMENT_TE_MIN (m): plate carrying the sediment load when ELASTIC_THICKNESS is 0 (0: local Airy)
IF (opt_ios==0) READ(1000,400,IOSTAT=opt_ios) DUMMY_CHAR
IF (opt_ios==0) READ(1000,*,IOSTAT=opt_ios) SEDIMENT_TE_MIN
IF (opt_ios/=0) SEDIMENT_TE_MIN=1000.0
! (2026-12-21) CHAMBER_MODE (0 or 1) and its settings (chamber.f90); missing lines keep the defaults in run_mod.f90.
!   CHAMBER_MODE
!   DP_CRIT(MPa) W0(wt%) BETA_MELT(1/Pa) SHEAR(Pa) VISC_A(Pa s) VISC_E(J/mol) SHELL(cells)
!   MU K RHO_ROOF RHO_CONDUIT(kg/m3) DIKE_W DIKE_L(m) VOUT(m3)
!   C0(wt%) SOLUBILITY (0 Liu et al. 2005 water only, 1 MagmaSat table VOLATILE_TABLE_2)   [line added 2026-12-21]
!   RECHARGE_FRAC (0-1: share of a sill's volume that pressurizes the body it joins)        [line added 2026-12-22]
!   RELAX(0 whole wall, 1 Maxwell shell) T_VE(C) NU [TM_VE(yr) R21_MAX]                   [line added 2026-12-22]
!     (2026-12-23) T_VE <= 0: edge where eta(T)/G = TM_VE (0: the step); the last two may be left out
!   CHECK_DT(yr) CHECK_MODE(0 every step, 1 every CHECK_DT, 2 random) VMIN(m3)             [line added 2026-12-22]
IF (opt_ios==0) READ(1000,400,IOSTAT=opt_ios) DUMMY_CHAR
IF (opt_ios==0) READ(1000,*,IOSTAT=opt_ios) CHAMBER_MODE
IF (opt_ios/=0) CHAMBER_MODE=0
IF (opt_ios==0) READ(1000,400,IOSTAT=opt_ios) DUMMY_CHAR
IF (opt_ios==0) THEN
 READ(1000,*,IOSTAT=opt_ios) CH_DP_CRIT,CH_W0,CH_BETA_MELT,CH_SHEAR,CH_VISC_A,CH_VISC_E,CH_SHELL
 IF (opt_ios==0) THEN
  CH_DP_CRIT=CH_DP_CRIT*1.0D6
  CH_W0=CH_W0/100.0
 ELSE
  CH_DP_CRIT=20.0D6; CH_W0=0.04; CH_BETA_MELT=1.0D-10; CH_SHEAR=1.0D10; CH_VISC_A=4.25D7; CH_VISC_E=141.0D3; CH_SHELL=2
 END IF
END IF
IF (opt_ios==0) READ(1000,400,IOSTAT=opt_ios) DUMMY_CHAR
IF (opt_ios==0) THEN
 READ(1000,*,IOSTAT=opt_ios) CH_MU,CH_KSHAPE,CH_RHO_ROOF,CH_RHO_COND,CH_DIKE_W,CH_DIKE_L,CH_VOUT
 IF (opt_ios/=0) THEN
  CH_MU=0.6; CH_KSHAPE=1.0; CH_RHO_ROOF=2600.0; CH_RHO_COND=1000.0; CH_DIKE_W=1.0; CH_DIKE_L=1500.0; CH_VOUT=1.0D7
 END IF
END IF
IF (opt_ios==0) READ(1000,400,IOSTAT=opt_ios) DUMMY_CHAR
IF (opt_ios==0) THEN
 READ(1000,*,IOSTAT=opt_ios) CH_C0,CH_SOLUB
 IF (opt_ios==0) THEN
  CH_C0=CH_C0/100.0
 ELSE
  CH_C0=0.001; CH_SOLUB=1
 END IF
END IF
IF (opt_ios==0) READ(1000,400,IOSTAT=opt_ios) DUMMY_CHAR
IF (opt_ios==0) READ(1000,*,IOSTAT=opt_ios) CH_RFRAC
IF (opt_ios/=0) CH_RFRAC=1.0
IF (opt_ios==0) READ(1000,400,IOSTAT=opt_ios) DUMMY_CHAR
IF (opt_ios==0) READ(1000,'(A)',IOSTAT=opt_ios) opt_line
IF (opt_ios==0) THEN
 READ(opt_line,*,IOSTAT=opt_ios) CH_RELAX,CH_TVE,CH_NU,CH_TMVE,CH_R21MAX     ! (2026-12-23) 5 values, or the first 3
 IF (opt_ios/=0) THEN
  CH_TMVE=0.0; CH_R21MAX=0.0
  READ(opt_line,*,IOSTAT=opt_ios) CH_RELAX,CH_TVE,CH_NU
 END IF
END IF
IF (opt_ios/=0) THEN
 CH_RELAX=1; CH_TVE=0.0; CH_NU=0.25; CH_TMVE=0.0; CH_R21MAX=0.0
END IF
IF (opt_ios==0) READ(1000,400,IOSTAT=opt_ios) DUMMY_CHAR
IF (opt_ios==0) READ(1000,*,IOSTAT=opt_ios) CH_CHECK_DT,CH_CHECK_MODE,CH_VMIN
IF (opt_ios/=0) THEN
 CH_CHECK_DT=0.0; CH_CHECK_MODE=0; CH_VMIN=0.0
END IF
!(2026-12-24) old-rule check timing: ERUPT_CHECK_MODE (0 fixed, 1 random) and seed (1 to 2147483646), optional
IF (opt_ios==0) READ(1000,400,IOSTAT=opt_ios) DUMMY_CHAR
IF (opt_ios==0) READ(1000,*,IOSTAT=opt_ios) ERUPT_CHECK_MODE,ERUPT_RSTATE
IF (opt_ios/=0) THEN
 ERUPT_CHECK_MODE=0; ERUPT_RSTATE=20261224_8
END IF
IF ((ERUPT_CHECK_MODE/=0 .AND. ERUPT_CHECK_MODE/=1) .OR. ERUPT_RSTATE<1_8 .OR. ERUPT_RSTATE>2147483646_8 &
    .OR. FREQUENCY_ERUPT_CHECK<1) THEN
 WRITE(*,*) 'read_input: ERUPT_CHECK_MODE must be 0 or 1, its seed in 1..2147483646, the check frequency >= 1:', &
    ERUPT_CHECK_MODE,ERUPT_RSTATE,FREQUENCY_ERUPT_CHECK
 STOP
END IF
!(2026-12-24) crustal stress, stage 1 (DESIGN_stress.md), optional:
!   STRESS_MODE (0 off, 1 analytic)
!   TENSILE_STRENGTH(MPa) FRICTION POISSON
!   TRIGGER_MODE DIKE_PATH SILL_DEPTH_MODE          (TRIGGER_MODE 1: wall failure; DIKE_PATH, SILL_DEPTH_MODE 2026-12-25)
!   SOURCE_DP(MPa) SILL_ROTATION(deg) LOADS         (SOURCE_DP, SILL_ROTATION for dike paths; LOADS later)
IF (opt_ios==0) READ(1000,400,IOSTAT=opt_ios) DUMMY_CHAR
IF (opt_ios==0) READ(1000,*,IOSTAT=opt_ios) STRESS_MODE
IF (opt_ios/=0) STRESS_MODE=0
IF (opt_ios==0) READ(1000,400,IOSTAT=opt_ios) DUMMY_CHAR
IF (opt_ios==0) THEN
 READ(1000,*,IOSTAT=opt_ios) ST_TS,ST_MUF,ST_NU
 IF (opt_ios==0) THEN
  ST_TS=ST_TS*1.0D6
 ELSE
  ST_TS=10.0D6; ST_MUF=0.6; ST_NU=0.25
 END IF
END IF
IF (opt_ios==0) READ(1000,400,IOSTAT=opt_ios) DUMMY_CHAR
IF (opt_ios==0) READ(1000,*,IOSTAT=opt_ios) TRIGGER_MODE,DIKE_PATH,SILL_DEPTH_MODE
IF (opt_ios/=0) THEN
 TRIGGER_MODE=0; DIKE_PATH=0; SILL_DEPTH_MODE=0
END IF
IF (opt_ios==0) READ(1000,400,IOSTAT=opt_ios) DUMMY_CHAR
IF (opt_ios==0) THEN
 READ(1000,*,IOSTAT=opt_ios) ST_SOURCE_DP,ST_SILL_ROT,ST_LOADS
 IF (opt_ios==0) THEN
  ST_SOURCE_DP=ST_SOURCE_DP*1.0D6
 ELSE
  ST_SOURCE_DP=0.0; ST_SILL_ROT=20.0; ST_LOADS=0
 END IF
END IF
!(2026-12-25) RECHARGE_CAP (0 the whole sill pressurizes; 1, default, at most to the failure overpressure), optional
IF (opt_ios==0) READ(1000,400,IOSTAT=opt_ios) DUMMY_CHAR
IF (opt_ios==0) READ(1000,*,IOSTAT=opt_ios) CH_RCAP
IF (opt_ios/=0) CH_RCAP=1
IF (CH_RCAP/=0 .AND. CH_RCAP/=1) THEN
 WRITE(*,*) 'read_input: RECHARGE_CAP must be 0 or 1:',CH_RCAP
 STOP
END IF
!(2026-12-25) CAPTURE_MELT (melt fraction above which a rising dike stops and places its sill; < 0: CRITICAL_MELT,
!the default), optional; CAPTURE_INFO records the value used, CAPTURE_EVENTS each capture
IF (opt_ios==0) READ(1000,400,IOSTAT=opt_ios) DUMMY_CHAR
IF (opt_ios==0) READ(1000,*,IOSTAT=opt_ios) CAPTURE_MELT
IF (opt_ios/=0) CAPTURE_MELT=-1.0D0
IF (CAPTURE_MELT>=1.0D0) THEN
 WRITE(*,*) 'read_input: CAPTURE_MELT must be below 1 (< 0: CRITICAL_MELT):',CAPTURE_MELT
 STOP
END IF
CAPTURE_F=CRITICAL_MELT
IF (CAPTURE_MELT>=0.0D0) CAPTURE_F=CAPTURE_MELT
OPEN(987718,FILE='CAPTURE_INFO')
WRITE(987718,'(A,2F10.4)') 'CAPTURE_MELT (input) and melt fraction a dike stops at',CAPTURE_MELT,CAPTURE_F
CLOSE(987718)
OPEN(987719,FILE='CAPTURE_EVENTS')
WRITE(987719,'(A)') '# dikes from the Moho stopped by melt: step i j k melt_fraction(rock) melt_fraction(sill material) '// &
   'sill_top_row path(0 straight, 1 stress)'
!(2026-12-26) MUSH_STEER STEER_MELT STEER_R(m) STEER_P, optional (default 0: off; see run_mod.f90); STEER_EVENTS
!records each steered dike. Values may be left out from the right: they keep their defaults (STEER_MELT 0.1,
!STEER_R 2000 m, STEER_P 1), e.g. a line '1' turns steering on with the defaults (the ' /' ends the list read).
IF (opt_ios==0) READ(1000,400,IOSTAT=opt_ios) DUMMY_CHAR
IF (opt_ios==0) READ(1000,'(A)',IOSTAT=opt_ios) ms_line
IF (opt_ios==0) THEN
 ms_line=TRIM(ms_line)//' /'
 READ(ms_line,*,IOSTAT=opt_ios) MUSH_STEER,MS_F,MS_R,MS_P
END IF
IF (opt_ios/=0) THEN
 MUSH_STEER=0; MS_F=0.1D0; MS_R=2000.0D0; MS_P=1.0D0   ! reach 2 km by default (2026-12-26)
END IF
IF ((MUSH_STEER/=0 .AND. MUSH_STEER/=1) .OR. MS_F<0.0D0 .OR. MS_F>=1.0D0 .OR. MS_P<=0.0D0 .OR. MS_P>1.0D0) THEN
 WRITE(*,*) 'read_input: MUSH_STEER must be 0 or 1, 0 <= STEER_MELT < 1, 0 < STEER_P <= 1:',MUSH_STEER,MS_F,MS_P
 STOP
END IF
IF (MUSH_STEER==1) THEN
 OPEN(987720,FILE='STEER_EVENTS')
 WRITE(987720,'(A,F8.4,A,F10.1,A,F8.4)') '# mush steering: STEER_MELT',MS_F,'  STEER_R(m; <=0 half the longer sill length)', &
    MS_R,'  STEER_P',MS_P
 WRITE(987720,'(A)') '# step i0 j0 k0 (dike start) i k j (drawn sill top) i j k (mush cell joined) melt_fraction(rock) '// &
    'melt_fraction(sill material) sill_top_row offset_from_dike_km offset_from_start_km reach_km'
END IF
!(2026-12-26) MELT_SNAP (steps between melt snapshots; 0 off, the default), optional; output only
IF (opt_ios==0) READ(1000,400,IOSTAT=opt_ios) DUMMY_CHAR
IF (opt_ios==0) READ(1000,*,IOSTAT=opt_ios) MELT_SNAP
IF (opt_ios/=0) MELT_SNAP=0
IF (MELT_SNAP<0) THEN
 WRITE(*,*) 'read_input: MELT_SNAP must be >= 0:',MELT_SNAP
 STOP
END IF
!(2026-12-26) SHELL_STRESS (1 corrected shell stress and wall tension, the default; 0 the original stage 1), optional
IF (opt_ios==0) READ(1000,400,IOSTAT=opt_ios) DUMMY_CHAR
IF (opt_ios==0) READ(1000,*,IOSTAT=opt_ios) ST_SHELL
IF (opt_ios/=0) ST_SHELL=1
IF (ST_SHELL/=0 .AND. ST_SHELL/=1) THEN
 WRITE(*,*) 'read_input: SHELL_STRESS must be 0 or 1:',ST_SHELL
 STOP
END IF
!(2026-12-27) WRITEOUT_SET (0 lean write-out: TEMP, COMPOSITION, MELT_FRACTION, DENSITY and the model fields; the
!default. 1 full: also the composition, zircon, partial-melt and 2-D fields), optional
IF (opt_ios==0) READ(1000,400,IOSTAT=opt_ios) DUMMY_CHAR
IF (opt_ios==0) READ(1000,*,IOSTAT=opt_ios) WO_SET
IF (opt_ios/=0) WO_SET=0
IF (WO_SET/=0 .AND. WO_SET/=1) THEN
 WRITE(*,*) 'read_input: WRITEOUT_SET must be 0 or 1:',WO_SET
 STOP
END IF
!(2026-12-28) CAPTURE_DEPTH (m): capture by melt and mush steering only down to this depth below the local ground
!(deeper melt is crossed); <= 0 everywhere (default), optional. In the 100 kyr scenario tests dikes stopped at the
!first warm crust (melt > CAPTURE_MELT) below the sill pile, so the intrusions migrated from 5 to 30 km.
IF (opt_ios==0) READ(1000,400,IOSTAT=opt_ios) DUMMY_CHAR
IF (opt_ios==0) READ(1000,*,IOSTAT=opt_ios) CAP_DMAX
IF (opt_ios/=0) CAP_DMAX=0.0D0
OPEN(987718,FILE='CAPTURE_INFO',POSITION='APPEND')
WRITE(987718,'(A,F10.1)') 'CAPTURE_DEPTH (m; <= 0 everywhere): capture and steering only down to',CAP_DMAX
CLOSE(987718)
!(2026-12-28) CALDERA_OUTLINE: roof outline for the caldera test (0 cell faces, as before; 1 circle of the footprint
!area; 2 convex hull, default), optional. In the 100 kyr v5 runs the cell-face perimeter made P_u 6-7x dP_max.
IF (opt_ios==0) READ(1000,400,IOSTAT=opt_ios) DUMMY_CHAR
IF (opt_ios==0) READ(1000,*,IOSTAT=opt_ios) CH_OUTLINE
IF (opt_ios/=0) CH_OUTLINE=2
IF (CH_OUTLINE<0 .OR. CH_OUTLINE>2) THEN
 WRITE(*,*) 'read_input: CALDERA_OUTLINE must be 0, 1 or 2:',CH_OUTLINE
 STOP
END IF
!(2026-12-29) ERUPT_RULE TRIG_DT(yr) TRIG_SEED, optional (run_mod CH_ERULE): 1 overpressure rules (default), 0 no
!eruption (failures arrest), 2 external Poisson trigger with mean recurrence TRIG_DT taking the largest body's
!eruptible melt (failures arrest). A missing line keeps 1.
IF (opt_ios==0) READ(1000,400,IOSTAT=opt_ios) DUMMY_CHAR
IF (opt_ios==0) READ(1000,*,IOSTAT=opt_ios) CH_ERULE,CH_TRIG_DT,CH_TSTATE
IF (opt_ios/=0) THEN
 CH_ERULE=1; CH_TRIG_DT=0.0D0; CH_TSTATE=20261229_8
END IF
IF (CH_ERULE<0 .OR. CH_ERULE>2 .OR. (CH_ERULE==2 .AND. CH_TRIG_DT<=0.0D0) .OR. CH_TSTATE<=0 &
    .OR. (CH_ERULE/=1 .AND. CHAMBER_MODE/=1)) THEN
 WRITE(*,*) 'read_input: ERUPT_RULE must be 0, 1 or 2 (0 and 2 need CHAMBER_MODE 1; 2 needs TRIG_DT > 0 yr), '// &
    'TRIG_SEED > 0:',CH_ERULE,CH_TRIG_DT,CH_TSTATE
 STOP
END IF
CH_TSTATE=MOD(CH_TSTATE,2147483646_8)+1   ! Park-Miller state in 1..2^31-2
!(2026-12-30) EROSION_KAPPA (m2/yr), optional (erosion.f90): diffusion of the ground surface; 0 or a missing line: off
IF (opt_ios==0) READ(1000,400,IOSTAT=opt_ios) DUMMY_CHAR
IF (opt_ios==0) READ(1000,*,IOSTAT=opt_ios) EROS_KAPPA
IF (opt_ios/=0) EROS_KAPPA=0.0
IF (EROS_KAPPA<0.0) THEN
 WRITE(*,*) 'read_input: EROSION_KAPPA must not be negative:',EROS_KAPPA
 STOP
END IF
!(2026-12-30) CREEP line, optional (creep.f90): CREEP_ETA (Pa s; 0 or a missing line: off) [CREEP_TMIN (C)
! [CREEP_TOP (m)]]; values left out keep the defaults 600 C and 15000 m
IF (opt_ios==0) READ(1000,400,IOSTAT=opt_ios) DUMMY_CHAR
IF (opt_ios==0) READ(1000,'(A)',IOSTAT=opt_ios) opt_line
IF (opt_ios==0) THEN
 READ(opt_line,*,IOSTAT=opt_ios) CREEP_ETA,CREEP_TMIN,CREEP_TOP
 IF (opt_ios/=0) THEN
  CREEP_TMIN=600.0; CREEP_TOP=15000.0
  READ(opt_line,*,IOSTAT=opt_ios) CREEP_ETA,CREEP_TMIN
  IF (opt_ios/=0) THEN
   CREEP_TMIN=600.0
   READ(opt_line,*,IOSTAT=opt_ios) CREEP_ETA
  END IF
 END IF
END IF
IF (opt_ios/=0) CREEP_ETA=0.0
IF (CREEP_ETA<0.0 .OR. CREEP_TOP<0.0) THEN
 WRITE(*,*) 'read_input: CREEP viscosity and top depth must not be negative:',CREEP_ETA,CREEP_TOP
 STOP
END IF
!(2026-12-31) OUTPUT_TIER THERMAL_DT SLICE_DT RING, optional (fastrun.f90); values left out keep 0, 250 yr, 2500 yr,
!5000 m
IF (opt_ios==0) READ(1000,400,IOSTAT=opt_ios) DUMMY_CHAR
IF (opt_ios==0) READ(1000,'(A)',IOSTAT=opt_ios) opt_line
IF (opt_ios==0) THEN
 READ(opt_line,*,IOSTAT=opt_ios) OUT_TIER,TH_DT,TH_SDT,TH_RING
 IF (opt_ios/=0) THEN
  TH_RING=5000.0
  READ(opt_line,*,IOSTAT=opt_ios) OUT_TIER,TH_DT,TH_SDT
 END IF
 IF (opt_ios/=0) THEN
  TH_DT=250.0; TH_SDT=2500.0
  READ(opt_line,*,IOSTAT=opt_ios) OUT_TIER,TH_DT
  IF (opt_ios/=0) THEN
   TH_DT=250.0
   READ(opt_line,*,IOSTAT=opt_ios) OUT_TIER
  END IF
 END IF
END IF
IF (opt_ios/=0) THEN
 OUT_TIER=0; TH_DT=0.0; TH_SDT=0.0   ! no line: output as before, no thermal output
END IF
IF (OUT_TIER<0 .OR. OUT_TIER>2 .OR. TH_DT<0.0 .OR. TH_SDT<0.0 .OR. TH_RING<0.0) THEN
 WRITE(*,*) 'read_input: OUTPUT_TIER must be 0, 1 or 2, THERMAL_DT, SLICE_DT and RING >= 0:',OUT_TIER,TH_DT,TH_SDT,TH_RING
 STOP
END IF
!(2026-12-31) SUPPLY_FLUX (km3/kyr), optional (fastrun.f90, intrude_dikes_sills.f90); 0 or missing: FREQUENCY
IF (opt_ios==0) READ(1000,400,IOSTAT=opt_ios) DUMMY_CHAR
IF (opt_ios==0) READ(1000,*,IOSTAT=opt_ios) SUPPLY_FLUX
IF (opt_ios/=0) SUPPLY_FLUX=0.0
IF (SUPPLY_FLUX<0.0) THEN
 WRITE(*,*) 'read_input: SUPPLY_FLUX must not be negative:',SUPPLY_FLUX
 STOP
END IF
IF (MELT_SNAP>0) THEN
 OPEN(987721,FILE='MELT_SNAPS')
 WRITE(987721,'(A,I6,A)') '# every',MELT_SNAP,' steps: a line "step time_yr n", then n cells with melt fraction > 0.005: '// &
    'i j k melt_fraction material (as TOTAL_MELT of write_output)'
 OPEN(987722,FILE='DIKE_CELLS')
 WRITE(987722,'(A)') '# each Moho dike: step row i k of every row it fills (the sill is in INTRUSION_LOCATION)'
END IF
IF ((STRESS_MODE/=0 .AND. STRESS_MODE/=1) .OR. ST_TS<0.0 .OR. ST_MUF<0.0 .OR. ST_NU<=-1.0 .OR. ST_NU>=0.5) THEN
 WRITE(*,*) 'read_input: STRESS_MODE must be 0 or 1, TENSILE_STRENGTH and FRICTION >= 0, -1 < POISSON < 0.5:', &
    STRESS_MODE,ST_TS/1.0D6,ST_MUF,ST_NU
 STOP
END IF
IF (ST_LOADS/=0) THEN
 WRITE(*,*) 'read_input: LOADS is not available yet (stress step S3)'
 STOP
END IF
!(2026-12-25, S3) dike paths: DIKE_PATH 0 (straight dike line) or 1 (follows the stress; needs STRESS_MODE 1);
!SILL_DEPTH_MODE 0 (drawn depth) or 1 (from the path; needs DIKE_PATH 1); SILL_ROTATION between 0 and 90 degrees
IF ((DIKE_PATH/=0 .AND. DIKE_PATH/=1) .OR. (SILL_DEPTH_MODE/=0 .AND. SILL_DEPTH_MODE/=1) .OR. &
    (DIKE_PATH==1 .AND. STRESS_MODE/=1) .OR. (SILL_DEPTH_MODE==1 .AND. DIKE_PATH/=1) .OR. &
    ST_SILL_ROT<=0.0 .OR. ST_SILL_ROT>=90.0) THEN
 WRITE(*,*) 'read_input: DIKE_PATH 0 or 1 (1 needs STRESS_MODE 1), SILL_DEPTH_MODE 0 or 1 (1 needs DIKE_PATH 1), '// &
    '0 < SILL_ROTATION < 90:',DIKE_PATH,SILL_DEPTH_MODE,STRESS_MODE,ST_SILL_ROT
 STOP
END IF
IF (TRIGGER_MODE/=0 .AND. TRIGGER_MODE/=1) THEN
 WRITE(*,*) 'read_input: TRIGGER_MODE must be 0 (overpressure >= DP_CRIT) or 1 (wall failure):',TRIGGER_MODE
 STOP
END IF
IF (TRIGGER_MODE==1 .AND. (STRESS_MODE/=1 .OR. CHAMBER_MODE/=1)) THEN
 WRITE(*,*) 'read_input: TRIGGER_MODE 1 needs STRESS_MODE 1 and CHAMBER_MODE 1'
 STOP
END IF
DO opt_i=1,16                                                    ! warm up: a small seed gives small first draws
 ERUPT_RSTATE=MOD(16807_8*ERUPT_RSTATE,2147483647_8)            ! (seed < ~2000 would check on step 1)
END DO
IF (CHAMBER_MODE/=0 .AND. CHAMBER_MODE/=1) THEN
 WRITE(*,*) 'read_input: CHAMBER_MODE must be 0 or 1:',CHAMBER_MODE
 STOP
END IF
IF (CHAMBER_MODE==1 .AND. (CH_DP_CRIT<=0.0 .OR. CH_W0<0.0 .OR. CH_BETA_MELT<=0.0 .OR. CH_SHEAR<=0.0 .OR. CH_VISC_A<=0.0 &
    .OR. CH_SHELL<1 .OR. CH_DIKE_W<0.0 .OR. CH_DIKE_L<0.0 .OR. CH_C0<0.0 .OR. (CH_SOLUB/=0 .AND. CH_SOLUB/=1) &
    .OR. (CH_SOLUB==0 .AND. CH_C0>0.0) .OR. CH_RFRAC<0.0 .OR. CH_RFRAC>1.0 .OR. (CH_RELAX/=0 .AND. CH_RELAX/=1) &
    .OR. CH_TMVE<0.0 .OR. CH_R21MAX<0.0 .OR. (CH_R21MAX>0.0 .AND. CH_R21MAX<1.0) .OR. CH_NU<=-1.0 .OR. CH_NU>0.5 .OR. CH_CHECK_MODE<0 .OR. CH_CHECK_MODE>2 .OR. CH_VMIN<0.0 &
    .OR. (CH_CHECK_MODE>0 .AND. CH_CHECK_DT<=0.0))) THEN
 WRITE(*,*) 'read_input: CHAMBER settings out of range'
 STOP
END IF
IF (SEDIMENT_TE_MIN<0.0) THEN
 WRITE(*,*) 'read_input: SEDIMENT_TE_MIN must not be negative:',SEDIMENT_TE_MIN
 STOP
END IF
IF (SEDIMENT_FILL<0.0 .OR. SEDIMENT_FILL>1.0 .OR. SEDIMENT_RATE<0.0) THEN
 WRITE(*,*) 'read_input: SEDIMENT_FILL must be in [0,1] and SEDIMENT_RATE not negative:',SEDIMENT_FILL,SEDIMENT_RATE
 STOP
END IF
IF ((FEEDER_DIKE/=0 .AND. FEEDER_DIKE/=1) .OR. FEEDER_WIDTH<=0.0 .OR. FEEDER_ZFRAC<=0.0 .OR. FEEDER_ZFRAC>1.0) THEN
 WRITE(*,*) 'read_input: FEEDER_DIKE must be 0 or 1, FEEDER_WIDTH positive, FEEDER_ZFRAC in (0,1]:',FEEDER_DIKE, &
    FEEDER_WIDTH,FEEDER_ZFRAC
 STOP
END IF
IF (ELASTIC_THICKNESS<0.0) THEN
 WRITE(*,*) 'read_input: ELASTIC_THICKNESS must not be negative:',ELASTIC_THICKNESS
 STOP
END IF
IF (ANY(TECTONIC_WIDTHS<0.0)) THEN
 WRITE(*,*) 'read_input: TECTONIC_WIDTHS must not be negative:',TECTONIC_WIDTHS
 STOP
END IF
IF (UPPER_CRUST_DEPTH<0.0) THEN
 WRITE(*,*) 'read_input: UPPER_CRUST_DEPTH must not be negative:',UPPER_CRUST_DEPTH
 STOP
END IF
IF (SPINUP_YEARS<0.0 .OR. SPINUP_DT<0.0) THEN
 WRITE(*,*) 'read_input: SPINUP_YEARS and SPINUP_DT must not be negative:',SPINUP_YEARS,SPINUP_DT
 STOP
END IF
IF (K_ROCK<0.0 .OR. K_MELT<=0.0) THEN
 WRITE(*,*) 'read_input: CONDUCTIVITY must be >= 0 and MELT_CONDUCTIVITY positive:',K_ROCK,K_MELT
 STOP
END IF
IF (MELT_LINEAR/=0 .AND. MELT_LINEAR/=1) THEN
 WRITE(*,*) 'read_input: MELT_LINEAR must be 0 or 1:',MELT_LINEAR
 STOP
END IF
IF (SOLIDUS_MIN<=0.0 .OR. SOLIDUS_DT_MAX<=0.0) THEN
 WRITE(*,*) 'read_input: SOLIDUS_MIN and SOLIDUS_DT_MAX must be positive:',SOLIDUS_MIN,SOLIDUS_DT_MAX
 STOP
END IF
! (2026-12-18) air rows, ground surface height ZSURF and top rock row JSURF (whole cells)
NAIR=MAX(0,NINT(AIR_THICKNESS/(HEIGHT/REAL(BASE_Y))))
JSURF=BASE_Y-NAIR
ZSURF=HEIGHT-REAL(NAIR)*(HEIGHT/REAL(BASE_Y))



DeltaTime=DeltaTime*86400.0*365.0
STEPCOUNT=0

! formats used in this routine
200 FORMAT(I8)
300 FORMAT(1F40.15)
400 FORMAT(A30)
END SUBROUTINE read_input
