!----------------------------------------------------------------------------!
! MODULE run: all model variables, shared by every subroutine (USE run).
! Declarations moved verbatim from Sisters_BIN_2.f90 lines 12-180
! (commit 3a8d90d).
!----------------------------------------------------------------------------!
MODULE run
IMPLICIT NONE
!High Frequency writeout
INTEGER::HF_START,HF_END,HF_FREQUENCY
INTEGER::PRESSURE_3
INTEGER::INTRUSION_TIME
DOUBLE PRECISION::PRESSURE_2,PRESSURE_1
DOUBLE PRECISION::INTRUSION_VOLUME
DOUBLE PRECISION::INTRUSION_ENTHALPY, ERUPT_MELT_ENTHALPY   !energy records (added 2026-12-15)
!Eruption
DOUBLE PRECISION:: Erupt_Avg_MF, Temp_Erupt_Avg
DOUBLE PRECISION:: Delta_Temp_Counter, Delta_Temp_Erupt_Sum, ERUPT_RESIDUAL_TEMP
!Eruption record (added 2026-12-14): trigger split by melt array, cells reset, melt and heat removed
DOUBLE PRECISION:: ERUPT_DIKE_MELT, ERUPT_CROCK_MELT, ERUPT_CELLS, ERUPT_REMOVED_MELT, ERUPT_REMOVED_HEAT
!Compaction after eruptions (added 2026-12-14): 0 none, 1 floor up (column below rises), 2 roof down (column above sinks)
! (2026-12-18, step 6) replaced by the INPUT weights ERUPT_ROOM (floor up, roof down, sides in; default 0 1 0):
!INTEGER,PARAMETER:: ERUPT_COMPACTION=1
!Output (added 2026-12-15): .FALSE. writes only what the post-processing reads -- TEMP, COMPOSITION,
!MELT_FRACTION, DENSITY (+DENSITY0), LATEST_TEMP, LATEST_MELT_FRACTION and the small text records. .TRUE.
!also writes the other 3-D fields, the 2-D slices (binary and *_2Dcut text) and the MAXTEMP text dumps.
!The high-frequency (_HF) stream is switched separately, by INPUT (start step, line 94).
LOGICAL,PARAMETER:: WRITE_ALL_OUTPUT=.FALSE.
DOUBLE PRECISION:: ERUPT_DF, ERUPT_NREMOVED
DOUBLE PRECISION,ALLOCATABLE,DIMENSION(:,:):: ERUPT_COLLAPSE, ERUPT_SHIFT
LOGICAL,ALLOCATABLE,DIMENSION(:,:,:):: ERUPT_MARK
LOGICAL,ALLOCATABLE,DIMENSION(:):: CMP_DEL
INTEGER,ALLOCATABLE,DIMENSION(:):: CMP_SRC
INTEGER:: ICMP, JCMP, KCMP, NCMP, JDEL, JSRC, JEND
!Residue temperatures after an eruption, from the solver's own melting curves (added 2026-12-15)
DOUBLE PRECISION:: ERUPT_TRES_DIKE, ERUPT_TRES_SCAN, ERUPT_FRES_SCAN
DOUBLE PRECISION,DIMENSION(11):: ERUPT_TRES_CROCK
INTEGER:: ITRES

DOUBLE PRECISION::MIN_ERUPT_VOLUME
INTEGER::FREQUENCY_ERUPT_CHECK
! (2026-12-24) Old-rule (CHAMBER_MODE 0) check timing, ERUPT_CHECK_MODE 0 (default): every FREQUENCY_ERUPT_CHECK steps;
! 1: at random (an external trigger, Poisson arrivals), probability 1/FREQUENCY_ERUPT_CHECK each step, one draw per step
! from its own Park-Miller generator seeded by ERUPT_CHECK_SEED (ran2 and the sill sequence are unchanged). A random
! check that falls where the fixed check would be skipped (an intrusion step) waits for the next allowed step.
INTEGER::ERUPT_CHECK_MODE=0
INTEGER(8)::ERUPT_RSTATE=20261224_8
LOGICAL::ERUPT_CHK_PEND=.FALSE.
INTEGER::EFF_EXP
INTEGER::EXTRACT_FREQUENCY
DOUBLE PRECISION::EXTRACT_LIMIT
DOUBLE PRECISION::HT_MOHO_ERUPT
!OXIDES

DOUBLE PRECISION,DIMENSION(10,20)::SOLID_DENSITY_TABLE_1,SOLID_DENSITY_TABLE_2,SOLID_DENSITY_TABLE_3
DOUBLE PRECISION,DIMENSION(10,20)::SOLID_DENSITY_TABLE_4,SOLID_DENSITY_TABLE_5,SOLID_DENSITY_TABLE_6
DOUBLE PRECISION,DIMENSION(10,20)::SOLID_DENSITY_TABLE_11

DOUBLE PRECISION,DIMENSION(10,20)::WATER_1,WATER_2,WATER_3
DOUBLE PRECISION,DIMENSION(10,20)::WATER_4,WATER_5,WATER_6
DOUBLE PRECISION,DIMENSION(10,20)::WATER_11

DOUBLE PRECISION,DIMENSION(10,20)::TEMPERATURE_TABLE_1,TEMPERATURE_TABLE_2,TEMPERATURE_TABLE_3
DOUBLE PRECISION,DIMENSION(10,20)::TEMPERATURE_TABLE_4,TEMPERATURE_TABLE_5,TEMPERATURE_TABLE_6
DOUBLE PRECISION,DIMENSION(10,20)::TEMPERATURE_TABLE_11


DOUBLE PRECISION,DIMENSION(10,20)::MELT_DENSITY_TABLE_1,MELT_DENSITY_TABLE_2,MELT_DENSITY_TABLE_3
DOUBLE PRECISION,DIMENSION(10,20)::MELT_DENSITY_TABLE_4,MELT_DENSITY_TABLE_5,MELT_DENSITY_TABLE_6
DOUBLE PRECISION,DIMENSION(10,20)::MELT_DENSITY_TABLE_11

DOUBLE PRECISION,DIMENSION(10,20)::OXIDE1_11,OXIDE2_11,OXIDE3_11,OXIDE4_11
DOUBLE PRECISION,DIMENSION(10,20)::OXIDE5_11,OXIDE6_11,OXIDE7_11,OXIDE8_11
DOUBLE PRECISION,DIMENSION(10,20)::OXIDE9_11,OXIDE10_11,OXIDE11_11,OXIDE12_11
DOUBLE PRECISION,DIMENSION(10,20)::OXIDE13_11,OXIDE14_11,OXIDE15_11,OXIDE16_11

DOUBLE PRECISION,DIMENSION(10,20)::OXIDE1_1,OXIDE2_1,OXIDE3_1,OXIDE4_1
DOUBLE PRECISION,DIMENSION(10,20)::OXIDE5_1,OXIDE6_1,OXIDE7_1,OXIDE8_1
DOUBLE PRECISION,DIMENSION(10,20)::OXIDE9_1,OXIDE10_1,OXIDE11_1,OXIDE12_1
DOUBLE PRECISION,DIMENSION(10,20)::OXIDE13_1,OXIDE14_1,OXIDE15_1,OXIDE16_1

DOUBLE PRECISION,DIMENSION(10,20)::OXIDE1_2,OXIDE2_2,OXIDE3_2,OXIDE4_2
DOUBLE PRECISION,DIMENSION(10,20)::OXIDE5_2,OXIDE6_2,OXIDE7_2,OXIDE8_2
DOUBLE PRECISION,DIMENSION(10,20)::OXIDE9_2,OXIDE10_2,OXIDE11_2,OXIDE12_2
DOUBLE PRECISION,DIMENSION(10,20)::OXIDE13_2,OXIDE14_2,OXIDE15_2,OXIDE16_2

DOUBLE PRECISION,DIMENSION(10,20)::OXIDE1_3,OXIDE2_3,OXIDE3_3,OXIDE4_3
DOUBLE PRECISION,DIMENSION(10,20)::OXIDE5_3,OXIDE6_3,OXIDE7_3,OXIDE8_3
DOUBLE PRECISION,DIMENSION(10,20)::OXIDE9_3,OXIDE10_3,OXIDE11_3,OXIDE12_3
DOUBLE PRECISION,DIMENSION(10,20)::OXIDE13_3,OXIDE14_3,OXIDE15_3,OXIDE16_3

DOUBLE PRECISION,DIMENSION(10,20)::OXIDE1_4,OXIDE2_4,OXIDE3_4,OXIDE4_4
DOUBLE PRECISION,DIMENSION(10,20)::OXIDE5_4,OXIDE6_4,OXIDE7_4,OXIDE8_4
DOUBLE PRECISION,DIMENSION(10,20)::OXIDE9_4,OXIDE10_4,OXIDE11_4,OXIDE12_4
DOUBLE PRECISION,DIMENSION(10,20)::OXIDE13_4,OXIDE14_4,OXIDE15_4,OXIDE16_4

DOUBLE PRECISION,DIMENSION(10,20)::OXIDE1_5,OXIDE2_5,OXIDE3_5,OXIDE4_5
DOUBLE PRECISION,DIMENSION(10,20)::OXIDE5_5,OXIDE6_5,OXIDE7_5,OXIDE8_5
DOUBLE PRECISION,DIMENSION(10,20)::OXIDE9_5,OXIDE10_5,OXIDE11_5,OXIDE12_5
DOUBLE PRECISION,DIMENSION(10,20)::OXIDE13_5,OXIDE14_5,OXIDE15_5,OXIDE16_5

DOUBLE PRECISION,DIMENSION(10,20)::OXIDE1_6,OXIDE2_6,OXIDE3_6,OXIDE4_6
DOUBLE PRECISION,DIMENSION(10,20)::OXIDE5_6,OXIDE6_6,OXIDE7_6,OXIDE8_6
DOUBLE PRECISION,DIMENSION(10,20)::OXIDE9_6,OXIDE10_6,OXIDE11_6,OXIDE12_6
DOUBLE PRECISION,DIMENSION(10,20)::OXIDE13_6,OXIDE14_6,OXIDE15_6,OXIDE16_6

!Melt STATS
INTEGER::TotalCount,DepthVar,JAVG
Double Precision:: RATIO_MELT,HIGH_BIN,LOW_BIN,DEPTHAVG

INTEGER::XVAL,XVAL1,PVAL

!DEFINE VARIABLES (MATERIAL PROPERTIES)
DOUBLE PRECISION::INJECT_HEIGHT,UNCONSOLIDATED_SEDIMENT,INJECT_WIDTH,INJECT_WIDTHZ,bottom_mark,MID_CRUST,cpdike,cpCrock,cpCrock2,densitydike,densityCrock,kdike,kCrock,kCrock2,Latentdike,LatentCrock
DOUBLE PRECISION::R2,SED_REGION,SED_RATE,SRATE,SRATE_ADJUST,Height,WIDTH,WIDTHZ,summelt,summeltmafic,MeltDifference,relax
DOUBLE PRECISION::ChangeThreshhold,TotalMelt11Record
DOUBLE PRECISION::DX,DZ,WIDTH_LC,TOTAL_MELT_LC,CRITICAL_MELT
DOUBLE PRECISION::M_VOLUME,S_VOLUME,x,xx
INTEGER::FREQUENCY_RANGE,SILL_P2,randomM,randomZ
DOUBLE PRECISION::TOTAL_TEMP,COUNTER
INTEGER::STEPCOUNT
!Grid variables

LOGICAL::JUNK,RANDOM_RUN
INTEGER::FLAG_RANDOM_RUN,FLAG_RANDOM_TIME
INTEGER::random_input,random_input2
INTEGER::SedZone,SedWidth,rand4,DikeWidth,rand5,endtime,RR,rand6,rand7,FREQUENCYADJUST1,INTRUSION
INTEGER::rand1,rand2,rand3,baseelement,edge,edgeelement,X1,X2,Y1,Y2,randomL,FREQUENCY,FREQUENCYADJUST
DOUBLE PRECISION::FOCUS_FACTOR,INT_TEMP,random_switch,basestart,edgestart,elementstarter,SLOPE,Yintercept,DikeTemp,FSLOPEDIKER,FSLOPECROCKER,FSLOPECROCKER1,FSLOPECROCKER2
DOUBLE PRECISION::deltaX,deltaY,deltaTime,Difference,FreezeDike,MeltDike,FreezeDikeC,MeltDikeC,FreezeCrock,MeltCrock,area1,area2,MeltCrock1,MeltCrock2,FreezeCrock1,FreezeCrock2
DOUBLE PRECISION::A,B,C,INVFUNC_T,deltaZ,area3,basestartZ
DOUBLE PRECISION::FreezeCrock3,FreezeCrock4,FreezeCrock5,FreezeCrock6,FreezeCrock11
DOUBLE PRECISION::MeltCrock3,MeltCrock4,MeltCrock5,MeltCrock6,MeltCrock11
DOUBLE PRECISION::FSLOPECROCKER3,FSLOPECROCKER4,FSLOPECROCKER5,FSLOPECROCKER6,FSLOPECROCKER11
DOUBLE PRECISION::BASEMENT_PLUTONS,SUBVOLCANIC_PLUTONS,META_VOLCANICS,NEO_VOLCANICS
DOUBLE PRECISION::term1,term2,term3,term4, y
DOUBLE PRECISION,ALLOCATABLE,DIMENSION(:)::W,E,N,S,Binitial,WEST,EAST,NORTH,SOUTH,P_X,Q_X,Ttop,Tbot,d_X,C_X,P_Y,Q_Y,d_Y,C_Y
DOUBLE PRECISION,ALLOCATABLE,DIMENSION(:)::P_Z,Q_Z,D_Z,C_Z
DOUBLE PRECISION,ALLOCATABLE,DIMENSION(:,:,:)::alphaZ,oldA,newA,Temp,oldtime,newtime,kcond,cp,density,alpha,beta,betaZ,alphaX,betaX,ap0,halftemp
DOUBLE PRECISION,ALLOCATABLE,DIMENSION(:,:,:)::MELT_TIO2,MELT_ZR,PRESSURE,MELT_SIO2,MELT_AL2O3,MELT_CAO,MELT_NA2O,MELT_K2O,MELT_H2O,VOLUMECHANGE,DENSITYOLD,MU,COMPRESS,PRESSURECHANGE
DOUBLE PRECISION,ALLOCATABLE,DIMENSION(:,:,:)::MeltFracDikeN1,MeltFracDikeN2,MeltFracDikeN3,Sp,Su,MinDistance
DOUBLE PRECISION,ALLOCATABLE,DIMENSION(:,:,:)::MeltFracCrockN1,MeltFracCrockN2,MeltFracCrockN3,Distance
DOUBLE PRECISION,ALLOCATABLE,DIMENSION(:,:,:)::MeltFracMafic,MeltFracCrust,MAXTEMP
DOUBLE PRECISION,ALLOCATABLE,DIMENSION(:,:,:)::MELT_DENSITY,SOLID_DENSITY,EX_WATER,SOLID_FRACTION
DOUBLE PRECISION,ALLOCATABLE,DIMENSION(:,:,:)::Melt1,Melt2,Melt3,Melt4,Melt5,Melt6,Melt11
DOUBLE PRECISION,ALLOCATABLE,DIMENSION(:,:,:)::MaterialSwitchReal,Porosity

DOUBLE PRECISION,DIMENSION(300)::Temp1D,TempInitial1D,alpha1D,beta1D,d1D,P1D,Q1D,Temp1DB,TempInitial1DB,conductivity
DOUBLE PRECISION,DIMENSION(300)::cp1D,density1D,ap01D
DOUBLE PRECISION::deltaY1D,Ttop1D,Tbot1D,SUM,Bterm,Mterm,baseend,BtermZ,MtermZ,baseendZ,INJECTZONE,INJECTZONEZ


DOUBLE PRECISION,ALLOCATABLE,DIMENSION(:):: D0, Cp0, k0
DOUBLE PRECISION,ALLOCATABLE,DIMENSION(:,:,:):: oldTemp
INTEGER,ALLOCATABLE,DIMENSION(:):: test

CHARACTER(10):: date,time2,zone

INTEGER,ALLOCATABLE,DIMENSION(:,:,:)::MaterialSwitch
!1=country rock, 2=dike
INTEGER::I,J,K,L,BASE_Y,BASE_X,BASE_Z,IterationCount,ZZ,M,TIMESTEPS,Widther,kstep
DOUBLE PRECISION,DIMENSION(25)::fslopedike,fslopecrock,DikeInterv,CrockInterv,DikeMF   !10 -> 25: table curve (2026-12-15)
INTEGER:: NSEGD, ISEGD   !segments of the sill melting curve, segment in use
DOUBLE PRECISION::TotalSMelt,TotalMMelt,TotalMelt,ExtentMelt,TotalMelt1,TotalMelt2,TotalMelt3,TotalMelt4,TotalMelt5,TotalMelt6,TotalMelt11
DOUBLE PRECISION::TotalEruptMelt1,TotalEruptMelt2,TotalEruptMelt3,TotalEruptMelt4,TotalEruptMelt5,TotalEruptMelt6,TotalEruptMelt11
DOUBLE PRECISION::alphaXX,betaXX,aPzero,FLUX,length,Volume,Volume_flux_avg
LOGICAL::SILL_CONDITION
INTEGER::SILL_P1,SILL_HEIGHT,randomX
INTEGER::SILL_NX,SILL_NZ,ISL1,KSL1   !sill lengths and first cells (2026-12-14)
DOUBLE PRECISION,DIMENSION(300)::MaterialSwitch1D,Sp1D,Su1D,MeltFracDikeN11D,MeltFracDikeN21D,MeltFracDikeN31D
DOUBLE PRECISION,DIMENSION(300)::MeltFracCrockN11D,MeltFracCrockN21D,MeltFracCrockN31D
DOUBLE PRECISION::relax1,BASE_CRUST
DOUBLE PRECISION::slopebreakdike
INTEGER,DIMENSION(8)::time_array,time_array2
REAL::ELLAPSED_TIME
INTEGER::SILL_WIDTH,PDIKE,dikeshift,random_seed1,FREQ_WRITEOUT,ErrorCount,II,JJ,KK,magmagradient,ONED,depthi,depthf,depthy,deptha,depthb,horiza,dikelocation
DOUBLEPRECISION::Residual1,Residual2,ConvergeCheck,gradient
DOUBLEPRECISION::MinOverallDistance,SumDistance,AvgDistance,AreaInterface
CHARACTER::DUMMY_CHAR
DOUBLE PRECISION::TECTONIC_REGION,TECTONIC_REGIONZ,TECTONIC_RATE,DIKE_WIDTH,DIKE_LENGTH,SILL_THICKNESS,SILL_LENGTH
INTEGER::TectonicZone,TectonicZoneZ,TectonicWidth
DOUBLE PRECISION::TRATE,TRATE_ADJUST
DOUBLE PRECISION::ratio1,ratio2,flux1

DOUBLE PRECISION:: qm, qs, H0, LL, dy, rho_mantle, rho_metased, rho_sed, rho_melt_crock, rho_melt_crock2, rho_solid_crock, rho_solid_crock2, rho_melt_basalt, rho_solid_basalt,rho_amphibolite

DOUBLE PRECISION:: k_mantle, k_amphibolite, k_dike, k_metased, k_sed, k_melt_crock,k_solid_crock, k_melt_crock2,k_solid_crock2, k_melt_basalt, k_solid_basalt, cp_amphibolite, cp_dike, cp_metased, cp_sed, cp_solid_crock, cp_melt_crock, cp_solid_crock2, cp_melt_crock2, cp_melt_basalt, cp_solid_basalt


DOUBLE PRECISION,ALLOCATABLE,DIMENSION(:):: rho

REAL:: tempproxy
REAL :: s0 = 500, Rd0 = 5000, U = 10, c1, c2, Dif, XH2O, T, fxtl, Zrmelt,V,WW, Rd, ss, MajOx(5)!, param_col(nt,8)
DOUBLE PRECISION,ALLOCATABLE,DIMENSION(:,:,:)::Zrsat,ZrsatDif,TOTAL_MELT
DOUBLE PRECISION,ALLOCATABLE,DIMENSION(:,:)::MELT_TIO2_2D,MELT_SIO2_2D,MELT_AL2O3_2D,MELT_CAO_2D,MELT_NA2O_2D,MELT_K2O_2D,MELT_H2O_2D,MELT_TEMP_2D,MELT_FRAC_2D,DENSITY_2D,PRESSURE_2D,VOLUMECHANGE_2D,MELT_ZR_2D,ZrsatDif_2D,MU_2D,PRESSURECHANGE_2D,COMP_2D,TEMP_2D
REAL::MajOxAt(5),Mmass(5),ncat(5)
REAL::MM
INTEGER::CC
! Zircon saturation (Boehnke et al. 2013): cations SiO2, TiO2, Al2O3, CaO, Na2O, K2O
DOUBLE PRECISION::ZrCat(6),ZrCatSum,ZrM,ZrTK
DOUBLE PRECISION,PARAMETER::ZrMw(6)=(/60.0855d0,79.866d0,101.963d0,56.078d0,61.979d0,94.196d0/)
DOUBLE PRECISION,PARAMETER::ZrNcat(6)=(/1.0d0,1.0d0,2.0d0,1.0d0,2.0d0,2.0d0/)
DOUBLE PRECISION,PARAMETER::ZR_IN_ZIRCON=497657.0d0 !ppm Zr in stoichiometric ZrSiO4 (91.224/183.307)

INTEGER::FLAG_MUSH,FLAG_MUSH_INTRUSION,FLAG_TEMPCONT
DOUBLE PRECISION::START_WIDTH,INTRUSION_WIDTH,START_DEPTH,INTRUSION_DEPTH
DOUBLE PRECISION::START_WIDTHZ,INTRUSION_WIDTHZ,INTRUSION_TEMPERATURE
! Sill box in cell indices, set in setup_intrusion_schedule (added 2026-12-12).
! I and K are the sill-center ranges (center at the cell edge I*dx, footprint I-r+1..I+r);
! J is the range of the sill's top cell, chosen so the whole sill lies inside the depth range.
INTEGER::INTRUDE_I1,INTRUDE_I2,INTRUDE_K1,INTRUDE_K2,INTRUDE_J1,INTRUDE_J2
! Material of sills in mush mode (INPUT line 76 = 1): 2 = basalt/dike material using
! INPUT_COMPOSITION_2 and the dike melting range (as in runs with line 76 = 0);
! 11 = the earlier behavior (INPUT_COMPOSITION_11, mush melting range). Added 2026-12-12.
INTEGER,PARAMETER::MUSH_SILL_MATERIAL=2
! Sphere-cooling test (sphere.f90; on only when a file SPHERE exists), added 2026-12-18
LOGICAL::SPHERE=.FALSE.
DOUBLE PRECISION::SPHERE_RADIUS,SPHERE_DEPTH
INTEGER::SPHERE_EVERY,SPHERE_I,SPHERE_J,SPHERE_K
INTEGER::SPHERE_NB(3)=0   ! (2026-12-24) box (sill) instead of a sphere: cells along x, y, z (0: the sphere)
LOGICAL,ALLOCATABLE,DIMENSION(:,:,:)::SP_START   ! (2026-12-24) cells that started as sphere/box magma
! Boundary options (boundaries.f90), added 2026-12-18. Read from optional lines at the end of INPUT;
! an INPUT without them gets the defaults below (since 2026-12-19 BOTTOM_BC 1, SIDE_BC 1, RADIOGENIC 1, GEOTHERM 1; all 0 before).
!  BOTTOM_BC  0: bottom row fixed at 1000 C (original); 1: fixed at its starting (geotherm) temperature;
!             2: fixed heat flux BOTTOM_FLUX (W/m2) into the base; BOTTOM_FLUX<=0 uses the starting geotherm's flux
!  SIDE_BC    0: side value of each row = average temperature of the row, every step (original);
!             1: each side cell fixed at its starting temperature; 2: zero flux (insulating)
!  RADIOGENIC 0: no heat source in the solver (original); 1: the crustal heat production of the starting geotherm
!  GEOTHERM   0: starting geotherm from the layer-wise formula in init_properties (original; jumps at layer
!                boundaries, capped at 900 C); 1: continuous steady state of the solver (boundaries.f90, init_geotherm)
! (2026-12-19) defaults BOTTOM_BC 1, RADIOGENIC 1, GEOTHERM 1 for future runs (0 0 0 = the original code)
! (2026-12-19) SIDE_BC default 1: the row average of 0 mixes air and rock in a row under relief, and one value
! per row cannot match columns with different ground; the 3-D starting geotherm (geotherm_3d) assumes held sides.
INTEGER::BOTTOM_BC=1,SIDE_BC=1,RADIOGENIC=1,GEOTHERM=1
! Air layer (added 2026-12-18; air.f90). Optional INPUT lines AIR_THICKNESS (m) and AIR_TEMPERATURE (C) after
! GEOTHERM. The top NAIR=NINT(AIR_THICKNESS/dy) rows are air (material AIR_MAT), held at AIR_TEMP in all three
! sweeps. ZSURF is the height of the ground surface above the bottom (m) and JSURF the top rock row; every depth
! in the model is measured from ZSURF. With no air, ZSURF=HEIGHT and JSURF=BASE_Y (the original top row).
INTEGER,PARAMETER::AIR_MAT=20
! (2026-12-18) material code of the mantle (peridotite). Same properties as material 2 (sill basalt) except its
! melting curve (refractory: FreezeDike 1300, MeltDike 1500 C); sills stay 2, so the Moho is the top of material 7.
INTEGER,PARAMETER::MANTLE_MAT=7
INTEGER::NAIR=0,JSURF
DOUBLE PRECISION::AIR_THICKNESS=0.0,AIR_TEMP=0.0,ZSURF
DOUBLE PRECISION::BOTTOM_FLUX=0.0
DOUBLE PRECISION,ALLOCATABLE,DIMENSION(:,:):: TB_BOT,TB_XLO,TB_XHI,TB_ZLO,TB_ZHI
DOUBLE PRECISION,ALLOCATABLE,DIMENSION(:,:,:):: HRAD   ! (I,J,K) with RADIOGENIC=1 (topography, 2026-12-18)
! Topography (added 2026-12-18, step 4; surface.f90). Optional INPUT lines TOPO_FILE (a file name, or none) and
! LAYER_REFERENCE (0 or 1) after AIR_TEMPERATURE. JSRF(I,K) is the top rock row of each column, ZSRF(I,K) its
! ground height above the bottom (m), JLOFF(I,K) the rows its layering sits below that of the highest ground and
! JMOHO(I,K) its Moho row. ZSURF/JSURF are the highest ground. Depths are measured below the local ground.
CHARACTER(LEN=256)::TOPO_FILE='none'
LOGICAL::USE_TOPO=.FALSE.
INTEGER::LAYER_REFERENCE=0,JBOXOFF=0
! (2026-12-18) PRESSURE_MODE after LAYER_REFERENCE: 1 (default) pressure integrated from the densities down each
! column (pressure.f90), 0 the earlier 2700 kg/m3 * depth. LITHO_P(I,J,K) is the pressure (Pa) at each cell center.
INTEGER::PRESSURE_MODE=1
DOUBLE PRECISION,ALLOCATABLE,DIMENSION(:,:,:)::LITHO_P
! (2026-12-18, step 5) SILL_ROOM after PRESSURE_MODE: how room is made for a sill, three weights (up, down, side),
! normalized (default 0 1 0, the original push-down). accommodation.f90 and intrude_dikes_sills.f90.
! ROOM_ACC(I,K): carried fraction of a cell of the up share in each column; ROOM_SIDE_ACC the same for the side share.
! ROOM_UP_MAP/ROOM_DOWN_MAP/ROOM_SIDE_MAP(I,K): cells of room made up/down/sideways in each sill column (whole run).
! ROOM_UP_LOST: up cells sent down because the ground would pass the grid top; ROOM_SIDE_LOST: side rows sent
! up/down because a sill row reached above the ground of some column in its x-row.
DOUBLE PRECISION::ROOM_UP=0.0,ROOM_DOWN=1.0,ROOM_SIDE=0.0,ROOM_SIDE_ACC=0.0
! (2026-12-30) ROOM_SIDE_Z: share of the side rows pushed along z instead of x (optional 4th value of SILL_ROOM; not
! given: 0.5 without tectonics, 0 with, set in init_tectonics). ROOM_SIDEZ_ACC: carried fraction of a z row;
! ROOM_SIDEZ_N: side rows made along z (whole run); ROOM_SIDEZ_MOVED: z rows made along x (or up/down) because a sill
! row reached above the ground of some column in its z-row.
DOUBLE PRECISION::ROOM_SIDE_Z=-1.0,ROOM_SIDEZ_ACC=0.0
INTEGER::ROOM_SIDEZ_N=0,ROOM_SIDEZ_MOVED=0
DOUBLE PRECISION,ALLOCATABLE,DIMENSION(:,:)::ROOM_ACC
INTEGER,ALLOCATABLE,DIMENSION(:,:)::ROOM_UP_MAP,ROOM_DOWN_MAP,ROOM_SIDE_MAP
! (2026-12-18, step 6) ERUPT_ROOM after SILL_ROOM: weights floor up, roof down, sides in for the cells removed by
! eruptions (normalized; default 0 1 0 roof down; 0 0 0 no closure). ERUPT_CLOSE: any closure. EROOM_*_MAP(I,K):
! cells closed each way in each column (whole run); EROOM_DEP_MAP: effusive deposit cells added on top.
! DEP_ACC(I,K): carried fraction of a deposit cell. EROOM_SIDE_LOST: side cells closed from the roof (air in the
! row); EROOM_DEP_LOST: deposit cells that did not fit below the top of the grid.
DOUBLE PRECISION::EROOM_FLOOR=0.0,EROOM_ROOF=1.0,EROOM_SIDE=0.0
! (2026-12-19) Melting curves (melt_curve.f90). MELT_LINEAR: 0 (default) melt fraction from the MELTS tables at
! the pressure of each cell; 1 the linearized relationships used before (crust: straight line between table rows
! 1 and 20 of the 3 kbar column; sills: the 3 kbar table curve). SOLIDUS_MIN (C): no solidus or table point below
! it; SOLIDUS_DT_MAX (C): the solidus at most this far below the lowest table point used. TABLE_P1 (kbar):
! pressure of table column 1 for materials 1,2,3,4,5,6,11 (columns 1 kbar apart).
INTEGER::MELT_LINEAR=0
! (2026-12-19) Thermal conductivity, set once (rock_conductivity below, the only place it is chosen).
! Solid rock: INPUT CONDUCTIVITY = K_ROCK. 0 (default): composition and temperature dependent (conductivity.f90):
!   k0 of each material at room temperature from its MELTS solid mineral mode (geometric mean of mineral
!   conductivities; K0_MAT), then k(T) = k0/(1.007+T*(0.0036-0.0072/k0)) (Sass et al. 1992; T in C), held
!   constant above K_T_CAP (600 C: crustal diffusivity is nearly constant above the quartz alpha-beta transition,
!   Whittington et al. 2009). Range about 1.7-3.8 W/m/K. K_ROCK>0: that one value for every solid, any temperature.
! Melt: K_MELT for every material (INPUT MELT_CONDUCTIVITY, default 1.5;
! measured silicate melts 1.0-1.8, basaltic about 1.4: Hofmeister et al. 2016, JVGR 327; rhyolite about 1.5:
! Whittington et al. 2012, Bull. Volcanol.), mixed linearly by melt fraction.
! Air cells (fixed temperature) get a placeholder 1.0; a face between rock and air takes the rock's value (face_kc). rock_conductivity (below) is the only place a conductivity is chosen: the solver
! (init_coefficients, update_properties, record_intrusion_flux, init_properties) and the starting geotherms
! (GEOTHERM 0 and 1) all use it. Its arguments (material, melt fraction, temperature) are there for a later
! dependence on composition, melt and temperature; they are not used yet.
DOUBLE PRECISION::K_ROCK=0.0,K_MELT=1.5,K_T_CAP=600.0
DOUBLE PRECISION::K0_MAT(0:99)=3.0
! (2026-12-19) Starting geotherm under relief (boundaries.f90). SPINUP_YEARS=0 (default): the 3-D steady state
! (geotherm_3d), solved directly. SPINUP_YEARS>0: start from the depth-built columns and let heat conduct for
! SPINUP_YEARS with the run's own solver, steps of SPINUP_DT years (0: the run's step), before step 1: the
! thermal state of relief of that age (spinup_geotherm). INPUT SPINUP_YEARS and SPINUP_DT after
! MELT_CONDUCTIVITY. GEO_QB: heat flow up through the base (W/m2) used by both, set in init_geotherm.
DOUBLE PRECISION::SPINUP_YEARS=0.0,SPINUP_DT=0.0,GEO_QB=0.0
! (2026-12-19) MANTLE_HEAT_FLOW (W/m2, INPUT after SPINUP_DT, default 0.030): the heat flow up through the bottom of
! the domain (in the mantle) that anchors the starting geotherm (GEOTHERM=1) in every column; the surface heat flow
! of a column is this plus the heat produced in it. Before, the surface heat flow was fixed at 65 mW/m2 (qs), which
! with conductivity of hot rock (about 1.9 W/m/K) put 45 mW/m2 through the base and melted the lower crust and
! mantle at the start. Typical continental mantle heat flow is 20-35 mW/m2 (higher in arcs).
DOUBLE PRECISION::MANTLE_HEAT_FLOW=0.030
DOUBLE PRECISION::SOLIDUS_MIN=650.0,SOLIDUS_DT_MAX=50.0
DOUBLE PRECISION,DIMENSION(7)::TABLE_P1=(/1.0,1.0,1.0,1.0,1.0,1.0,1.0/)   ! (2026-12-19) all tables 1-10 kbar
! (2026-12-19) MELTS_THERMO (INPUT after MANTLE_HEAT_FLOW, default 1): 1 = heat capacity and latent heat of materials
! 1-6 and 11 from the MELTS tables CP_TABLE_n and LATENT_TABLE_n (melt_curve.f90), by melt fraction and pressure,
! used with the table melting curves (MELT_LINEAR=0); 0 = the constants (cp 1100 J/kg/K, latent 4.0e5 J/kg).
! The mantle (no table) and MELT_LINEAR=1 keep the constants.
INTEGER::MELTS_THERMO=1
! (2026-12-19) MELTS_DENSITY (INPUT after MELTS_THERMO, default 1): 1 = density of materials 1-6 and 11 from the MELTS
! tables (melt_curve.f90): DENSITY_TABLE_n (the whole system) by melt fraction and pressure in the heat solve and the
! energy records, SOLID_DENSITY_TABLE_n row 1 (crystals at the solidus) for the lithostatic pressure; with the table
! melting curves (MELT_LINEAR=0). 0 = the constants (heat solve: sills 3100 solid / 2750 melt, crust 3000 / 2700;
! pressure: 3174, 3229, 3135, 2650, 2540, 2443, 2600 by material). The mantle keeps the constants.
INTEGER::MELTS_DENSITY=1
! (2026-12-19) extension/compression along x, depth-dependent pure shear (tectonics.f90; INPUT after MELTS_DENSITY):
! TECTONIC_RATES opening rates (m/yr, + extension, - compression) of the upper crust, lower crust and mantle across
! the domain width (default 0 0 0: none); UPPER_CRUST_DEPTH (m below the ground at the start, default 15000) the
! upper/lower crust boundary, carried by the marker UCMARK. A file TECTONIC_HISTORY overrides the rates in time.
DOUBLE PRECISION::TECTONIC_RATES(3)=(/0.0,0.0,0.0/),UPPER_CRUST_DEPTH=15000.0
! TECTONIC_WIDTHS (m): Gaussian width (standard deviation) of each layer's thinning zone, centered in x (0: uniform)
DOUBLE PRECISION::TECTONIC_WIDTHS(3)=(/0.0,0.0,0.0/)
! ELASTIC_THICKNESS (m): elastic thickness Te of the lithosphere for flexural isostasy of localized thinning
! (0: local Airy isostasy). TECT_Q: each column's Airy deflection (rows, cumulative), TECT_S: rows it has moved
! down; TECT_FK, TECT_FL, TECT_FR: flexure weights (distance in cells; far field left, right); TECT_ALPHA (m)
DOUBLE PRECISION::ELASTIC_THICKNESS=0.0,TECT_ALPHA=0.0
DOUBLE PRECISION,ALLOCATABLE::TECT_Q(:,:),TECT_FK(:),TECT_FL(:),TECT_FR(:)
INTEGER,ALLOCATABLE::TECT_S(:,:)
! (2026-12-20) feeder dike: FEEDER_DIKE 1 draws a dike from the Moho up to each sill (a vertical sheet opening along x,
! FEEDER_NX cells thick: the most whole cells within FEEDER_WIDTH (m, default 100), striking along z over FEEDER_ZFRAC
! (default 0.25) of the sill's z length). FEEDER_ON: requested and resolved (FEEDER_NX >= FEEDER_MIN_CELLS, i.e. x
! cells of FEEDER_WIDTH/3 or less). FEEDER_CELLS: dike cells placed; FEEDER_NOROOM: dike
! rows placed without sideways room (the row reaches above the ground somewhere along x); FEEDER_SKIP: mantle or air cells
INTEGER::FEEDER_DIKE=0,FEEDER_CELLS=0,FEEDER_NOROOM=0,FEEDER_SKIP=0,FEEDER_NX=0
INTEGER,PARAMETER::FEEDER_MIN_CELLS=3
DOUBLE PRECISION::FEEDER_WIDTH=100.0,FEEDER_ZFRAC=0.25
LOGICAL::FEEDER_ON=.FALSE.
! (2026-12-20, design step 7) sedimentation (sediment.f90; INPUT after FEEDER_DIKE): SEDIMENT_FILL (0-1, default 0 off)
! is the fraction of each column's depression below its starting ground (extension basin, flexural moat, caldera) that
! sediment fills, deposited no faster than SEDIMENT_RATE (m/yr, the supply). Sediment is material 6 with porosity
! SED_PHI, marked by SEDMARK; its weight loads the column (local Airy, or flexure with ELASTIC_THICKNESS > 0).
! SED_JREF: starting ground row; SED_ACC: supply not yet deposited (rows); SED_SC: Airy load not yet moved (rows)
DOUBLE PRECISION::SEDIMENT_FILL=0.0,SEDIMENT_RATE=1.0D-3
DOUBLE PRECISION,PARAMETER::SED_PHI=0.30
INTEGER,ALLOCATABLE::SEDMARK(:,:,:),SED_JREF(:,:),SED_NS(:,:)
DOUBLE PRECISION,ALLOCATABLE::SED_ACC(:,:),SED_SC(:,:)
! (2026-12-20) compaction thins the sediment: SED_CG grains gained by porosity loss not yet given back by removing a
! row (cells of grain); SED_THIN rows removed
DOUBLE PRECISION,ALLOCATABLE::SED_CG(:,:)
INTEGER::SED_CELLS=0,SED_THIN=0
! (2026-12-20) COLLAPSE_MODE (INPUT after SEDIMENT_FILL): 1 (default) the roof over an erupting chamber subsides as one
! block (eruption.f90, collapse_block); 0 each column by the melt erupted from it (as before)
INTEGER::COLLAPSE_MODE=1
! (2026-12-20) SEDIMENT_TE_MIN (m, INPUT after COLLAPSE_MODE, default 1000): with ELASTIC_THICKNESS 0 the sediment load
! is carried by a plate of this elastic thickness (0: local Airy, unstable at the cell scale with lowest-first filling).
! SED_FLEX: that plate is used; SED_Q: each column's sediment Airy deflection (rows, cumulative), spread over x and z by
! the weights SED_FKX/FLX/FRX and SED_FKZ/FLZ/FRZ (as TECT_FK, FL, FR); SED_NS: rows each column has moved down;
! SED_ALPHA: its flexural parameter (m)
DOUBLE PRECISION::SEDIMENT_TE_MIN=1000.0,SED_ALPHA=0.0
LOGICAL::SED_FLEX=.FALSE.
DOUBLE PRECISION,ALLOCATABLE::SED_Q(:,:),SED_FKX(:),SED_FLX(:),SED_FRX(:),SED_FKZ(:),SED_FLZ(:),SED_FRZ(:)
LOGICAL::SED_ON=.FALSE.
! (2026-12-30) erosion (erosion.f90; INPUT after ERUPT_RULE): EROSION_KAPPA (m2/yr, 0 off) diffuses the ground surface.
! EROS_ACC(I,K): carried fraction of a cell of each column's height; EROS_NSUB: sub-steps per time step;
! EROS_CELLS_OUT / EROS_CELLS_IN: rock cells eroded / sediment cells deposited; EROS_LOST: deposits lost at the grid top.
DOUBLE PRECISION::EROS_KAPPA=0.0
LOGICAL::EROS_ON=.FALSE.
INTEGER::EROS_NSUB=1,EROS_CELLS_OUT=0,EROS_CELLS_IN=0,EROS_LOST=0
DOUBLE PRECISION,ALLOCATABLE,DIMENSION(:,:)::EROS_ACC
! (2026-12-30) lower-crust creep (creep.f90; INPUT after EROSION_KAPPA): CREEP_ETA (Pa s, 0 off), CREEP_TMIN (C),
! CREEP_TOP (m below the local ground) bound the ductile channel. CREEP_ACC(I,K): carried fraction of a cell at the
! base of each column; CREEP_NSUB: sub-steps of the last step; CREEP_GAINED / CREEP_LOST: cells added / removed at
! the base; CREEP_TOP_OUT: rock cells pushed out the top.
DOUBLE PRECISION::CREEP_ETA=0.0,CREEP_TMIN=600.0,CREEP_TOP=15000.0
LOGICAL::CREEP_ON=.FALSE.
INTEGER::CREEP_NSUB=1,CREEP_GAINED=0,CREEP_LOST=0,CREEP_TOP_OUT=0
DOUBLE PRECISION,ALLOCATABLE,DIMENSION(:,:)::CREEP_ACC
! (2026-12-31) fast runs (fastrun.f90; INPUT after CREEP): OUT_TIER 0 as before, 1 trend (3-D write-out only at the
! last step; no GEOTHERM_SIDE, CHAMBER_INFO, STRESS_BODIES), 2 as 1 with no 3-D files at all; TH_DT / TH_SDT (yr) between THERMAL_PROFILES records and
! THERMAL_SLICES (0 off), TH_EVERY / TH_SLICE the same in steps; TH_REG(I,K) region 1 footprint, 2 ring, 3 far.
INTEGER::OUT_TIER=0,TH_EVERY=0,TH_SLICE=0
DOUBLE PRECISION::TH_DT=250.0,TH_SDT=2500.0,TH_RING=5000.0
INTEGER,PARAMETER::TH_NISO=4
DOUBLE PRECISION::TH_ISO(TH_NISO)=(/ 400.0D0,600.0D0,750.0D0,850.0D0 /)
INTEGER,ALLOCATABLE,DIMENSION(:,:)::TH_REG
! step timers (TIMING)
INTEGER,PARAMETER::TM_N=12
DOUBLE PRECISION::TM_ACC(TM_N)=0.0
INTEGER(8)::TM_LAST=0,TM_RATE=1
! (2026-12-31) SUPPLY_FLUX (km3/kyr; 0: FREQUENCY steps between sills): SUP_VMEAN mean sill volume (km3), SUP_TAU mean
! interval (yr), SUP_NEXT time of the next sill (yr)
DOUBLE PRECISION::SUPPLY_FLUX=0.0,SUP_VMEAN=0.0,SUP_TAU=0.0,SUP_NEXT=0.0
INTEGER(8)::SUP_STATE=1   ! own generator for the sill intervals (sup_rand in fastrun.f90)
! (2026-12-21) chamber overpressure budget and eruption rules (chamber.f90; DESIGN section 3.5, step 10).
! CHAMBER_MODE 0: the melt-volume trigger of eruption.f90 (default); 1: bodies with an overpressure budget.
! CH_DP_CRIT (Pa) trigger, CH_W0 bulk water of sill magma (mass fraction), CH_BETA_MELT (1/Pa), CH_SHEAR (Pa, wall
! beta_c = 3/(4 G)), CH_VISC_A (Pa s) and CH_VISC_E (J/mol) wall viscosity, CH_SHELL (cells) wall shell for T_w,
! CH_MU and CH_KSHAPE caldera friction and shape factor, CH_RHO_ROOF and CH_RHO_COND (kg/m3) roof and conduit
! densities, CH_DIKE_W and CH_DIKE_L (m) feeder dike opening and length for the surface test, CH_VOUT (m3) smallest
! body written to CHAMBER_INFO.
INTEGER::CHAMBER_MODE=0,CH_SHELL=2,CH_STAMP=0
DOUBLE PRECISION::CH_DP_CRIT=20.0D6,CH_W0=0.04,CH_BETA_MELT=1.0D-10,CH_SHEAR=1.0D10,CH_VISC_A=4.25D7,CH_VISC_E=141.0D3
DOUBLE PRECISION::CH_MU=0.6,CH_KSHAPE=1.0,CH_RHO_ROOF=2600.0,CH_RHO_COND=1000.0,CH_DIKE_W=1.0,CH_DIKE_L=1500.0
DOUBLE PRECISION::CH_VOUT=1.0D7
! (2026-12-21) CH_C0 bulk CO2 of sill magma (mass fraction); CH_SOLUB 1: MagmaSat H2O-CO2 table VOLATILE_TABLE_2
! (VT_*: NP pressures from VT_P1 kbar every VT_DP, NF melt fractions 0.05k, NX fluid X_H2O 0..1; dissolved H2O and
! CO2 as mass fractions of melt, fluid molar volume m3/mol), 0: Liu et al. 2005 water only.
DOUBLE PRECISION::CH_C0=0.001,CH_RFRAC=1.0   ! CH_RFRAC (2026-12-22): share of a sill that pressurizes the body it joins
! (2026-12-25) CH_RCAP 1 (default): a sill raises its body's dP at most to the failure overpressure (CH_DP_CRIT, or with
! TRIGGER_MODE 1 the dP that brings the wall tension to TENSILE_STRENGTH); the rest of the sill makes its own room.
! 0: the whole sill pressurizes (gave dP of 100-1700 MPa when a large sill joined a small body).
INTEGER::CH_RCAP=1
! (2026-12-25) CAPTURE_MELT (INPUT, optional): a rising dike from the Moho stops at the first cell (15+ rows above its
! start) whose melt fraction is above CAPTURE_F, and its sill goes there. CAPTURE_MELT < 0 (default): CAPTURE_F =
! CRITICAL_MELT, as before; lower values let sills stack into mush that is no longer eruptible.
DOUBLE PRECISION::CAPTURE_MELT=-1.0D0,CAPTURE_F
! (2026-12-26) MUSH_STEER (INPUT, optional): 1 a dike from the Moho joins warm mush (melt fraction above MS_F) within
! MS_R of its column (default 2 km, user choice 2026-12-26; MS_R <= 0: half the longer horizontal length of its sill) and below its drawn sill, inside a 45
! degree cone from its start; MS_P is the chance a dike steers. 0 (default): off, as before. (DESIGN_stress.md 1.10)
INTEGER::MUSH_STEER=0
DOUBLE PRECISION::MS_F=0.1D0,MS_R=2000.0D0,MS_P=1.0D0
! (2026-12-26) MELT_SNAP (INPUT, optional): every MELT_SNAP steps write the cells with melt fraction above 0.005 to
! MELT_SNAPS, and with it on each dike cell (row, column) to DIKE_CELLS; output only (for animations). 0 (default): off.
INTEGER::MELT_SNAP=0
! (2026-12-26) SHELL_STRESS (INPUT, optional): 1 (default) the stage-1 corrections for a relaxing Maxwell shell from
! the PyLith check V2 (DESIGN_stress.md 3.2): a body's stress outside R2 comes from the volume change at R2,
! dV_out = beta_c V dP + dV_s (1+nu)/(3(1-nu)), uniform G dV_out/(pi R2^3) inside R2; the wall tension is the larger of
! the hoop stress at R1, dP/2 - (3/2) dV_s/(alpha beta_c V), and at R2, G dV_out/(2 pi R2^3), each with its share of
! the remote (Goodier) term. 0: the original stage 1 (cavity dV_c as the source, T = dP/2 + remote at R1).
INTEGER::ST_SHELL=1
! (2026-12-27) WRITEOUT_SET (INPUT, optional): 0 lean write-out (default), 1 full (write_output.f90)
INTEGER::WO_SET=0
! (2026-12-28) CAPTURE_DEPTH (INPUT, optional, m): rising dikes are captured by melt, and steered to mush, only where the
! cell is at most this deep below the local ground; deeper melt is crossed. <= 0: everywhere (the default, as before)
DOUBLE PRECISION::CAP_DMAX=0.0D0
! (2026-12-28) CALDERA_OUTLINE (INPUT, optional): roof outline whose area S and perimeter L set the caldera test
! P_u = 1/2 mu K rho_r g H^2 L/S (chamber.f90). 0: cell faces of the footprint (as before; the staircase of a ragged
! footprint of scattered sills is 2-5x a smooth outline); 1: circle of the footprint area; 2: convex hull (default)
INTEGER::CH_OUTLINE=2
! (2026-12-29) ERUPT_RULE (INPUT, optional, after CALDERA_OUTLINE): which failures let magma out (chamber.f90).
! 1: the overpressure rules (eruption, caldera, arrest; the default, as before); 0: none, every wall failure is an
! arrest (non-erupting reference); 2: external trigger, wall failures are arrests and, at random with mean
! recurrence CH_TRIG_DT (yr; Poisson, probability dt/CH_TRIG_DT each step, from its own Park-Miller generator seeded
! by TRIG_SEED, so ran2 and the sill sequence are unchanged), the largest body (most cells) loses all its eruptible
! melt (V_b at dP = 0), whatever its overpressure (outcome 5). CH_NTRIG: triggers fired so far.
INTEGER::CH_ERULE=1,CH_NTRIG=0
DOUBLE PRECISION::CH_TRIG_DT=0.0D0
INTEGER(8)::CH_TSTATE=20261229_8
INTEGER::CH_SOLUB=1,VT_NP=0,VT_NF=0,VT_NX=0
! (2026-12-22) CH_RELAX 1 (default): wall relaxation by a Maxwell shell inside elastic crust (Dragoni & Magnanensi 1989,
! as in Segall 2016): the shell is the connected rock at or above CH_TVE (C) around the body, CH_NU Poisson's ratio;
! 0: the whole wall relaxes (dP decays to 0 with tau = beta eta_w, the rule before). CH_CHECK_MODE 0 (default): rules
! every step; 1: every CH_CHECK_DT years; 2: at random, with probability dt/CH_CHECK_DT each step. CH_VMIN (m3): least
! melt volume (sum f dV) of a body for an eruption (0: none). A trigger outside a check or below CH_VMIN stalls.
! (2026-12-23) CH_TVE <= 0 (default): the shell edge is the temperature where the wall law's Maxwell time eta(T)/G
! equals CH_TMVE years (0: the time step); CH_TVE > 0: that temperature (C). Hot rock shared by several bodies goes to
! the nearest body (multi-source flood), so the shells partition it; CH_R21MAX > 0 caps R2/R1 (0: no cap beyond the
! depth cap). CH_TVE_USE: the edge temperature in use (C).
INTEGER::CH_RELAX=1,CH_CHECK_MODE=0
DOUBLE PRECISION::CH_TVE=0.0,CH_NU=0.25,CH_CHECK_DT=0.0,CH_VMIN=0.0,CH_TMVE=0.0,CH_R21MAX=0.0,CH_TVE_USE=0.0
INTEGER(8)::CH_RSTATE=20261222_8
DOUBLE PRECISION::VT_P1=0.0,VT_DP=1.0
DOUBLE PRECISION,ALLOCATABLE,DIMENSION(:,:,:)::VT_H,VT_C,VT_V
! PEX overpressure (Pa), CHW bulk water and CHC bulk CO2 (mass fractions), CHRHO mixture density at the last check (kg/m3; 0 unknown);
! CHPREV mobile at the last check, CHNEW placed by a sill this step. All move with the rock (shift.f90).
DOUBLE PRECISION,ALLOCATABLE,DIMENSION(:,:,:)::PEX,CHW,CHC,CHRHO
! CHSV (2026-12-22): the shell's creep volume of the body over its volume (Delta V_s / V); CH_HOT: flood-fill stamps
DOUBLE PRECISION,ALLOCATABLE,DIMENSION(:,:,:)::CHSV
INTEGER,ALLOCATABLE::CH_HOT(:,:,:)
LOGICAL,ALLOCATABLE,DIMENSION(:,:,:)::CHPREV,CHNEW
INTEGER,ALLOCATABLE::CH_LAB(:,:,:),CH_SHB(:,:,:),CH_FPB(:,:)
! localized thinning: strain weight per column (1/m, sums to 1 over the width), per-column row and Airy accumulators
DOUBLE PRECISION,ALLOCATABLE::TECT_GW(:,:),TECT_RC(:,:,:),TECT_SC(:,:)
INTEGER,ALLOCATABLE::TECT_NC(:,:,:)
! layer of each row in the far field (edge column of each side) at the start of the step: which rows move with a layer
INTEGER,ALLOCATABLE::TECT_BAND(:,:,:)
INTEGER,ALLOCATABLE,DIMENSION(:,:,:)::UCMARK
LOGICAL::TECT_ON=.FALSE.
INTEGER::TH_N=0,TECT_NH(3)=0,TECT_NV(3)=0,TECT_NA=0,TECT_NB=0
DOUBLE PRECISION,ALLOCATABLE::TH_T(:),TH_V(:,:)
DOUBLE PRECISION::TECT_OPEN(3)=0.0,TECT_ROWS(3)=0.0,TECT_SUB=0.0,TECT_CUM(3)=0.0
! base inflow: starting base gradient (C per row) and the asthenosphere temperature that caps it
DOUBLE PRECISION,ALLOCATABLE::TECT_G0(:,:)
DOUBLE PRECISION,PARAMETER::TECT_TASTH=1330.0
! (2026-12-24) crustal stress, stage 1 (stress.f90, DESIGN_stress.md). STRESS_MODE 0 off (default), 1 analytic.
! ST_TS tensile strength (Pa), ST_MUF friction coefficient, ST_NU Poisson's ratio; TRIGGER_MODE, DIKE_PATH,
! SILL_DEPTH_MODE, ST_SOURCE_DP (Pa), ST_SILL_ROT (deg): S2, S3 (dike paths, 2026-12-25); ST_LOADS must stay 0 for now.
! SIGT (Pa): tectonic stress beyond lithostatic, s_xx (compression positive), moving with the rock (shift.f90).
INTEGER::STRESS_MODE=0,TRIGGER_MODE=0,DIKE_PATH=0,SILL_DEPTH_MODE=0,ST_LOADS=0
DOUBLE PRECISION::ST_TS=10.0D6,ST_MUF=0.6,ST_NU=0.25,ST_SOURCE_DP=0.0,ST_SILL_ROT=20.0
DOUBLE PRECISION,ALLOCATABLE,DIMENSION(:,:,:)::SIGT
! (2026-12-25, S2) bodies as centers of dilatation: the list of the last chamber step (ST_B*) is used for the stress
! of the other bodies at a body; the list of this step (ST_N*) is built during chamber_step. Center (m: x, y up, z),
! radii R1 and R2 (m), cavity volume change dV_c = beta_c V dP + dV_s (m3). ST_SPT: wall sample directions.
INTEGER::ST_NB=0,ST_NBN=0
DOUBLE PRECISION,ALLOCATABLE::ST_BC(:,:),ST_BR1(:),ST_BR2(:),ST_BDV(:),ST_NC(:,:),ST_NR1(:),ST_NR2(:),ST_NDV(:)
! (2026-12-25) extent radius of each body (largest center-to-cell distance + half a cell), for the near-field guard
DOUBLE PRECISION,ALLOCATABLE::ST_BRB(:),ST_NRB(:)
DOUBLE PRECISION::ST_SPT(3,406)
LOGICAL::ERUPT_CLOSE=.TRUE.
INTEGER,ALLOCATABLE,DIMENSION(:,:)::EROOM_F_MAP,EROOM_R_MAP,EROOM_S_MAP,EROOM_DEP_MAP
DOUBLE PRECISION,ALLOCATABLE,DIMENSION(:,:)::DEP_ACC
INTEGER::EROOM_SIDE_LOST=0,EROOM_DEP_LOST=0
INTEGER::ROOM_TOP_OUT=0   ! (2026-12-30) rock cells pushed out through the grid top by the up room
INTEGER::ROOM_UP_LOST=0,ROOM_SIDE_LOST=0,ROOM_COL_SKIP=0   ! ROOM_COL_SKIP: sill columns whose crust is thinner than a sill
INTEGER,ALLOCATABLE,DIMENSION(:,:)::JSRF,JLOFF,JMOHO
! (2026-12-18) JMOHO(I,K) is the top of the mantle (material MANTLE_MAT) joined to the bottom of each column, found
! again after every move (update_surface); 0 if the column has no mantle left. The Moho moves with the material.
DOUBLE PRECISION,ALLOCATABLE,DIMENSION(:,:)::ZSRF
CONTAINS
! (2026-12-19) conductivity (W/m/K) of material rk_mat with melt fraction rk_f at temperature rk_t (C): the solid
! value (K_ROCK, or K0_MAT with the temperature law) and K_MELT mixed linearly by melt fraction
PURE DOUBLE PRECISION FUNCTION rock_conductivity(rk_mat,rk_f,rk_t)
INTEGER,INTENT(IN)::rk_mat
DOUBLE PRECISION,INTENT(IN)::rk_f,rk_t
DOUBLE PRECISION::rk_s,rk_k0,rk_tc,rk_w
IF (rk_mat==AIR_MAT) THEN
 rock_conductivity=1.0D0   ! placeholder: faces next to air use the rock value (face_kc)
 RETURN
END IF
IF (K_ROCK>0.0D0) THEN
 rk_s=K_ROCK
ELSE
 rk_k0=K0_MAT(MIN(MAX(rk_mat,0),99))
 rk_tc=MIN(MAX(rk_t,0.0D0),K_T_CAP)
 rk_s=rk_k0/(1.007D0+rk_tc*(0.0036D0-0.0072D0/rk_k0))
END IF
rk_w=MIN(MAX(rk_f,0.0D0),1.0D0)
rock_conductivity=(1.0D0-rk_w)*rk_s+rk_w*K_MELT
END FUNCTION rock_conductivity
! (2026-12-19) conductivity of the face between two cells: the harmonic mean (series conduction over two half cells)
PURE DOUBLE PRECISION FUNCTION face_k(fk_a,fk_b)
DOUBLE PRECISION,INTENT(IN)::fk_a,fk_b
face_k=2.0D0*fk_a*fk_b/(fk_a+fk_b)
END FUNCTION face_k
! (2026-12-19) face between a cell of material fm_a (conductivity fk_a) and one of fm_b: the harmonic mean, or the
! rock's own value next to air (the air cell only holds the surface temperature)
PURE DOUBLE PRECISION FUNCTION face_kc(fk_a,fm_a,fk_b,fm_b)
DOUBLE PRECISION,INTENT(IN)::fk_a,fk_b
INTEGER,INTENT(IN)::fm_a,fm_b
IF (fm_b==AIR_MAT) THEN
 face_kc=fk_a
ELSE IF (fm_a==AIR_MAT) THEN
 face_kc=fk_b
ELSE
 face_kc=2.0D0*fk_a*fk_b/(fk_a+fk_b)
END IF
END FUNCTION face_kc
END MODULE run
