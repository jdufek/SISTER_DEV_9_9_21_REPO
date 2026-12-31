!----------------------------------------------------------------------------!
! write_output: Periodic write-out of the 3-D fields
! Moved verbatim from Sisters_BIN_2.f90 lines 5753-6475 (commit 3a8d90d).
!----------------------------------------------------------------------------!
SUBROUTINE write_output
USE run
IMPLICIT NONE
IF (MELT_SNAP>0) THEN   ! (2026-12-26) melt snapshots, output only
 IF (MOD(ZZ,MELT_SNAP)==0) CALL melt_snapshot
END IF
!(2026-12-31) OUTPUT_TIER 1: the 3-D write-out only at the last step; 2: none
!if (mod(ZZ,FREQ_WRITEOUT)==0.0) then
if ((OUT_TIER==0 .AND. mod(ZZ,FREQ_WRITEOUT)==0) .OR. (OUT_TIER==1 .AND. ZZ==TIMESTEPS)) then
write(11) newA
write(111) MaterialSwitchReal
IF (SED_ON) write(987679) DBLE(SEDMARK)   ! (2026-12-20) sediment marker, file SEDIMENT
IF (CHAMBER_MODE==1) write(987690) PEX/1.0D6   ! (2026-12-21) overpressure (MPa), file CHAMBER_DP
IF (STRESS_MODE==1) CALL stress_output   ! (2026-12-24) STRESS_XX (MPa) and STRESS_PROFILE
!(2026-12-27) WRITEOUT_SET (INPUT, optional): 0 lean (default): TEMP, COMPOSITION, MELT_FRACTION and DENSITY (plus
!SEDIMENT, CHAMBER_DP and STRESS_XX above when those models are on), the fields the analyses read; the composition,
!zircon and 2-D fields are not computed (before, they were computed at every write-out and not written, ~37 s
!per write-out on the 38 M-cell grid). 1 full: every field below (as the compile-time WRITE_ALL_OUTPUT did).
IF (WO_SET==0) THEN
!$OMP PARALLEL DO PRIVATE(I,J,K)
DO K=1,BASE_Z
 DO J=1,BASE_Y
  DO I=1,BASE_X
   IF (MaterialSwitch(I,J,K)/=2 .AND. MaterialSwitch(I,J,K)/=MANTLE_MAT) THEN   ! as in the full branch below
    TOTAL_MELT(I,J,K)=MeltFracCrockN2(I,J,K)
   ELSE
    TOTAL_MELT(I,J,K)=MeltFracDikeN2(I,J,K)
   END IF
  END DO
 END DO
END DO
!$OMP END PARALLEL DO
write(211012) TOTAL_MELT
write(70010) DENSITY
K=BASE_Z/2
DO I=1,BASE_X
 DO J=1,BASE_Y
  MELT_TEMP_2D(I,J)=newA(I,J,K)
  MELT_FRAC_2D(I,J)=TOTAL_MELT(I,J,K)
 END DO
END DO
OPEN(700052,FILE='LATEST_TEMP')
write(700052,300) MELT_TEMP_2D
CLOSE(700052)
OPEN(700062,FILE='LATEST_MELT_FRACTION')
write(700062,300) MELT_FRAC_2D
CLOSE(700062)
I=BASE_X/2   ! center-column profile, as in the full branch (PROFILE_1D_FRAC needs the full fields)
K=BASE_Z/2
DO J=1,BASE_Y
write(4234777,801) ZSRF(I,K)-REAL(J)*deltaY,newA(I,J,K),density(I,J,K),POROSITY(I,J,K)
END DO
ELSE   ! WO_SET==1: full write-out (the original code)
!write(601,300) density
!write(602,300) cp
!write(603,300) k



DO I=1,BASE_X
 DO J=1,BASE_Y
  DO K=1,BASE_Z


  IF (MaterialSwitch(I,J,K)/=2 .AND. MaterialSwitch(I,J,K)/=MANTLE_MAT) Then     ! JOE
   MeltFracCrust(I,J,K)=MeltFracCrockN2(I,J,K)
   MeltFracMafic(I,J,K)=0.0
   TOTAL_MELT(I,J,K)=MeltFracCrockN2(I,J,K)
 ELSE IF (MaterialSwitch(I,J,K)==2 .OR. MaterialSwitch(I,J,K)==MANTLE_MAT) THEN
  MeltFracCrust(I,J,K)=0.0
  MeltFracMafic(I,J,K)=MeltFracDikeN2(I,J,K)
  TOTAL_MELT(I,J,K)=MeltFracDikeN2(I,J,K)
 END IF
 END DO
END DO
END DO





  !

! Dif = ZrDiffCalc(newA(I,J,K),MELT_H2O(I,J,K))
  ! V = ZrcV(Dif,Zr(1),Zr(2),Rd,s)
  ! W=V


!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!


!write(61,300) MeltFracMafic
!write(161,300) MeltFracCrust
!write(781,300) density


DO I=1,BASE_X
 DO J=1,BASE_Y
  DO K=1,BASE_Z






!11 is dacitic melt nominally
IF (MaterialSwitch(I,J,K)==11) Then 
!composition SiO2, Al2O3, CaO, Na2O, K2O 
x=MeltFracCrust(I,J,K)
! MELT_SIO2(I,J,K)=-3.57307E2*(x**5) + 9.04717E2*(x**4) - 7.50920E2*(x**3) + 2.05081E2*(x**2)- 1.22826E1*(x) + 7.13468E1

!Read in from look up table (PRESSURE and MELT FRACTION DEPENDENT)
PVAL=INT(PRESSURE(I,J,K)/(1000.0*1e5)) !Nearest kbar
!Limit
IF (PVAL<1) PVAL=1
IF (PVAL>10) PVAL=10

XVAL=INT(x/.05)
XVAL1=XVAL+1
IF (XVAL<1) XVAL=1
IF (XVAL>20) XVAL=20
IF (XVAL1<1) XVAL1=1
IF (XVAL1>20) XVAL1=20

!Include interpolation
MELT_DENSITY(I,J,K)=((.05*REAL(XVAL1)-x)/.05)*MELT_DENSITY_TABLE_11(PVAL,XVAL)+((x-.05*REAL(XVAL))/.05)*MELT_DENSITY_TABLE_11(PVAL,XVAL1)
SOLID_DENSITY(I,J,K)=((.05*REAL(XVAL1)-x)/.05)*SOLID_DENSITY_TABLE_11(PVAL,XVAL)+((x-.05*REAL(XVAL))/.05)*SOLID_DENSITY_TABLE_11(PVAL,XVAL1)

EX_WATER(I,J,K)=((.05*REAL(XVAL1)-x)/.05)*WATER_11(PVAL,XVAL)+((x-.05*REAL(XVAL))/.05)*WATER_11(PVAL,XVAL1)


MELT_SIO2(I,J,K)=((.05*REAL(XVAL1)-x)/.05)*OXIDE1_11(PVAL,XVAL)+((x-.05*REAL(XVAL))/.05)*OXIDE1_11(PVAL,XVAL1)
MELT_TIO2(I,J,K)=((.05*REAL(XVAL1)-x)/.05)*OXIDE2_11(PVAL,XVAL)+((x-.05*REAL(XVAL))/.05)*OXIDE2_11(PVAL,XVAL1)
MELT_AL2O3(I,J,K)=((.05*REAL(XVAL1)-x)/.05)*OXIDE3_11(PVAL,XVAL)+((x-.05*REAL(XVAL))/.05)*OXIDE3_11(PVAL,XVAL1)
MELT_CAO(I,J,K)=((.05*REAL(XVAL1)-x)/.05)*OXIDE11_11(PVAL,XVAL)+((x-.05*REAL(XVAL))/.05)*OXIDE11_11(PVAL,XVAL1)
MELT_NA2O(I,J,K)=((.05*REAL(XVAL1)-x)/.05)*OXIDE12_11(PVAL,XVAL)+((x-.05*REAL(XVAL))/.05)*OXIDE12_11(PVAL,XVAL1)
MELT_K2O(I,J,K)=((.05*REAL(XVAL1)-x)/.05)*OXIDE13_11(PVAL,XVAL)+((x-.05*REAL(XVAL))/.05)*OXIDE13_11(PVAL,XVAL1)
MELT_H2O(I,J,K)=((.05*REAL(XVAL1)-x)/.05)*OXIDE15_11(PVAL,XVAL)+((x-.05*REAL(XVAL))/.05)*OXIDE15_11(PVAL,XVAL1)


!MELT_SIO2(I,J,K)=-1.597E1*(x**3) + 1.939E1*(x**2) - 7.723E0*(x) + 7.510E+01
!MELT_TIO2(I,J,K)=(-3.2421E0)*(x**2) + (4.1305E0)*(x) + 3.0129E-2
!MELT_AL2O3(I,J,K)= 2.4193E2*(x**5) - 6.4111E2*(x**4) + 6.0231E2*(x**3) - 2.3064E2*(x**2) +3.4075E1*x + 1.0585E1
!MELT_CAO(I,J,K)= 1.8643E1*(x**4) - 3.5739E1*(x**3) + 2.0737E1*(x**2) - 7.4914E-1*(x) +2.6444E0
!MELT_NA2O(I,J,K)=-3.1672E2*(x**6) + 1.0460E3*(x**5) - 1.2975E3*(x**4) + 7.3268E2*(x**3) -1.7833E2*(x**2) + 1.7225E1*(x) + 9.5350E-1
!MELT_K2O(I,J,K)= 7.2120E1*(x**5) - 2.4321E2*(x**4) + 3.1251E2*(x**3) - 1.8403E2*(x**2) +4.1550E1*(x) + 3.3585E0
!MELT_H2O(I,J,K)=2.1773E2*(x**6) - 7.8801E2*(x**5) + 1.14056E3*(x**4) - 8.44526E2*(x**3) +3.40027E2*(x**2) - 7.31031E1*(x) + 8.9835E0

!density(I,J,K)=6.184E0*(x**3) + 5.891E1*(x**2) - 3.026E2*(x) + 2.739E3
IF (x>0.455) THEN
!(2026-12-27) the output routine no longer sets the model's density: these legacy formulas overwrote density for every
!rock type at each write-out, after update_properties, so the next step's heat solve used them instead of the MELTS
!densities (the write-out interval changed the physics). DENSITY now writes the density the model uses. Lines kept, commented.
!density(I,J,K)= 1000.*(1.022E-1*(x**2) + 7.226E-2*(x) + 2.019E0)
ELSE IF (x>0.0 .and. x<.455) THEN
!density(I,J,K)= 1000.*(1.3685E0*(x**2) - 5.5725E-1*(x) + 1.7798E0)
ELSE
!density(I,J,K)=2600.0
END IF


x=MELT_SIO2(I,J,K)
xx=MeltFracCrust(I,J,K)
IF (x<52.0) x=52.0
IF (x>80.0) x=80.0
!MELT_ZR(I,J,K)=-4.723E-2*(x**3) + 8.282E0*(x**2) - 4.722E2*(x) + 8.907E3+(1.0-xx)*27.4
MELT_ZR(I,J,K)=9.88*(x) - 403.+(1.-xx)*27.4
END IF


!6 Is crustal melt of neovolcanic material in the shallow crust
IF (MaterialSwitch(I,J,K)==6) Then
!composition SiO2, Al2O3, CaO, Na2O, K2O 
x=MeltFracCrust(I,J,K)

!Read in from look up table (PRESSURE and MELT FRACTION DEPENDENT)
PVAL=INT(PRESSURE(I,J,K)/(1000.0*1e5)) !Nearest kbar
!Limit
IF (PVAL<1) PVAL=1
IF (PVAL>10) PVAL=10

XVAL=INT(x/.05)
XVAL1=XVAL+1
IF (XVAL<1) XVAL=1
IF (XVAL>20) XVAL=20
IF (XVAL1<1) XVAL1=1
IF (XVAL1>20) XVAL1=20

!Include interpolation
MELT_DENSITY(I,J,K)=((.05*REAL(XVAL1)-x)/.05)*MELT_DENSITY_TABLE_6(PVAL,XVAL)+((x-.05*REAL(XVAL))/.05)*MELT_DENSITY_TABLE_6(PVAL,XVAL1)
SOLID_DENSITY(I,J,K)=((.05*REAL(XVAL1)-x)/.05)*SOLID_DENSITY_TABLE_6(PVAL,XVAL)+((x-.05*REAL(XVAL))/.05)*SOLID_DENSITY_TABLE_6(PVAL,XVAL1)

EX_WATER(I,J,K)=((.05*REAL(XVAL1)-x)/.05)*WATER_6(PVAL,XVAL)+((x-.05*REAL(XVAL))/.05)*WATER_6(PVAL,XVAL1)

MELT_SIO2(I,J,K)=((.05*REAL(XVAL1)-x)/.05)*OXIDE1_6(PVAL,XVAL)+((x-.05*REAL(XVAL))/.05)*OXIDE1_6(PVAL,XVAL1)
MELT_TIO2(I,J,K)=((.05*REAL(XVAL1)-x)/.05)*OXIDE2_6(PVAL,XVAL)+((x-.05*REAL(XVAL))/.05)*OXIDE2_6(PVAL,XVAL1)
MELT_AL2O3(I,J,K)=((.05*REAL(XVAL1)-x)/.05)*OXIDE3_6(PVAL,XVAL)+((x-.05*REAL(XVAL))/.05)*OXIDE3_6(PVAL,XVAL1)
MELT_CAO(I,J,K)=((.05*REAL(XVAL1)-x)/.05)*OXIDE11_6(PVAL,XVAL)+((x-.05*REAL(XVAL))/.05)*OXIDE11_6(PVAL,XVAL1)
MELT_NA2O(I,J,K)=((.05*REAL(XVAL1)-x)/.05)*OXIDE12_6(PVAL,XVAL)+((x-.05*REAL(XVAL))/.05)*OXIDE12_6(PVAL,XVAL1)
MELT_K2O(I,J,K)=((.05*REAL(XVAL1)-x)/.05)*OXIDE13_6(PVAL,XVAL)+((x-.05*REAL(XVAL))/.05)*OXIDE13_6(PVAL,XVAL1)
MELT_H2O(I,J,K)=((.05*REAL(XVAL1)-x)/.05)*OXIDE15_6(PVAL,XVAL)+((x-.05*REAL(XVAL))/.05)*OXIDE15_6(PVAL,XVAL1)




!MELT_SIO2(I,J,K)= -1.0598E2*(x**4) + 2.7891E2*(x**3) - 2.4133E2*(x**2) + 6.2648E1*(x) +6.6716E1
!MELT_TIO2(I,J,K)= (3.3560E0)*(x**3) - (7.6815E0)*(x**2) + (4.1863E0)*(x) + 1.0638E0
!MELT_AL2O3(I,J,K)= -1.6000E1*(x**3) + 3.0765E1*(x**2) - 1.0853E1*(x) + 1.2739E1
!MELT_CAO(I,J,K)= 3.417E0*(x**3) - 3.758E0*(x**2) + 1.901E0*(x) + 3.937E0
!MELT_NA2O(I,J,K)=-1.651E2*(x**6) + 5.168E2*(x**5) - 5.925E2*(x**4) + 2.915E2*(x**3) -5.203E1*(x**2) + 4.473E0*(x) + 1.048E0
!MELT_K2O(I,J,K)= 3.809E0*(x**2) - 9.230E0*(x) + 7.709E0
!MELT_H2O(I,J,K)=.01
!density(I,J,K)=(1.0-POROSITY(I,J,K))*(1000.0*(3.679E2*(x**2) - 2.565E-1*(x) + 2.443E0))+(1000.0*POROSITY(I,J,K))
MELT_ZR(I,J,K)=183.0+(1-x)*7.2
END IF

!5 Is crustal melt of metavolcanic material in the mid crust
IF (MaterialSwitch(I,J,K)==5) Then
!composition SiO2, Al2O3, CaO, Na2O, K2O 
x=MeltFracCrust(I,J,K)


!Read in from look up table (PRESSURE and MELT FRACTION DEPENDENT)
PVAL=INT(PRESSURE(I,J,K)/(1000.0*1e5)) !Nearest kbar
!Limit
IF (PVAL<1) PVAL=1
IF (PVAL>10) PVAL=10

XVAL=INT(x/.05)
XVAL1=XVAL+1
IF (XVAL<1) XVAL=1
IF (XVAL>20) XVAL=20
IF (XVAL1<1) XVAL1=1
IF (XVAL1>20) XVAL1=20

!Include interpolation
MELT_DENSITY(I,J,K)=((.05*REAL(XVAL1)-x)/.05)*MELT_DENSITY_TABLE_5(PVAL,XVAL)+((x-.05*REAL(XVAL))/.05)*MELT_DENSITY_TABLE_5(PVAL,XVAL1)
SOLID_DENSITY(I,J,K)=((.05*REAL(XVAL1)-x)/.05)*SOLID_DENSITY_TABLE_5(PVAL,XVAL)+((x-.05*REAL(XVAL))/.05)*SOLID_DENSITY_TABLE_5(PVAL,XVAL1)

EX_WATER(I,J,K)=((.05*REAL(XVAL1)-x)/.05)*WATER_5(PVAL,XVAL)+((x-.05*REAL(XVAL))/.05)*WATER_5(PVAL,XVAL1)

MELT_SIO2(I,J,K)=((.05*REAL(XVAL1)-x)/.05)*OXIDE1_5(PVAL,XVAL)+((x-.05*REAL(XVAL))/.05)*OXIDE1_5(PVAL,XVAL1)
MELT_TIO2(I,J,K)=((.05*REAL(XVAL1)-x)/.05)*OXIDE2_5(PVAL,XVAL)+((x-.05*REAL(XVAL))/.05)*OXIDE2_5(PVAL,XVAL1)
MELT_AL2O3(I,J,K)=((.05*REAL(XVAL1)-x)/.05)*OXIDE3_5(PVAL,XVAL)+((x-.05*REAL(XVAL))/.05)*OXIDE3_5(PVAL,XVAL1)
MELT_CAO(I,J,K)=((.05*REAL(XVAL1)-x)/.05)*OXIDE11_5(PVAL,XVAL)+((x-.05*REAL(XVAL))/.05)*OXIDE11_5(PVAL,XVAL1)
MELT_NA2O(I,J,K)=((.05*REAL(XVAL1)-x)/.05)*OXIDE12_5(PVAL,XVAL)+((x-.05*REAL(XVAL))/.05)*OXIDE12_5(PVAL,XVAL1)
MELT_K2O(I,J,K)=((.05*REAL(XVAL1)-x)/.05)*OXIDE13_5(PVAL,XVAL)+((x-.05*REAL(XVAL))/.05)*OXIDE13_5(PVAL,XVAL1)
MELT_H2O(I,J,K)=((.05*REAL(XVAL1)-x)/.05)*OXIDE15_5(PVAL,XVAL)+((x-.05*REAL(XVAL))/.05)*OXIDE15_5(PVAL,XVAL1)



!MELT_SIO2(I,J,K)= 3.1849E1*(x**4) - 5.6142E1*(x**3) + 9.3723E0*(x**2) + 1.6973E1*x +6.5233E1
!MELT_TIO2(I,J,K)= (4.836E0)*(x**3) - (9.060E0)*(x**2) + (4.167E0)*(x) + (7.673E-1)
!MELT_AL2O3(I,J,K)= 5.6028E1*(x**4) - 1.3797E2*(x**3) + 1.3548E2*(x**2) - 6.0783E1*(x) +2.4639E1
!MELT_CAO(I,J,K)= -1.3987E1*(x**4) + 3.6531E1*(x**3) - 3.0199E1*(x**2) + 9.6460E0*(x) +1.1147E0
!MELT_NA2O(I,J,K)= 1.4855E-1*(x**3) + 1.1277E0*(x**2) + 2.7080E0*(x) + 1.7834E-1
!MELT_K2O(I,J,K)= -2.9663E1*(x**4) + 7.6790E1*(x**3) - 6.7135E1*(x**2) + 1.7774E1*(x) +5.4519E0
!MELT_H2O(I,J,K)=.01
!density(I,J,K)=(1.0-POROSITY(I,J,K))*(1000.0*(1.607E-2*(x**2) - 2.10E-1*(x) + 2.540E0))+(1000.0*POROSITY(I,J,K))
MELT_ZR(I,J,K)=157.+(1-x)*18.1
END IF


!4 Is subvolcanic plutons
IF (MaterialSwitch(I,J,K)==4) Then
!composition SiO2, Al2O3, CaO, Na2O, K2O 
x=MeltFracCrust(I,J,K)

!Read in from look up table (PRESSURE and MELT FRACTION DEPENDENT)
PVAL=INT(PRESSURE(I,J,K)/(1000.0*1e5)) !Nearest kbar
!Limit
IF (PVAL<1) PVAL=1
IF (PVAL>10) PVAL=10

XVAL=INT(x/.05)
XVAL1=XVAL+1
IF (XVAL<1) XVAL=1
IF (XVAL>20) XVAL=20
IF (XVAL1<1) XVAL1=1
IF (XVAL1>20) XVAL1=20

!Include interpolation
MELT_DENSITY(I,J,K)=((.05*REAL(XVAL1)-x)/.05)*MELT_DENSITY_TABLE_4(PVAL,XVAL)+((x-.05*REAL(XVAL))/.05)*MELT_DENSITY_TABLE_4(PVAL,XVAL1)
SOLID_DENSITY(I,J,K)=((.05*REAL(XVAL1)-x)/.05)*SOLID_DENSITY_TABLE_4(PVAL,XVAL)+((x-.05*REAL(XVAL))/.05)*SOLID_DENSITY_TABLE_4(PVAL,XVAL1)


EX_WATER(I,J,K)=((.05*REAL(XVAL1)-x)/.05)*WATER_4(PVAL,XVAL)+((x-.05*REAL(XVAL))/.05)*WATER_4(PVAL,XVAL1)

MELT_SIO2(I,J,K)=((.05*REAL(XVAL1)-x)/.05)*OXIDE1_4(PVAL,XVAL)+((x-.05*REAL(XVAL))/.05)*OXIDE1_4(PVAL,XVAL1)
MELT_TIO2(I,J,K)=((.05*REAL(XVAL1)-x)/.05)*OXIDE2_4(PVAL,XVAL)+((x-.05*REAL(XVAL))/.05)*OXIDE2_4(PVAL,XVAL1)
MELT_AL2O3(I,J,K)=((.05*REAL(XVAL1)-x)/.05)*OXIDE3_4(PVAL,XVAL)+((x-.05*REAL(XVAL))/.05)*OXIDE3_4(PVAL,XVAL1)
MELT_CAO(I,J,K)=((.05*REAL(XVAL1)-x)/.05)*OXIDE11_4(PVAL,XVAL)+((x-.05*REAL(XVAL))/.05)*OXIDE11_4(PVAL,XVAL1)
MELT_NA2O(I,J,K)=((.05*REAL(XVAL1)-x)/.05)*OXIDE12_4(PVAL,XVAL)+((x-.05*REAL(XVAL))/.05)*OXIDE12_4(PVAL,XVAL1)
MELT_K2O(I,J,K)=((.05*REAL(XVAL1)-x)/.05)*OXIDE13_4(PVAL,XVAL)+((x-.05*REAL(XVAL))/.05)*OXIDE13_4(PVAL,XVAL1)
MELT_H2O(I,J,K)=((.05*REAL(XVAL1)-x)/.05)*OXIDE15_4(PVAL,XVAL)+((x-.05*REAL(XVAL))/.05)*OXIDE15_4(PVAL,XVAL1)



! MELT_SIO2(I,J,K)= 8.03476E1*(x**4) - 2.14462E2*(x**3) + 1.96142E2*(x**2) - 6.63058E1*x+ 5.45678E1
!MELT_TIO2(I,J,K)=(5.119E0)*(x**3) - (8.238E0)*(x**2) + (1.762E0)*x + 2.334E0
!MELT_AL2O3(I,J,K)=3.88433E1*(x**4) - 9.29831E1*(x**3) + 7.84985E1*(x**2) - 2.44231E1*x +1.85582E1
!MELT_CAO(I,J,K)= -1.45231E2*(x**6) + 4.94280E2*(x**5) - 6.45440E2*(x**4) + 3.99197E2*(x**3)- 1.17465E2*(x**2) + 1.91820E1*x + 5.33649E0
!MELT_NA2O(I,J,K)= 6.91042E1*(x**5) - 1.93472E2*(x**4) + 2.01393E2*(x**3) - 9.51958E1*(x**2)+ 1.77102E1*x + 3.80689E0
!MELT_K2O(I,J,K)= -1.05442E2*(x**5) + 3.03724E2*(x**4) - 3.29817E2*(x**3) + 1.69161E2*(x**2)- 4.29081E1*(x) + 5.71695E0
!MELT_H2O(I,J,K)=.01
!density(I,J,K)=(1.0-POROSITY(I,J,K))*(1000.*(-2.355E-2*(x**2) - 1.949E-1*(x) + 2.650E0))+(1000.0*POROSITY(I,J,K))
MELT_ZR(I,J,K)=35.+(1-x)*12.1
END IF

!3 Is  lC basement plutons
IF (MaterialSwitch(I,J,K)==3) Then
!composition SiO2, Al2O3, CaO, Na2O, K2O 
x=MeltFracCrust(I,J,K)

!Read in from look up table (PRESSURE and MELT FRACTION DEPENDENT)
PVAL=INT(PRESSURE(I,J,K)/(1000.0*1e5)) !Nearest kbar
!Limit
IF (PVAL<1) PVAL=1
IF (PVAL>10) PVAL=10

XVAL=INT(x/.05)
XVAL1=XVAL+1
IF (XVAL<1) XVAL=1
IF (XVAL>20) XVAL=20
IF (XVAL1<1) XVAL1=1
IF (XVAL1>20) XVAL1=20

!Include interpolation
MELT_DENSITY(I,J,K)=((.05*REAL(XVAL1)-x)/.05)*MELT_DENSITY_TABLE_3(PVAL,XVAL)+((x-.05*REAL(XVAL))/.05)*MELT_DENSITY_TABLE_3(PVAL,XVAL1)
SOLID_DENSITY(I,J,K)=((.05*REAL(XVAL1)-x)/.05)*SOLID_DENSITY_TABLE_3(PVAL,XVAL)+((x-.05*REAL(XVAL))/.05)*SOLID_DENSITY_TABLE_3(PVAL,XVAL1)

EX_WATER(I,J,K)=((.05*REAL(XVAL1)-x)/.05)*WATER_3(PVAL,XVAL)+((x-.05*REAL(XVAL))/.05)*WATER_3(PVAL,XVAL1)

MELT_SIO2(I,J,K)=((.05*REAL(XVAL1)-x)/.05)*OXIDE1_3(PVAL,XVAL)+((x-.05*REAL(XVAL))/.05)*OXIDE1_3(PVAL,XVAL1)
MELT_TIO2(I,J,K)=((.05*REAL(XVAL1)-x)/.05)*OXIDE2_3(PVAL,XVAL)+((x-.05*REAL(XVAL))/.05)*OXIDE2_3(PVAL,XVAL1)
MELT_AL2O3(I,J,K)=((.05*REAL(XVAL1)-x)/.05)*OXIDE3_3(PVAL,XVAL)+((x-.05*REAL(XVAL))/.05)*OXIDE3_3(PVAL,XVAL1)
MELT_CAO(I,J,K)=((.05*REAL(XVAL1)-x)/.05)*OXIDE11_3(PVAL,XVAL)+((x-.05*REAL(XVAL))/.05)*OXIDE11_3(PVAL,XVAL1)
MELT_NA2O(I,J,K)=((.05*REAL(XVAL1)-x)/.05)*OXIDE12_3(PVAL,XVAL)+((x-.05*REAL(XVAL))/.05)*OXIDE12_3(PVAL,XVAL1)
MELT_K2O(I,J,K)=((.05*REAL(XVAL1)-x)/.05)*OXIDE13_3(PVAL,XVAL)+((x-.05*REAL(XVAL))/.05)*OXIDE13_3(PVAL,XVAL1)
MELT_H2O(I,J,K)=((.05*REAL(XVAL1)-x)/.05)*OXIDE15_3(PVAL,XVAL)+((x-.05*REAL(XVAL))/.05)*OXIDE15_3(PVAL,XVAL1)





! MELT_SIO2(I,J,K)=-1.0455E2*(x**4) + 2.1202E2*(x**3) - 1.2396E2*(x**2) + 4.1144E0*(x) +6.4843E1 
!MELT_TIO2(I,J,K)=(-2.5694E0)*(x**3) + (8.9375E0)*(x**2) - (1.0014E1)*(x) + 4.5297E0
!MELT_AL2O3(I,J,K)=5.7829E1*(x**4) - 1.2997E2*(x**3) + 7.6751E1*(x**2) - 4.0202E0*(x) +1.6396E1
!MELT_CAO(I,J,K)= -3.9345E1*(x**4) + 8.9761E1*(x**3) - 6.8531E1*(x**2) + 2.5043E1*(x) +2.9658E0
!MELT_NA2O(I,J,K)= 1.8908E1*(x**4) - 3.7544E1*(x**3) + 1.6484E1*(x**2) + 3.5347E0*(x) +1.3152E0
!MELT_K2O(I,J,K)= 2.7898E1*(x**4) - 7.1970E1*(x**3) + 6.7849E1*(x**2) - 2.9151E1*(x) +6.0633E0
!MELT_H2O(I,J,K)=.01
!density(I,J,K)=1000.0*(4.257E-1*(x**4) - 1.921E0*(x**3) + 2.209E0*(x**2) - 1.095E0*(x) + 3.135E0)
MELT_ZR(I,J,K)=151.+(1-x)*12.4
END IF


!1 Is lower crust
IF (MaterialSwitch(I,J,K)==1) Then
!composition SiO2, Al2O3, CaO, Na2O, K2O 
x=MeltFracCrust(I,J,K)

!Read in from look up table (PRESSURE and MELT FRACTION DEPENDENT)
PVAL=INT(PRESSURE(I,J,K)/(1000.0*1e5)) !Nearest kbar
!Limit
IF (PVAL<1) PVAL=1
IF (PVAL>10) PVAL=10

XVAL=INT(x/.05)
XVAL1=XVAL+1
IF (XVAL<1) XVAL=1
IF (XVAL>20) XVAL=20
IF (XVAL1<1) XVAL1=1
IF (XVAL1>20) XVAL1=20

!Include interpolation
MELT_DENSITY(I,J,K)=((.05*REAL(XVAL1)-x)/.05)*MELT_DENSITY_TABLE_1(PVAL,XVAL)+((x-.05*REAL(XVAL))/.05)*MELT_DENSITY_TABLE_1(PVAL,XVAL1)
SOLID_DENSITY(I,J,K)=((.05*REAL(XVAL1)-x)/.05)*SOLID_DENSITY_TABLE_1(PVAL,XVAL)+((x-.05*REAL(XVAL))/.05)*SOLID_DENSITY_TABLE_1(PVAL,XVAL1)

EX_WATER(I,J,K)=((.05*REAL(XVAL1)-x)/.05)*WATER_1(PVAL,XVAL)+((x-.05*REAL(XVAL))/.05)*WATER_1(PVAL,XVAL1)

MELT_SIO2(I,J,K)=((.05*REAL(XVAL1)-x)/.05)*OXIDE1_1(PVAL,XVAL)+((x-.05*REAL(XVAL))/.05)*OXIDE1_1(PVAL,XVAL1)
MELT_TIO2(I,J,K)=((.05*REAL(XVAL1)-x)/.05)*OXIDE2_1(PVAL,XVAL)+((x-.05*REAL(XVAL))/.05)*OXIDE2_1(PVAL,XVAL1)
MELT_AL2O3(I,J,K)=((.05*REAL(XVAL1)-x)/.05)*OXIDE3_1(PVAL,XVAL)+((x-.05*REAL(XVAL))/.05)*OXIDE3_1(PVAL,XVAL1)
MELT_CAO(I,J,K)=((.05*REAL(XVAL1)-x)/.05)*OXIDE11_1(PVAL,XVAL)+((x-.05*REAL(XVAL))/.05)*OXIDE11_1(PVAL,XVAL1)
MELT_NA2O(I,J,K)=((.05*REAL(XVAL1)-x)/.05)*OXIDE12_1(PVAL,XVAL)+((x-.05*REAL(XVAL))/.05)*OXIDE12_1(PVAL,XVAL1)
MELT_K2O(I,J,K)=((.05*REAL(XVAL1)-x)/.05)*OXIDE13_1(PVAL,XVAL)+((x-.05*REAL(XVAL))/.05)*OXIDE13_1(PVAL,XVAL1)
MELT_H2O(I,J,K)=((.05*REAL(XVAL1)-x)/.05)*OXIDE15_1(PVAL,XVAL)+((x-.05*REAL(XVAL))/.05)*OXIDE15_1(PVAL,XVAL1)



!MELT_SIO2(I,J,K)=-2.9015E1*(x**4)+ 1.3815E2*(x**3) - 1.6781E2*(x**2) + 4.9394E1*(x) +6.3003E1 
!MELT_TIO2(I,J,K)=(-7.0092E0)*(x**3) + (1.5678E1)*(x**2) - (1.2393E1)*(x) + 4.4906E0
!MELT_AL2O3(I,J,K)=1.8508E1*(x**4) - 7.3557E1*(x**3) + 7.0523E1*(x**2) - 1.5413E1*(x) +1.6589E1
!MELT_CAO(I,J,K)=-3.9742E1*(x**4) + 7.1276E1*(x**3) - 3.7553E1*(x**2) + 1.2519E1*(x) +3.1230E0
!MELT_NA2O(I,J,K)= 1.9422E1*(x**4) - 2.6906E1*(x**3) - 2.4545E0*(x**2) + 1.1034E1*(x) +1.7173E0
!MELT_K2O(I,J,K)= 2.5804E1*(x**4) - 6.6999E1*(x**3) + 6.4173E1*(x**2) - 2.8456E1*(x) +6.1668E0
!MELT_H2O(I,J,K)=.01
!density(I,J,K)=1000.0*(-3.107E0*(x**5) + 1.093E1*(x**4) - 1.288E1*(x**3) + 5.658E0*(x**2) - 9.759E-1*(x) + 3.174E0)
MELT_ZR(I,J,K)=68.+(1-x)*4.5
END IF



!2 Is mantle derived intrusions
IF (MaterialSwitch(I,J,K)==2 .OR. MaterialSwitch(I,J,K)==MANTLE_MAT) Then
!composition SiO2, Al2O3, CaO, Na2O, K2O 
x=MeltFracMafic(I,J,K)

!Read in from look up table (PRESSURE and MELT FRACTION DEPENDENT)
PVAL=INT(PRESSURE(I,J,K)/(1000.0*1e5)) !Nearest kbar
!Limit
IF (PVAL<1) PVAL=1
IF (PVAL>10) PVAL=10

XVAL=INT(x/.05)
XVAL1=XVAL+1
IF (XVAL<1) XVAL=1
IF (XVAL>20) XVAL=20
IF (XVAL1<1) XVAL1=1
IF (XVAL1>20) XVAL1=20

!Include interpolation
MELT_DENSITY(I,J,K)=((.05*REAL(XVAL1)-x)/.05)*MELT_DENSITY_TABLE_2(PVAL,XVAL)+((x-.05*REAL(XVAL))/.05)*MELT_DENSITY_TABLE_2(PVAL,XVAL1)
SOLID_DENSITY(I,J,K)=((.05*REAL(XVAL1)-x)/.05)*SOLID_DENSITY_TABLE_2(PVAL,XVAL)+((x-.05*REAL(XVAL))/.05)*SOLID_DENSITY_TABLE_2(PVAL,XVAL1)

EX_WATER(I,J,K)=((.05*REAL(XVAL1)-x)/.05)*WATER_2(PVAL,XVAL)+((x-.05*REAL(XVAL))/.05)*WATER_2(PVAL,XVAL1)
MELT_SIO2(I,J,K)=((.05*REAL(XVAL1)-x)/.05)*OXIDE1_2(PVAL,XVAL)+((x-.05*REAL(XVAL))/.05)*OXIDE1_2(PVAL,XVAL1)
MELT_TIO2(I,J,K)=((.05*REAL(XVAL1)-x)/.05)*OXIDE2_2(PVAL,XVAL)+((x-.05*REAL(XVAL))/.05)*OXIDE2_2(PVAL,XVAL1)
MELT_AL2O3(I,J,K)=((.05*REAL(XVAL1)-x)/.05)*OXIDE3_2(PVAL,XVAL)+((x-.05*REAL(XVAL))/.05)*OXIDE3_2(PVAL,XVAL1)
MELT_CAO(I,J,K)=((.05*REAL(XVAL1)-x)/.05)*OXIDE11_2(PVAL,XVAL)+((x-.05*REAL(XVAL))/.05)*OXIDE11_2(PVAL,XVAL1)
MELT_NA2O(I,J,K)=((.05*REAL(XVAL1)-x)/.05)*OXIDE12_2(PVAL,XVAL)+((x-.05*REAL(XVAL))/.05)*OXIDE12_2(PVAL,XVAL1)
MELT_K2O(I,J,K)=((.05*REAL(XVAL1)-x)/.05)*OXIDE13_2(PVAL,XVAL)+((x-.05*REAL(XVAL))/.05)*OXIDE13_2(PVAL,XVAL1)
MELT_H2O(I,J,K)=((.05*REAL(XVAL1)-x)/.05)*OXIDE15_2(PVAL,XVAL)+((x-.05*REAL(XVAL))/.05)*OXIDE15_2(PVAL,XVAL1)


! MELT_SIO2(I,J,K)=-1.1230E2*(x**4) + 3.1314E2*(x**3) - 2.9241E2*(x**2) + 9.3832E1*(x) +4.6147E1
!MELT_SIO2(I,J,K)=6.8174E1*(x**4) - 1.1230E2*(x**3) + 5.5365E1*(x**2) - 2.0546E1*(x) + 5.8552E1
!MELT_TIO2(I,J,K)=(-5.66313E0)*(x**3) + (6.44818E0)*(x**2) - (2.04627E-1)*(x) +1.00000E-1
!MELT_AL2O3(I,J,K)=-1.5512E1*(x**3) + 1.4350E1*(x**2) - 6.0533E0*(x) + 2.4745E1
!MELT_CAO(I,J,K)= -1.5893E1*(x**4) + 2.5235E1*(x**3) - 1.0917E1*(x**2) + 1.1121E1*(x) +1.6829E0
!MELT_NA2O(I,J,K)= -3.6120E1*(x**4) + 9.5147E1*(x**3) - 8.7389E1*(x**2) + 2.8420E1*(x) +2.3545E0
!MELT_K2O(I,J,K)= 7.2262E0*(x**4) - 2.1008E1*(x**3) + 2.3068E1*(x**2) - 1.1954E1*(x) +2.9731E0
!MELT_H2O(I,J,K)=-3.5363E1*(x**5) + 1.0582E2*(x**4) - 1.2104E2*(x**3) + 6.6449E1*(x**2) - 1.8057E1*(x) + 4.2521E0
!density(I,J,K)= 1000.*( 2.187E0*(x**4) - 4.564E0*(x**3) + 2.898E0*(x**2) - 9.230E-1*(x) +3.229E0)
MELT_ZR(I,J,K)=100.0+(1.0-x)*20.5
END IF



!Set solid fraction based on differences from melt_fraction and ex_water
IF (MaterialSwitch(I,J,K)==2 .OR. MaterialSwitch(I,J,K)==MANTLE_MAT) Then
   x=MeltFracMafic(I,J,K)
ELSE
   x=MeltFracCrust(I,J,K)
END IF

SOLID_FRACTION(I,J,K)=1.0-x-EX_WATER(I,J,K)

IF (SOLID_FRACTION(I,J,K)>1.0) SOLID_FRACTION(I,J,K)=1.0
IF (SOLID_FRACTION(I,J,K)<0.0) SOLID_FRACTION(I,J,K)=0.0



IF ((MeltFracCrust(I,J,K)+MeltFracMafic(I,J,K))<.001) THEN
 MELT_SIO2(I,J,K)= 0.0
 MELT_AL2O3(I,J,K)= 0.0
 MELT_CAO(I,J,K)= 0.0
 MELT_NA2O(I,J,K)= 0.0
 MELT_K2O(I,J,K)= 0.0
 MELT_H2O(I,J,K)=0.0
 MELT_TIO2(I,J,K)=0.0
END IF

END DO
 END DO
END DO

I=BASE_X/2
K=BASE_Z/2
DO J=100,BASE_Y
IF (MeltFracCrust(I,J,K)>0.0) THEN
write(100001,*) ZZ,MeltFracCrust(I,J,K),MELT_SIO2(I,J,K)
write(100002,*) ZZ,MeltFracCrust(I,J,K),MELT_TIO2(I,J,K)
write(100003,*) ZZ,MeltFracCrust(I,J,K),MELT_AL2O3(I,J,K)
write(100004,*) ZZ,MeltFracCrust(I,J,K),MELT_CAO(I,J,K)
write(100004,*) ZZ,MeltFracCrust(I,J,K),MELT_DENSITY(I,J,K)


END IF
END DO






!Porosity/temp check
!I=BASE_X/2
!K=BASE_Z/2
!write(4234777,*) 'TIME: ',ZZ
!write(4234777,*) 'J Density POROSITY'
!DO J=1,BASE_Y
!write(4234777,*) J,density(I,J,K),POROSITY(I,J,K)
!END DO

!Porosity/temp check
I=BASE_X/2
K=BASE_Z/2
!write(4234777,*) 'ZZ=0'
!write(4234777,*) 'J TEMP DENSITY POROSITY'
DO J=1,BASE_Y
write(4234777,801) ZSRF(I,K)-REAL(J)*deltaY,newA(I,J,K),density(I,J,K),POROSITY(I,J,K)
write(4234778,801) ZSRF(I,K)-REAL(J)*deltaY,TOTAL_MELT(I,J,K),SOLID_FRACTION(I,J,K),EX_WATER(I,J,K)
END DO




!Calculat Volume Change
!Volume change protocol

DO I=1,BASE_X
 DO J=1,BASE_Y
  DO K=1,BASE_Z
   VOLUMECHANGE(I,J,K)=(DENSITYOLD(I,J,K)*((1./DENSITYOLD(I,J,K))-(1./DENSITY(I,J,K))))/DeltaTime
!Change in volume / volume time
DENSITYOLD(I,J,K)=DENSITY(I,J,K)

!Calculate equivalent pressure changes
IF (MaterialSwitch(I,J,K)==2 .OR. MaterialSwitch(I,J,K)==MANTLE_MAT) Then
x=MeltFracMafic(I,J,K)
ELSE
x=MeltFracCrust(I,J,K)
END IF

COMPRESS(I,J,K)=(4.18148895E-16)*(x**2)-(2.66604765E-15)*x - 7.69108638E-16

PRESSURECHANGE(I,J,K)=VOLUMECHANGE(I,J,K)/COMPRESS(I,J,K)  !Units of Pa/m^3s

if (x>.24) then
 MU(I,J,K)= ((1.505874E1)*(x**2) - (2.810814E1)*(x) + 1.659834E1)
else
MU(I,J,K)=20.
end if



 END DO
END DO
END DO






!Calculate static pressure

DO I=1,BASE_X
 DO K=1,BASE_Z
  DO J=1,BASE_Y
  

SUM=0.0
  DO JJ=J,JSRF(I,K)   ! rock rows only; was BASE_Y, which added the air rows (2026-12-18)
    SUM=SUM+DENSITY(I,JJ,K)*DY
  END DO
    PRESSURE(I,J,K)=SUM*9.81
  END DO
 END DO
END DO



!!!!!!!!!!!Module for Zr !!!!!

DO I=1,BASE_X
 DO J=1,BASE_Y
  DO K=1,BASE_Z
Zrsat(I,J,K)=0.0

!Set up a test for first K nodes
!IF (K>0 .and. K<10) THEN
!TOTAL_MELT(I,J,K)=0.75
!newA(I,J,K)=899.
!MELT_SIO2(I,J,K)=69.06
!MELT_AL2O3(I,J,K)=13.76
!MELT_CAO(I,J,K)=2.12
!MELT_NA2O(I,J,K)=4.44
!MELT_K2O(I,J,K)=3.79
!MELT_H2O(I,J,K)=4.05
!END IF

   IF(TOTAL_MELT(I,J,K)>0.001 .and. MELT_SIO2(I,J,K)>55.0) THEN
  
     ! Zircon saturation after Boehnke et al. (2013, Chem. Geol. 351, 324-334), 2026-12-11:
     !   ln D = 10108/T(K) + 1.16 (M - 1) - 1.48,   Zr_sat(melt, ppm) = Zr(zircon) / D
     !   M = (Na + K + 2 Ca) / (Al * Si), cation fractions of the anhydrous melt.
     ! The model carries SiO2, TiO2, Al2O3, CaO, Na2O and K2O in the melt (no FeO, MgO),
     ! so the cation fractions are normalized over those six.
     ZrCat(1)=MELT_SIO2(I,J,K)/ZrMw(1)*ZrNcat(1)
     ZrCat(2)=MELT_TIO2(I,J,K)/ZrMw(2)*ZrNcat(2)
     ZrCat(3)=MELT_AL2O3(I,J,K)/ZrMw(3)*ZrNcat(3)
     ZrCat(4)=MELT_CAO(I,J,K)/ZrMw(4)*ZrNcat(4)
     ZrCat(5)=MELT_NA2O(I,J,K)/ZrMw(5)*ZrNcat(5)
     ZrCat(6)=MELT_K2O(I,J,K)/ZrMw(6)*ZrNcat(6)
     ZrCatSum=0.0d0
     DO CC=1,6
      ZrCatSum=ZrCatSum+ZrCat(CC)
     END DO
     DO CC=1,6
      ZrCat(CC)=ZrCat(CC)/ZrCatSum
     END DO
     ZrM=(ZrCat(5)+ZrCat(6)+2.0d0*ZrCat(4))/(ZrCat(3)*ZrCat(1))
     ZrTK=newA(I,J,K)+273.15d0
      Zrsat(I,J,K)=ZR_IN_ZIRCON/exp((10108.0d0/ZrTK)+1.16d0*(ZrM-1.0d0)-1.48d0) !melt Zr [ppm] at zircon saturation
! Calculate diffusion and growth parameters
ZrsatDif(I,J,K)=MELT_ZR(I,J,K)-Zrsat(I,J,K)
    END IF

   END DO
  END DO
END DO



DO I=1,BASE_X
 DO J=1,BASE_Y
  DO K=1,BASE_Z
   Melt1(I,J,K)=0.0
   Melt2(I,J,K)=0.0
   Melt3(I,J,K)=0.0
   Melt4(I,J,K)=0.0
   Melt5(I,J,K)=0.0
   Melt6(I,J,K)=0.0
   Melt11(I,J,K)=0.0

 IF (MaterialSwitch(I,J,K)==1) Then
  Melt1(I,J,K)=MeltFracCrockN2(I,J,K)
 END IF

  IF (MaterialSwitch(I,J,K)==2) Then
  Melt2(I,J,K)=MeltFracDikeN2(I,J,K)
 END IF

 IF (MaterialSwitch(I,J,K)==3) Then
  Melt3(I,J,K)=MeltFracCrockN2(I,J,K)
 END IF

 IF (MaterialSwitch(I,J,K)==4) Then
  Melt4(I,J,K)=MeltFracCrockN2(I,J,K)
 END IF

 IF (MaterialSwitch(I,J,K)==5) Then
  Melt5(I,J,K)=MeltFracCrockN2(I,J,K)
 END IF

 IF (MaterialSwitch(I,J,K)==6) Then
  Melt6(I,J,K)=MeltFracCrockN2(I,J,K)
 END IF

 IF (MaterialSwitch(I,J,K)==11) Then
  Melt11(I,J,K)=MeltFracCrockN2(I,J,K)
 END IF

 END DO
END DO
END DO


IF (WO_SET==1) THEN   !fields no post-processing reads (2026-12-15; 2026-12-27 WRITEOUT_SET 1 instead of WRITE_ALL_OUTPUT)
write(211001) Melt1
write(211002) Melt2
write(211003) Melt3
write(211004) Melt4
write(211005) Melt5
write(211006) Melt6
write(211011) Melt11
END IF   !WRITE_ALL_OUTPUT
write(211012) TOTAL_MELT
IF (WO_SET==1) THEN   !fields no post-processing reads (2026-12-15; 2026-12-27 WRITEOUT_SET 1 instead of WRITE_ALL_OUTPUT)
write(211013) EX_WATER
write(211014) SOLID_FRACTION
END IF   !WRITE_ALL_OUTPUT


IF (WO_SET==1) THEN   !fields no post-processing reads (2026-12-15; 2026-12-27 WRITEOUT_SET 1 instead of WRITE_ALL_OUTPUT)
write(70013) VOLUMECHANGE
!(2026-12-27) units: PRESSURECHANGE and MU went to 70014 and 70015 (files VOLUMECHANGE_2D and PRESSURECHANGE); now
!their own files PRESSURECHANGE (70015) and MU (70017); the 2-D slices likewise below
write(70015) PRESSURECHANGE
write(70017) MU
write(49999) MELT_SIO2
write(50000) MELT_AL2O3
write(50001) MELT_CAO
write(50002) MELT_NA2O
write(50003) MELT_K2O
write(50004) MELT_H2O
write(70008) PRESSURE
END IF   !WRITE_ALL_OUTPUT
write(70010) DENSITY
IF (WO_SET==1) THEN   !fields no post-processing reads (2026-12-15; 2026-12-27 WRITEOUT_SET 1 instead of WRITE_ALL_OUTPUT)
write(700101) MELT_DENSITY
write(700102) SOLID_DENSITY
write(50006) MELT_ZR
write(50005) Zrsat
write(50007) ZrsatDif
write(50008) MELT_TIO2
END IF   !WRITE_ALL_OUTPUT

DO I=1,BASE_X 
DO J=1,BASE_Y
  K=BASE_Z/2
MELT_SIO2_2D(I,J)= MELT_SIO2(I,J,K)
MELT_AL2O3_2D(I,J)=MELT_AL2O3(I,J,K)
MELT_CAO_2D(I,J)=MELT_CAO(I,J,K)
MELT_NA2O_2D(I,J)=MELT_NA2O(I,J,K)
MELT_K2O_2D(I,J)=MELT_K2O(I,J,K)
MELT_H2O_2D(I,J)=MELT_H2O(I,J,K)
MELT_TEMP_2D(I,J)=newA(I,J,K)
MELT_FRAC_2D(I,J)=TOTAL_MELT(I,J,K)
DENSITY_2D(I,J)=density(I,J,K)
TEMP_2D(I,J)=newA(I,J,K)
COMP_2D(I,J)=REAL(MaterialSwitchReal(I,J,K))
PRESSURE_2D(I,J)=PRESSURE(I,J,K)
MELT_ZR_2D(I,J)=MELT_ZR(I,J,K)
ZrsatDif_2D(I,J)=ZrsatDif(I,J,K)
VOLUMECHANGE_2D(I,J)=VOLUMECHANGE(I,J,K)
PRESSURECHANGE_2D(I,J)=PRESSURECHANGE(I,J,K)
MU_2D(I,J)=MU(I,J,K)
MELT_TIO2_2D(I,J)=MELT_TIO2(I,J,K)
IF (WO_SET==1) THEN   !fields no post-processing reads (2026-12-15; 2026-12-27 WRITEOUT_SET 1 instead of WRITE_ALL_OUTPUT)
write(169999,301) REAL(I)*deltaX,REAL(JSRF(I,K)-J)*deltaY, REAL(ZZ)*deltaTime/(86400.0*365.0), MELT_SIO2(I,J,K)
write(170000,301) REAL(I)*deltaX,REAL(JSRF(I,K)-J)*deltaY, REAL(ZZ)*deltaTime/(86400.0*365.0),MELT_AL2O3(I,J,K)
write(170001,301) REAL(I)*deltaX,REAL(JSRF(I,K)-J)*deltaY, REAL(ZZ)*deltaTime/(86400.0*365.0),MELT_CAO(I,J,K)
write(170002,301) REAL(I)*deltaX,REAL(JSRF(I,K)-J)*deltaY, REAL(ZZ)*deltaTime/(86400.0*365.0),MELT_NA2O(I,J,K)
write(170003,301) REAL(I)*deltaX,REAL(JSRF(I,K)-J)*deltaY, REAL(ZZ)*deltaTime/(86400.0*365.0),MELT_K2O(I,J,K)
write(170004,301) REAL(I)*deltaX,REAL(JSRF(I,K)-J)*deltaY, REAL(ZZ)*deltaTime/(86400.0*365.0),MELT_H2O(I,J,K)
write(170005,301) REAL(I)*deltaX,REAL(JSRF(I,K)-J)*deltaY, REAL(ZZ)*deltaTime/(86400.0*365.0),newA(I,J,K)
write(170006,301) REAL(I)*deltaX,REAL(JSRF(I,K)-J)*deltaY, REAL(ZZ)*deltaTime/(86400.0*365.0),TOTAL_MELT(I,J,K)
write(170007,301) REAL(I)*deltaX,REAL(JSRF(I,K)-J)*deltaY, REAL(ZZ)*deltaTime/(86400.0*365.0),density(I,J,K)
write(170009,301)REAL(I)*deltaX,REAL(JSRF(I,K)-J)*deltaY, REAL(ZZ)*deltaTime/(86400.0*365.0), PRESSURE(I,J,K)
write(170010,301)REAL(I)*deltaX,REAL(JSRF(I,K)-J)*deltaY,REAL(ZZ)*deltaTime/(86400.0*365.0), VOLUMECHANGE(I,J,K)
write(170011,301)REAL(I)*deltaX,REAL(JSRF(I,K)-J)*deltaY,REAL(ZZ)*deltaTime/(86400.0*365.0),PRESSURECHANGE(I,J,K)
write(170012,301)REAL(I)*deltaX,REAL(JSRF(I,K)-J)*deltaY,REAL(ZZ)*deltaTime/(86400.0*365.0),MU(I,J,K)
write(170013,302)REAL(I)*deltaX,REAL(JSRF(I,K)-J)*deltaY,REAL(ZZ)*deltaTime/(86400.0*365.0),COMPRESS(I,J,K)
write(170014,301)REAL(I)*deltaX,REAL(JSRF(I,K)-J)*deltaY,REAL(ZZ)*deltaTime/(86400.0*365.0),MELT_TIO2(I,J,K)
END IF   !WRITE_ALL_OUTPUT


END DO
END DO

IF (WO_SET==1) THEN   !fields no post-processing reads (2026-12-15; 2026-12-27 WRITEOUT_SET 1 instead of WRITE_ALL_OUTPUT)
write(69999) MELT_SIO2_2D
write(70000) MELT_AL2O3_2D
write(70001) MELT_CAO_2D
write(70002) MELT_NA2O_2D
write(70003) MELT_K2O_2D
write(70004) MELT_H2O_2D
write(70005) MELT_TEMP_2D
END IF   !WRITE_ALL_OUTPUT
OPEN(700052,FILE='LATEST_TEMP')
write(700052,300) MELT_TEMP_2D
CLOSE(700052)

IF (WO_SET==1) THEN   !fields no post-processing reads (2026-12-15; 2026-12-27 WRITEOUT_SET 1 instead of WRITE_ALL_OUTPUT)
write(70006) MELT_FRAC_2D
END IF   !WRITE_ALL_OUTPUT
OPEN(700062,FILE='LATEST_MELT_FRACTION')
write(700062,300) MELT_FRAC_2D
CLOSE(700062)


IF (WO_SET==1) THEN   !fields no post-processing reads (2026-12-15; 2026-12-27 WRITEOUT_SET 1 instead of WRITE_ALL_OUTPUT)
write(70007) DENSITY_2D
write(90007) COMP_2D
write(100007) TEMP_2D
write(70009) PRESSURE_2D
write(70011) MELT_ZR_2D
write(70012) ZrsatDif_2D
write(70014) VOLUMECHANGE_2D
write(70016) PRESSURECHANGE_2D   ! (2026-12-27) was 70015 (file PRESSURECHANGE)
write(70018) MU_2D               ! (2026-12-27) was 70016 (file PRESSURECHANGE_2D)
write(70019) MELT_TIO2_2D
END IF   !WRITE_ALL_OUTPUT
END IF   ! WO_SET (2026-12-27)
deptha=INT((randomL+((ZSURF-BASE_CRUST)/(HEIGHT/BASE_Y)))/2)+1-SILL_WIDTH
depthb=randomL-INT(SILL_WIDTH/2)
horiza=dikelocation !+PDIKE/2



END IF

! formats used in this routine
300 FORMAT(1F40.15)
301 FORMAT(4F40.15)
302 FORMAT(4F40.20)
801 FORMAT(4F20.10)
END SUBROUTINE write_output


!(2026-12-26) MELT_SNAP: the cells with melt fraction above 0.005 (rock melt, or sill-material melt in sill and mantle
!cells, as TOTAL_MELT above), file MELT_SNAPS
SUBROUTINE melt_snapshot
USE run
IMPLICIT NONE
INTEGER::m_i,m_j,m_k,m_n
DOUBLE PRECISION::m_f
m_n=0
DO m_k=1,BASE_Z
 DO m_j=1,BASE_Y
  DO m_i=1,BASE_X
   IF (MaterialSwitch(m_i,m_j,m_k)==AIR_MAT) CYCLE
   m_f=MeltFracCrockN2(m_i,m_j,m_k)
   IF (MaterialSwitch(m_i,m_j,m_k)==2 .OR. MaterialSwitch(m_i,m_j,m_k)==MANTLE_MAT) m_f=MeltFracDikeN2(m_i,m_j,m_k)
   IF (m_f>0.005D0) m_n=m_n+1
  END DO
 END DO
END DO
WRITE(987721,'(I8,F12.1,I8)') ZZ,REAL(ZZ,8)*deltaTime/(86400.0D0*365.0D0),m_n
DO m_k=1,BASE_Z
 DO m_j=1,BASE_Y
  DO m_i=1,BASE_X
   IF (MaterialSwitch(m_i,m_j,m_k)==AIR_MAT) CYCLE
   m_f=MeltFracCrockN2(m_i,m_j,m_k)
   IF (MaterialSwitch(m_i,m_j,m_k)==2 .OR. MaterialSwitch(m_i,m_j,m_k)==MANTLE_MAT) m_f=MeltFracDikeN2(m_i,m_j,m_k)
   IF (m_f>0.005D0) WRITE(987721,'(3I5,F8.4,I4)') m_i,m_j,m_k,m_f,MaterialSwitch(m_i,m_j,m_k)
  END DO
 END DO
END DO
CALL FLUSH(987721)
END SUBROUTINE melt_snapshot
