!----------------------------------------------------------------------------!
! init_properties: Initial geotherm, composition, porosity, material switch, k / cp / density
! Moved verbatim from Sisters_BIN_2.f90 lines 1621-1950 (commit 3a8d90d).
!----------------------------------------------------------------------------!
SUBROUTINE init_properties
USE run
IMPLICIT NONE
INTEGER::ipJ   ! (2026-12-18) layer row of a cell (topography)
!--------------- Introduce crustal and material properties ------------------!
!--------- Initial properties are from Turcotte and Schubert (2002) ---------! 
!--- Parameter versus temperature relationships are from Nabelek et al. (2010) ---!


LL=10000.0 ! depth of radiogenic concentration
H0=8.5e-10   ! radiogenic heat production
qs=-65e-3!-75e-3  ! surface heat flux


! Initial properties
!(2026-12-19) the k_ values below are no longer used: every conductivity comes from rock_conductivity (run_mod.f90)
k_mantle=3.0  !2.1   ! from Turcotte and Schubert
k_amphibolite=3.0     !2.3 !attim
k_metased=3.6    !2.6  !2.6
k_sed=3.6          !3.0      !3.0


cp_dike=1100 !1480  ! from annen et al 2006.
cp_amphibolite=1100 !1430 !attim
cp_metased=1100 !1390
cp_sed=1100 !1370

rho_mantle=3100.0 ! (Fuis et al., 1984) 
rho_amphibolite=3000.0
rho_metased=2550.0
rho_sed=2300.0


! Mixture properties

rho_melt_basalt=2750.0
rho_solid_basalt=rho_mantle
rho_melt_crock=2700.0
rho_solid_crock=rho_amphibolite
rho_melt_crock2=2250.0
rho_solid_crock2=rho_metased

k_melt_basalt=2.2
k_solid_basalt=k_mantle
k_melt_crock=2.6    !2.6   
k_solid_crock=k_amphibolite ! change.
k_melt_crock2=2.6   !2.6   
k_solid_crock2=k_metased ! change.

cp_melt_basalt=1100 !1484   ! Gelman etal, 2013
cp_solid_basalt=cp_dike
cp_melt_crock=1100 !1000
cp_solid_crock=cp_amphibolite
cp_melt_crock2=1100 !1000
cp_solid_crock2=cp_metased



DO J=int((ZSURF-BASE_CRUST)/(HEIGHT/BASE_Y))+1,int((ZSURF-BASEMENT_PLUTONS)/(HEIGHT/BASE_Y))
rho(J)=rho_amphibolite !lower crust, amphibolite.
k0(J)=rock_conductivity(1,0.0D0,0.0D0)   ! one conductivity rule (2026-12-19; was k_amphibolite)
cp0(J)=cp_amphibolite
END DO

DO J=int((ZSURF-BASEMENT_PLUTONS)/(HEIGHT/BASE_Y))+1, int((ZSURF-SUBVOLCANIC_PLUTONS)/(HEIGHT/BASE_Y))
rho(J)=rho_metased !metasedimentary layer (Fuis et al., 1984)
k0(J)=rock_conductivity(3,0.0D0,0.0D0)   ! one conductivity rule (2026-12-19; was k_metased)
cp0(J)=cp_metased
END DO

DO J=int((ZSURF-SUBVOLCANIC_PLUTONS)/(HEIGHT/BASE_Y))+1,BASE_Y
rho(J)=rho_sed     !unconsolidated sediments (Fuis et al., 1984)
k0(J)=rock_conductivity(6,0.0D0,0.0D0)   ! one conductivity rule (2026-12-19; was k_sed)
cp0(J)=cp_sed
END DO

!(2026-12-18) Layer rows: a boundary at depth D below the ground is at row int((ZSURF-D)/dy); that row and the
!rows below belong to the lower layer, so each layer starts one row above the end of the one below (+1 in the
!loops above; each started at that row and overwrote it, putting every boundary one row low). The mantle fills
!rows 1..Moho row (BASE_CRUST below the ground).
DO J=1,int((ZSURF-BASE_CRUST)/(HEIGHT/BASE_Y))
rho(J)=rho_mantle   !upper mantle
k0(J)=rock_conductivity(MANTLE_MAT,0.0D0,0.0D0)   ! one conductivity rule (2026-12-19; was k_mantle)
cp0(J)=cp_dike
END DO

! calculate the initial mantle heat flux using the initial surface heat flux to
! use in geotherm
qm=qs+(rho_sed*H0*NEO_VOLCANICS)+(rho_metased*H0*(LL-NEO_VOLCANICS))


DO I=1,BASE_X
DO J=1,BASE_Y
DO K=1,BASE_Z


!Initialize Composition Values
MELT_SIO2(I,J,K)=0.0
MELT_TIO2(I,J,K)=0.0
MELT_AL2O3(I,J,K)=0.0
MELT_CAO(I,J,K)=0.0
MELT_NA2O(I,J,K)=0.0
MELT_K2O(I,J,K)=0.0
MELT_H2O(I,J,K)=0.0
Zrsat(I,J,K)=0.0
ZrsatDif(I,J,K)=-200.0
TOTAL_MELT(I,J,K)=0.0
PRESSURE(I,J,K)=0.0
MELT_ZR(I,J,K)=0.0

y=REAL(J)*deltaY
!(2026-12-18) layer of the cell and depth below the ground of its own column (topography)
ipJ=MIN(J+JLOFF(I,K),BASE_Y)
term1=rho(ipJ)*LL*LL*H0*exp(-1.*(ZSRF(I,K)-y)/LL)/k0(ipJ)    !(16000.0**2)*2900.0*6.22e-10/k0(J)
term2=qm*(ZSRF(I,K)-y)/k0(ipJ)    !(16000.0**2)*2900.0*6.22e-10*exp(-1.*(60000.-REAL(J)*DELTAY)/16000.)/k0(J)
term3=rho(ipJ)*LL*H0*exp(-BASE_CRUST/LL)*(ZSRF(I,K)-y)/k0(ipJ)    !(gradient+(2900.0*6.22e-10*16000.0))/k0(J)*(60000.-REAL(J)*DELTAY)
term4=rho(ipJ)*LL*LL*H0/k0(ipJ)


W(J)=-term1-term2-term3+term4!-1.0*deltaY*gradient*REAL(J)+gradient*HEIGHT!Tbot1D+!1500.0*deltaY*10.0*(-1.0*gradient)
E(J)=-term1-term2-term3+term4!-1.0*deltaY*gradient*REAL(J)+gradient*HEIGHT!Tbot1D+!1500.0*deltaY*10.0*(-1.0*gradient)
oldA(I,J,K)=-term1-term2-term3+term4!-1.0*deltaY*gradient*REAL(J)+gradient*HEIGHT!Tbot1D+!1500.0*deltaY*10.0*(-1.0*gradient)
Temp(I,J,K)=-term1-term2-term3+term4!-1.0*deltaY*gradient*REAL(J)+gradient*HEIGHT!Tbot1D+300.1500.0*deltaY*10.0*(-1.0*gradient)
newA(I,J,K)=-term1-term2-term3+term4!-1.0*deltaY*gradient*REAL(J)+gradient*HEIGHT!Tbot1D+1500.0*deltaY*10.0*(-1.0*gradient)

MaterialSwitchReal(I,J,K)=1.0
!Initial Porosity
IF ((ZSRF(I,K)-y)>0.1) THEN
POROSITY(I,J,K)=(3.557E-2)*((ZSRF(I,K)-y)/1000.)**(-1.067E0)
ELSE
POROSITY(I,J,K)=.30
END IF



IF (newA(I,J,K) .GE. 900.0) THEN
W(J)=900.0
E(J)=900.0
oldA(I,J,K)=900.0
Temp(I,J,K)=900.0
newA(I,J,K)=900.0
END IF

!WRITE(1000005,*) Temp(I,J)

END DO
END DO
END DO

!Porosity/temp check
!I=BASE_X/2
!K=BASE_Z/2
!write(4234777,*) 'ZZ=0'
!write(4234777,*) 'J TEMP POROSITY'
!DO J=1,BASE_Y
!write(4234777,*) J,newA(I,J,K),POROSITY(I,J,K)
!END DO




write(999909,300) W
!Initial Temperature anomaly
!DO I=BASE_X/2-25,BASE_X/2+25
!DO J=BASE_Y-60,BASE_Y-10
!DO K=BASE_Z/2-25,BASE_Z/2+25
!   oldA(I,J,K)=MeltCrock11
!   Temp(I,J,K)=MeltCrock11
!   newA(I,J,K)=MeltCrock11
!MaterialSwitch(I,J,K)=11
!   MaterialSwitch_B(I,J,K)=11
!   MeltFracCrockN1(I,J,K)=1.0
!  MeltFracCrockN2(I,J,K)=1.0
!  MeltFracCrockN3(I,J,K)=1.0
!END DO
!END DO
!END DO




bottom_mark=term1
!write(998,*) W
!write(999,*) E
!write(11) newA
!write(11100) newA
IF (OUT_TIER<2) THEN   ! (2026-12-31) OUTPUT_TIER 2: no 3-D files
write(11) newA
write(11100) newA
END IF

!Initialize Material Switch (all is country rock)
DO I=1,BASE_X
 DO J=1,BASE_Y
  DO K=1,BASE_Z
  MaterialSwitch(I,J,K)=1        ! This is for amphibolite layer
 END DO
END DO
END DO


DO I=1,BASE_X
 DO K=1,BASE_Z
 DO J=int((ZSURF-BASE_CRUST)/(HEIGHT/BASE_Y))+1,int((ZSURF-BASEMENT_PLUTONS)/(HEIGHT/BASE_Y))
   MaterialSwitch(I,J,K)=1   !      ! 
 END DO
END DO
END DO

DO I=1,BASE_X
 DO K=1,BASE_Z
 DO J=int((ZSURF-BASEMENT_PLUTONS)/(HEIGHT/BASE_Y))+1,int((ZSURF-SUBVOLCANIC_PLUTONS)/(HEIGHT/BASE_Y))
  MaterialSwitch(I,J,K)=3
 END DO
END DO
END DO

DO I=1,BASE_X
DO K=1,BASE_Z
 DO J=int((ZSURF-SUBVOLCANIC_PLUTONS)/(HEIGHT/BASE_Y))+1,int((ZSURF-META_VOLCANICS)/(HEIGHT/BASE_Y))
  MaterialSwitch(I,J,K)=4
 END DO
END DO
END DO

DO I=1,BASE_X
 DO K=1,BASE_Z
 DO J=int((ZSURF-META_VOLCANICS)/(HEIGHT/BASE_Y))+1,int((ZSURF-NEO_VOLCANICS)/(HEIGHT/BASE_Y))
  MaterialSwitch(I,J,K)=5
 END DO
END DO
END DO


DO I=1,BASE_X
DO K=1,BASE_Z
 DO J=int((ZSURF-NEO_VOLCANICS)/(HEIGHT/BASE_Y))+1,int((ZSURF)/(HEIGHT/BASE_Y))
  MaterialSwitch(I,J,K)=6
 END DO
END DO
END DO

!(2026-12-18) Layer rows as in the 1-D layering above: each layer starts one row above the end of the one below
!(+1 in the loops above; they overwrote the boundary row). The mantle fills rows 1..Moho row.
DO I=1,BASE_X
 DO K=1,BASE_Z
 DO J=1,int((ZSURF-BASE_CRUST)/(HEIGHT/BASE_Y))
  MaterialSwitch(I,J,K)=MANTLE_MAT     ! mantle peridotite (was 2, the sill code; 2026-12-18)
 END DO
END DO
END DO



!(2026-12-18) topography: the layering of a column whose ground is JLOFF rows below the highest ground is
!the layering above moved down by JLOFF rows (rows above its ground become air in init_air)
DO I=1,BASE_X
 DO K=1,BASE_Z
  IF (JLOFF(I,K)>0) THEN
   DO J=1,BASE_Y-JLOFF(I,K)
    MaterialSwitch(I,J,K)=MaterialSwitch(I,J+JLOFF(I,K),K)
   END DO
  END IF
 END DO
END DO

!set up k,cp and density
!Note that amphibolite and basalt molten and solid densities are used here.  
!This needs to be adjusted for other lithologies

DO I=1,BASE_X          
 DO J=1,BASE_Y
  DO K=1,BASE_Z
VOLUMECHANGE(I,J,K)=0.0
PRESSURECHANGE(I,J,K)=0.0
COMPRESS(I,J,K)=0.0
MU(I,J,K)=20.

IF (MaterialSwitch(I,J,K)==11) Then
x=0.0 !Initialize with no melt (x is melt fraction)
 IF (x>0.455) THEN
   density(I,J,K)= 1000.*(1.022E-1*(x**2) + 7.226E-2*(x) + 2.019E0)
  ELSE IF (x>0.0 .and. x<.455) THEN
   density(I,J,K)= 1000.*(1.3685E0*(x**2) - 5.5725E-1*(x) + 1.7798E0)
  ELSE
   density(I,J,K)=2600.0
  END IF
END IF

IF (MaterialSwitch(I,J,K)==6) Then
x=0.0
density(I,J,K)=(1.0-POROSITY(I,J,K))*(1000.0*(3.679E2*(x**2) - 2.565E-1*(x) + 2.443E0))+(1000.0*POROSITY(I,J,K))

END IF

IF (MaterialSwitch(I,J,K)==5) Then
x=0.0
density(I,J,K)=(1.0-POROSITY(I,J,K))*(1000.0*(1.607E-2*(x**2) - 2.10E-1*(x) +2.540E0))+(1000.0*POROSITY(I,J,K))
END IF

IF (MaterialSwitch(I,J,K)==4) Then
x=0.0
density(I,J,K)=(1.0-POROSITY(I,J,K))*(1000.*(-2.355E-2*(x**2) - 1.949E-1*(x) + 2.650E0))+(1000.0*POROSITY(I,J,K))
END IF

IF (MaterialSwitch(I,J,K)==3) Then
x=0.0
density(I,J,K)=1000.0*(4.257E-1*(x**4) - 1.921E0*(x**3) + 2.209E0*(x**2) - 1.095E0*(x) + 3.135E0)
END IF

IF (MaterialSwitch(I,J,K)==1) Then
x=0.0
density(I,J,K)=1000.0*(-3.107E0*(x**5) + 1.093E1*(x**4) - 1.288E1*(x**3) +5.658E0*(x**2) - 9.759E-1*(x) + 3.174E0)
END IF

IF (MaterialSwitch(I,J,K)==2 .OR. MaterialSwitch(I,J,K)==MANTLE_MAT) Then
x=0.0
density(I,J,K)= 1000.*( 2.187E0*(x**4) - 4.564E0*(x**3) + 2.898E0*(x**2) - 9.230E-1*(x) +3.229E0)
END IF

DENSITYOLD(I,J,K)=density(I,J,K)



  IF (MaterialSwitch(I,J,K)/=2 .AND. MaterialSwitch(I,J,K)/=MANTLE_MAT) THEN   !CHECKPOINT NEEDS MODIFIED
!   k(I,J)=kCrock
!   cp(I,J)=cpCrock
 
    kcond(I,J,K)=rock_conductivity(MaterialSwitch(I,J,K),MeltFracCrockN1(I,J,K),Temp(I,J,K))   ! one conductivity rule (2026-12-19)
   cp(I,J,K)=MeltFracCrockN1(I,J,K)*cp_melt_crock+(1.0-MeltFracCrockN1(I,J,K))*cp_solid_crock
 ! density(I,J,K)=MeltFracCrockN1(I,J,K)*rho_melt_crock+(1.0-MeltFracCrockN1(I,J,K))*rho_solid_crock
   ELSE IF (MaterialSwitch(I,J,K)==3) THEN
!   k(I,J)=kCrock2
!   cp(I,J)=cpCrock2
 kcond(I,J,K)=rock_conductivity(MaterialSwitch(I,J,K),MeltFracCrockN1(I,J,K),Temp(I,J,K))   ! one conductivity rule (2026-12-19)
   cp(I,J,K)=MeltFracCrockN1(I,J,K)*cp_melt_crock2+(1.0-MeltFracCrockN1(I,J,K))*cp_solid_crock2
  
 !density(I,J,K)=MeltFracCrockN1(I,J,K)*rho_melt_crock2+(1.0-MeltFracCrockN1(I,J,K))*rho_solid_crock2
  ELSE IF (MaterialSwitch(I,J,K)==2 .OR. MaterialSwitch(I,J,K)==MANTLE_MAT ) THEN
!   k(I,J)=kdike
!   cp(I,J)=cpdike
 kcond(I,J,K)=rock_conductivity(MaterialSwitch(I,J,K),MeltFracDikeN1(I,J,K),Temp(I,J,K))   ! one conductivity rule (2026-12-19)
   cp(I,J,K)=MeltFracCrockN1(I,J,K)*cp_melt_basalt+(1.0-MeltFracCrockN1(I,J,K))*cp_solid_basalt
 
 ! density(I,J,K)=MeltFracDikeN1(I,J,K)*rho_melt_basalt+(1.0-MeltFracDikeN1(I,J,K))*rho_solid_basalt
  END IF
!  density(I,J)=(2.0-MaterialSwitch(I,J))*(MeltFracCrockN1(I,J)*rho_melt_crock+(1.0-MeltFracCrockN1(I,J))*rho_solid_crock) &
!     +(1.0-(2.0-MaterialSwitch(I,J)))*(MeltFracDikeN1(I,J)*rho_melt_basalt+(1.0-MeltFracDikeN1(I,J))*rho_solid_basalt)
!DENSITYOLD(I,J,K)=density(I,J,K)
 END DO
END DO
END DO



! formats used in this routine
300 FORMAT(1F40.15)
END SUBROUTINE init_properties
