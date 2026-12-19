!----------------------------------------------------------------------------!
! init_boundaries: boundary options (added 2026-12-18; see run_mod.f90)
!   Stores the starting temperature of each side and bottom cell, the bottom
!   heat-flux step (BOTTOM_BC=2) and the radiogenic heat production
!   (RADIOGENIC=1). Called after init_coefficients, so the flux option uses
!   the conductivity the solver uses. Writes BOUNDARY_INFO.
! set_edges: the vertical edge cells where an x side meets a z side are in no
!   sweep; with SIDE_BC>0 they are set to the mean of their two face
!   neighbors after each step (with SIDE_BC=0 they keep their starting value,
!   as in the original code).
!----------------------------------------------------------------------------!
SUBROUTINE init_boundaries
USE run
IMPLICIT NONE
INTEGER::bI,bJ,bK
DOUBLE PRECISION::by

IF (BOTTOM_BC<0 .OR. BOTTOM_BC>2 .OR. SIDE_BC<0 .OR. SIDE_BC>2 .OR. RADIOGENIC<0 .OR. RADIOGENIC>1 &
    .OR. GEOTHERM<0 .OR. GEOTHERM>1) THEN
 WRITE(*,*) 'init_boundaries: BOTTOM_BC must be 0-2, SIDE_BC 0-2, RADIOGENIC 0-1, GEOTHERM 0-1; INPUT has', &
   BOTTOM_BC,SIDE_BC,RADIOGENIC,GEOTHERM
 STOP 1
END IF

ALLOCATE(TB_BOT(BASE_X,BASE_Z),TB_XLO(BASE_Y,BASE_Z),TB_XHI(BASE_Y,BASE_Z))
ALLOCATE(TB_ZLO(BASE_X,BASE_Y),TB_ZHI(BASE_X,BASE_Y))
IF (RADIOGENIC==1) THEN
 ALLOCATE(HRAD(BASE_X,BASE_Y,BASE_Z))
ELSE
 ALLOCATE(HRAD(1,1,1))
END IF

! starting temperatures of the side cells (the geotherm from init_properties)
DO bK=1,BASE_Z
 DO bJ=1,BASE_Y
  TB_XLO(bJ,bK)=Temp(1,bJ,bK)
  TB_XHI(bJ,bK)=Temp(BASE_X,bJ,bK)
 END DO
END DO
DO bJ=1,BASE_Y
 DO bI=1,BASE_X
  TB_ZLO(bI,bJ)=Temp(bI,bJ,1)
  TB_ZHI(bI,bJ)=Temp(bI,bJ,BASE_Z)
 END DO
END DO

! bottom: the starting temperature (BOTTOM_BC=1) or the temperature step q*dy/k across the base (BOTTOM_BC=2)
DO bK=1,BASE_Z
 DO bI=1,BASE_X
  IF (BOTTOM_BC==2) THEN
   IF (BOTTOM_FLUX>0.0) THEN
    TB_BOT(bI,bK)=BOTTOM_FLUX*deltaY/kcond(bI,1,bK)
   ELSE
    TB_BOT(bI,bK)=Temp(bI,1,bK)-Temp(bI,2,bK)   ! the starting geotherm's flux
   END IF
  ELSE
   TB_BOT(bI,bK)=Temp(bI,1,bK)
  END IF
 END DO
END DO

! radiogenic heat production (W/m3) with the depth convention of the starting geotherm (y=J*deltaY)
! (2026-12-18) per cell: the layer of the cell and its depth below the ground of its own column (topography)
HRAD=0.0
IF (RADIOGENIC==1) THEN
 DO bK=1,BASE_Z
  DO bJ=1,BASE_Y
   by=REAL(bJ)*deltaY
   DO bI=1,BASE_X
    IF (bJ>JSRF(bI,bK)) CYCLE   ! no heat production in air
    HRAD(bI,bJ,bK)=rho(MIN(bJ+JLOFF(bI,bK),BASE_Y))*H0*exp(-1.*(ZSRF(bI,bK)-by)/LL)
   END DO
  END DO
 END DO
END IF
bI=BASE_X/2
bK=BASE_Z/2
bJ=JSRF(bI,bK)
by=rho(MIN(bJ+JLOFF(bI,bK),BASE_Y))*H0*exp(-1.*(ZSRF(bI,bK)-REAL(bJ)*deltaY)/LL)

OPEN(987660,FILE='BOUNDARY_INFO')
WRITE(987660,'(A,I2,A)') 'BOTTOM_BC ',BOTTOM_BC,'  (0 fixed 1000 C, 1 starting temperature, 2 heat flux)'
IF (BOTTOM_BC==2) WRITE(987660,'(A,F12.6,A)') 'bottom heat flux ', &
   TB_BOT(BASE_X/2,BASE_Z/2)*kcond(BASE_X/2,1,BASE_Z/2)/deltaY,' W/m2 (center column)'
WRITE(987660,'(A,F10.3)') 'bottom temperature at start (center) ',Temp(BASE_X/2,1,BASE_Z/2)
WRITE(987660,'(A,I2,A)') 'SIDE_BC ',SIDE_BC,'  (0 row average, 1 starting temperature, 2 zero flux)'
WRITE(987660,'(A,I2,A,ES12.4,A)') 'RADIOGENIC ',RADIOGENIC,'  (surface heat production ',by,' W/m3)'
WRITE(987660,'(A,I2,A)') 'GEOTHERM ',GEOTHERM,'  (0 layer-wise formula, 1 continuous steady state)'
WRITE(987660,'(A,F10.3,A,F10.3)') 'starting T at mid-depth row and bottom (center) ', &
   Temp(BASE_X/2,BASE_Y/2,BASE_Z/2),'  ',Temp(BASE_X/2,1,BASE_Z/2)
CLOSE(987660)
END SUBROUTINE init_boundaries


SUBROUTINE set_edges
USE run
IMPLICIT NONE
INTEGER::bJ
IF (SIDE_BC==0) RETURN
DO bJ=1,BASE_Y
 newA(1,bJ,1)=0.5*(newA(2,bJ,1)+newA(1,bJ,2))
 newA(BASE_X,bJ,1)=0.5*(newA(BASE_X-1,bJ,1)+newA(BASE_X,bJ,2))
 newA(1,bJ,BASE_Z)=0.5*(newA(2,bJ,BASE_Z)+newA(1,bJ,BASE_Z-1))
 newA(BASE_X,bJ,BASE_Z)=0.5*(newA(BASE_X-1,bJ,BASE_Z)+newA(BASE_X,bJ,BASE_Z-1))
 Temp(1,bJ,1)=newA(1,bJ,1)
 Temp(BASE_X,bJ,1)=newA(BASE_X,bJ,1)
 Temp(1,bJ,BASE_Z)=newA(1,bJ,BASE_Z)
 Temp(BASE_X,bJ,BASE_Z)=newA(BASE_X,bJ,BASE_Z)
END DO
END SUBROUTINE set_edges


!----------------------------------------------------------------------------!
! init_geotherm (2026-12-18): GEOTHERM=1 replaces the starting geotherm of
!   init_properties by the steady state of the solver, so that a run with no
!   intrusions, RADIOGENIC=1 and BOTTOM_BC=1 keeps it exactly:
!     k_J*(T(J+1)-2T(J)+T(J-1))/dy**2 + H_J = 0,  T(BASE_Y)=0,
!   with the surface heat flow -qs (init_properties, 65 mW/m2) leaving the
!   top cell, H_J the same heat production as HRAD (rho(J)*H0*exp(-depth/LL),
!   y=J*deltaY) and k_J the solid conductivity init_coefficients gives the
!   material of row J, from rock_conductivity (run_mod.f90), the rule the solver
!   uses (2026-12-19; before, its own list, which differed from the solver's).
!   (2026-12-19) Written with face conductivities, the harmonic mean of the two
!   cells (face_k), as the solver uses them (set_face_coefficients):
!     kf(J+1/2)*(T(J+1)-T(J)) - kf(J-1/2)*(T(J)-T(J-1)) + H_J*dy**2 = 0,
!   so it stays the solver's exact steady state when k varies with material.
!   Continuous across layers; no 900 C cap.
!   Called after init_properties, before the melt fractions are set.
!----------------------------------------------------------------------------!
SUBROUTINE init_geotherm
USE run
IMPLICIT NONE
INTEGER::gI,gJ,gK,gM,gS
DOUBLE PRECISION,ALLOCATABLE,DIMENSION(:):: gtemp,gcond,gheat
IF (GEOTHERM/=1) RETURN
ALLOCATE(gtemp(BASE_Y),gcond(BASE_Y),gheat(BASE_Y))
!(2026-12-18) solved column by column: each column has its own ground (JSRF), layering (JLOFF) and depth
DO gK=1,BASE_Z
DO gI=1,BASE_X
gS=JSRF(gI,gK)
DO gJ=1,BASE_Y
 gM=MaterialSwitch(gI,gJ,gK)
 gcond(gJ)=rock_conductivity(gM,0.0D0,0.0D0)   ! the solver's conductivity of this material, solid (2026-12-19)
 gheat(gJ)=rho(MIN(gJ+JLOFF(gI,gK),BASE_Y))*H0*exp(-1.*(ZSRF(gI,gK)-REAL(gJ)*deltaY)/LL)
 IF (gJ>gS) gheat(gJ)=0.0
END DO
IF (NAIR==0) THEN
 gtemp(BASE_Y)=0.0
 gtemp(BASE_Y-1)=-qs*deltaY/face_k(gcond(BASE_Y-1),gcond(BASE_Y))
ELSE
!(2026-12-18) with air, the first air row (gS+1) plays the part of the fixed top row; air rows stay at AIR_TEMP
 gtemp(gS+1:BASE_Y)=AIR_TEMP
 gtemp(gS)=AIR_TEMP-qs*deltaY/face_k(gcond(gS),gcond(gS+1))
END IF
DO gJ=MIN(gS,BASE_Y-1),2,-1
 gtemp(gJ-1)=gtemp(gJ)-(face_k(gcond(gJ),gcond(gJ+1))*(gtemp(gJ+1)-gtemp(gJ))+gheat(gJ)*deltaY**2) &
             /face_k(gcond(gJ),gcond(gJ-1))
END DO
DO gJ=1,BASE_Y
 oldA(gI,gJ,gK)=gtemp(gJ)
 Temp(gI,gJ,gK)=gtemp(gJ)
 newA(gI,gJ,gK)=gtemp(gJ)
END DO
IF (gI==BASE_X/2 .AND. gK==BASE_Z/2) THEN   ! side values and the printed profile: the center column
DO gJ=1,BASE_Y
 W(gJ)=gtemp(gJ)
 E(gJ)=gtemp(gJ)
END DO
OPEN(987661,FILE='GEOTHERM_START')
WRITE(987661,'(A)') 'J  depth(m)  T(C)  k(W/m/K)  H(W/m3)   (GEOTHERM=1, continuous steady state)'
DO gJ=BASE_Y,1,-1
 WRITE(987661,'(I5,F12.1,F10.3,F7.2,ES12.4)') gJ,ZSRF(gI,gK)-(REAL(gJ)-0.5)*deltaY,gtemp(gJ),gcond(gJ),gheat(gJ)
END DO
CLOSE(987661)
END IF
END DO
END DO
DEALLOCATE(gtemp,gcond,gheat)
END SUBROUTINE init_geotherm
