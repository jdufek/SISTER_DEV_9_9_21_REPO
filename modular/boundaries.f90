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

IF (BOTTOM_BC<0 .OR. BOTTOM_BC>2 .OR. SIDE_BC<0 .OR. SIDE_BC>2 .OR. RADIOGENIC<0 .OR. RADIOGENIC>1) THEN
 WRITE(*,*) 'init_boundaries: BOTTOM_BC must be 0-2, SIDE_BC 0-2, RADIOGENIC 0-1; INPUT has', &
   BOTTOM_BC,SIDE_BC,RADIOGENIC
 STOP 1
END IF

ALLOCATE(TB_BOT(BASE_X,BASE_Z),TB_XLO(BASE_Y,BASE_Z),TB_XHI(BASE_Y,BASE_Z))
ALLOCATE(TB_ZLO(BASE_X,BASE_Y),TB_ZHI(BASE_X,BASE_Y),HRAD(BASE_Y))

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
DO bJ=1,BASE_Y
 by=REAL(bJ)*deltaY
 HRAD(bJ)=rho(bJ)*H0*exp(-1.*(HEIGHT-by)/LL)
END DO

OPEN(987660,FILE='BOUNDARY_INFO')
WRITE(987660,'(A,I2,A)') 'BOTTOM_BC ',BOTTOM_BC,'  (0 fixed 1000 C, 1 starting temperature, 2 heat flux)'
IF (BOTTOM_BC==2) WRITE(987660,'(A,F12.6,A)') 'bottom heat flux ', &
   TB_BOT(BASE_X/2,BASE_Z/2)*kcond(BASE_X/2,1,BASE_Z/2)/deltaY,' W/m2 (center column)'
WRITE(987660,'(A,F10.3)') 'bottom temperature at start (center) ',Temp(BASE_X/2,1,BASE_Z/2)
WRITE(987660,'(A,I2,A)') 'SIDE_BC ',SIDE_BC,'  (0 row average, 1 starting temperature, 2 zero flux)'
WRITE(987660,'(A,I2,A,ES12.4,A)') 'RADIOGENIC ',RADIOGENIC,'  (surface heat production ',HRAD(BASE_Y),' W/m3)'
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
