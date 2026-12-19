!----------------------------------------------------------------------------!
! init_air (added 2026-12-18): the rows above the ground surface (JSURF+1 to
!   BASE_Y, NAIR rows from AIR_THICKNESS in INPUT) become air: material
!   AIR_MAT, temperature AIR_TEMP, no melt. The three heat sweeps hold air
!   cells at AIR_TEMP (a fixed-temperature surface that can later follow
!   topography). Air density/conductivity do not enter the solve: a rock cell
!   uses its own conductivity for both faces, and air rows are fixed.
!   Called after init_properties, before init_geotherm and the melt fractions.
!   Does nothing when there is no air (NAIR=0).
!----------------------------------------------------------------------------!
SUBROUTINE init_air
USE run
IMPLICIT NONE
INTEGER::aI,aJ,aK
IF (NAIR<=0) RETURN
IF (MINVAL(JSRF)<2) THEN
 WRITE(*,*) 'init_air: the air layer fills the domain; AIR_THICKNESS',AIR_THICKNESS,' NAIR',NAIR
 STOP 1
END IF
DO aK=1,BASE_Z
 DO aJ=MINVAL(JSRF)+1,BASE_Y
  DO aI=1,BASE_X
   IF (aJ<=JSRF(aI,aK)) CYCLE   ! (2026-12-18) air above the ground of each column (topography)
   MaterialSwitch(aI,aJ,aK)=AIR_MAT
   MaterialSwitch_B(aI,aJ,aK)=AIR_MAT
   oldA(aI,aJ,aK)=AIR_TEMP
   Temp(aI,aJ,aK)=AIR_TEMP
   newA(aI,aJ,aK)=AIR_TEMP
   MeltFracCrockN1(aI,aJ,aK)=0.0
   MeltFracCrockN2(aI,aJ,aK)=0.0
   MeltFracCrockN3(aI,aJ,aK)=0.0
   MeltFracDikeN1(aI,aJ,aK)=0.0
   MeltFracDikeN2(aI,aJ,aK)=0.0
   MeltFracDikeN3(aI,aJ,aK)=0.0
   POROSITY(aI,aJ,aK)=1.0
  END DO
 END DO
END DO
DO aJ=JSURF+1,BASE_Y
 W(aJ)=AIR_TEMP
 E(aJ)=AIR_TEMP
END DO
OPEN(987662,FILE='AIR_INFO')
WRITE(987662,'(A,F10.1,A,I5,A)') 'air thickness ',REAL(NAIR)*deltaY,' m (',NAIR,' rows)'
WRITE(987662,'(A,F10.3)') 'air temperature (C) ',AIR_TEMP
WRITE(987662,'(A,I6,A,F12.1)') 'top rock row JSURF ',JSURF,'  ground surface height above the bottom (m) ',ZSURF
WRITE(987662,'(A,2I6)') 'top rock row, lowest and highest ground (topography) ',MINVAL(JSRF),MAXVAL(JSRF)
CLOSE(987662)
END SUBROUTINE init_air
