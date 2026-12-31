!----------------------------------------------------------------------------!
! init_diking: Initialize the random diking routine
! Moved verbatim from Sisters_BIN_2.f90 lines 2172-2222 (commit 3a8d90d).
!----------------------------------------------------------------------------!
SUBROUTINE init_diking
USE run
USE utilities
IMPLICIT NONE
!Initialize the random diking routine---------------------------------------!
!----------------------------------------------------------------------------!

kstep=1
L=1

random_input=rand5
FREQUENCYADJUST=Int(2.*ran2(random_input)*FREQUENCY)

IF (FREQUENCYADJUST<1) THEN
 FREQUENCYADJUST=1
END IF

!write(12, *) FREQUENCYADJUST


TRATE_ADJUST=0.0
TRATE=(ABS((TECTONIC_RATE*DeltaTime)))
TectonicZone=int(TECTONIC_REGION/deltaX)
TectonicWidth=2

SRATE_ADJUST=0.0
SRATE=(ABS((SED_RATE*DeltaTime)))
SedZone=int(SED_REGION/deltaX)
SedWidth=2

Volume=0.0

WRITE(1111,*) TRATE,TectonicZone
IF (OUT_TIER<2) THEN   ! (2026-12-31) OUTPUT_TIER 2: no 3-D files
WRITE(7001050) density  !Initial Density0 file
WRITE(7001051) POROSITY
END IF

!Porosity/temp check
I=BASE_X/2
K=BASE_Z/2
!write(4234777,*) 'ZZ=0'
!write(4234777,*) 'J TEMP DENSITY POROSITY'
DO J=1,BASE_Y
write(4234777,801) ZSRF(I,K)-REAL(J)*deltaY,newA(I,J,K),density(I,J,K),POROSITY(I,J,K)

END DO


!----------------------------------------------------------------------------!
!-----------------------Start Time Steps-------------------------------------!
!----------------------------------------------------------------------------!


!------------ZZ is time step counter



! formats used in this routine
801 FORMAT(4F20.10)
END SUBROUTINE init_diking
