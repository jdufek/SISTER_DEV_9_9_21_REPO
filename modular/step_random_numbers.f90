!----------------------------------------------------------------------------!
! step_random_numbers: Per-step random numbers and ran2 seeds
! Moved verbatim from Sisters_BIN_2.f90 lines 2224-2266 (commit 3a8d90d).
!----------------------------------------------------------------------------!
SUBROUTINE step_random_numbers
USE run
IMPLICIT NONE

WRITE(10000,*) ZZ


IF (RANDOM_RUN .eqv. .TRUE.) THEN
CALL RANDOM_SEED
CALL RANDOM_NUMBER(R2)
END IF

IF (RANDOM_RUN .eqv. .FALSE.) THEN
IF (FLAG_RANDOM_TIME<ZZ) THEN

CALL RANDOM_SEED
CALL RANDOM_NUMBER(R2)
END IF
END IF


!JJ1 - for static tests
!R2=.5

random_seed1=random_seed1-int(100.*R2)

rand1=random_seed1-43
rand2=random_seed1-11
rand3=random_seed1-23
rand4=random_seed1-54
rand5=random_seed1-23
rand6=random_seed1-rand3
rand7=random_seed1-rand4







!-------------------Tectonic Adjustment--------------------------------------!
!----------------------------------------------------------------------------!
!Rift/compression is in 2D -- along X direction

JUNK=.TRUE.

END SUBROUTINE step_random_numbers
