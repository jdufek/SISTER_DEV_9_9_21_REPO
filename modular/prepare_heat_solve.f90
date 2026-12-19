!----------------------------------------------------------------------------!
! prepare_heat_solve: Max temperature, melt totals and ap0 before the conduction step
! Moved verbatim from Sisters_BIN_2.f90 lines 3554-3628 (commit 3a8d90d).
!----------------------------------------------------------------------------!
SUBROUTINE prepare_heat_solve
USE run
IMPLICIT NONE
!JUNK

!Melt Anomoly
!IF (ZZ==10) THEN
!DO I=BASE_X/2-15,BASE_X/2+15
!DO J=BASE_Y-50,BASE_Y-20
!DO K=BASE_Z/2-15,BASE_Z/2+15
!   MaterialSwitch(I,J,K)=11
!   MaterialSwitch_B(I,J,K)=11
!   oldA(I,J,K)=INT_Temp !DikeTemp
!   newA(I,J,K)=INT_Temp !DikeTemp
!   Temp(I,J,K)=INT_Temp !DikeTemp
!   MeltFracCrockN1(I,J,K)=1.0
!S_VOLUME=S_VOLUME+deltaX*deltaY*deltaZ
!END DO
!END DO
!END DO
!END IF




!----Now want to record the amount of melt immediately after diking event-----------!
!-----------------------------------------------------------------------------------!

!(2026-12-15) loop order K, J, I (first index fastest) and OpenMP; each cell is independent.
!$OMP PARALLEL DO PRIVATE(I,J,K)
DO K=1,BASE_Z
 DO J=1,BASE_Y
  DO I=1,BASE_X
  IF (MAXTEMP(I,J,K)<newA(I,J,K)) THEN
    MAXTEMP(I,J,K)=newA(I,J,K)
  END IF
 END DO
END DO
END DO
!$OMP END PARALLEL DO


TotalSMelt=0.0
TotalMMelt=0.0

DO I=2,BASE_X-1
 DO J=2,BASE_Y-1
  DO K=2,BASE_Z-1
IF (MaterialSwitch(I,J,K)/=2 .AND. MaterialSwitch(I,J,K)/=MANTLE_MAT) Then
TotalSMelt=TotalSmelt+MeltFracCrockN1(I,J,K)
ELSE IF (MaterialSwitch(I,J,K)==2 .OR. MaterialSwitch(I,J,K)==MANTLE_MAT) Then
TotalMMelt=TotalMMelt+ MeltFracDikeN1(I,J,K)
END IF
 END DO
END DO
END DO

write(499,*) TotalSMelt*deltaX*deltaY*deltaZ
write(500,*) TotalMMelt*deltaX*deltaY*deltaZ


!(2026-12-15) loop order K, J, I (first index fastest) and OpenMP; each cell is independent.
!$OMP PARALLEL DO PRIVATE(I,J,K)
DO K=1,BASE_Z
 DO J=1,BASE_Y
  DO I=1,BASE_X
  ap0(I,J,K)=(density(I,J,K)*cp(I,J,K)*(deltaY*deltaX*deltaZ))/(deltaTime) 
  MaterialSwitchReal(I,J,K)=REAL(MaterialSwitch(I,J,K))
 END DO
END DO
END DO
!$OMP END PARALLEL DO



!-----------------------------------------------------------------------!

!The 3-D conduction calculation here is performed by decoupling x,y,z directions, ADI

!----------------------------------------------------------------------!



!---------------------------
END SUBROUTINE prepare_heat_solve
