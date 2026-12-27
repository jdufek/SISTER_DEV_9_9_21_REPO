!----------------------------------------------------------------------------!
! prepare_heat_solve: Max temperature, melt totals and ap0 before the conduction step
! Moved verbatim from Sisters_BIN_2.f90 lines 3554-3628 (commit 3a8d90d).
!----------------------------------------------------------------------------!
SUBROUTINE prepare_heat_solve
USE run
IMPLICIT NONE
DOUBLE PRECISION::ph_s,ph_m
DOUBLE PRECISION,ALLOCATABLE::ph_p(:,:)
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


! (2026-12-27) OpenMP: one partial sum per K plane (x fastest), planes added in K order: independent of the thread
! count; differs from the earlier single running sum (I, J, K; K fastest) in the last digits only (output files
! TotalSMeltStart/TotalMMeltStart). Original loop below, commented out.
ALLOCATE(ph_p(2,BASE_Z)); ph_p=0.0D0
!$OMP PARALLEL DO PRIVATE(I,J,K,ph_s,ph_m) SCHEDULE(STATIC)
DO K=2,BASE_Z-1
 ph_s=0.0D0; ph_m=0.0D0
 DO J=2,BASE_Y-1
  DO I=2,BASE_X-1
   IF (MaterialSwitch(I,J,K)/=2 .AND. MaterialSwitch(I,J,K)/=MANTLE_MAT) THEN
    ph_s=ph_s+MeltFracCrockN1(I,J,K)
   ELSE
    ph_m=ph_m+MeltFracDikeN1(I,J,K)
   END IF
  END DO
 END DO
 ph_p(1,K)=ph_s; ph_p(2,K)=ph_m
END DO
!$OMP END PARALLEL DO
TotalSMelt=0.0
TotalMMelt=0.0
DO K=2,BASE_Z-1
 TotalSMelt=TotalSMelt+ph_p(1,K); TotalMMelt=TotalMMelt+ph_p(2,K)
END DO
DEALLOCATE(ph_p)
!TotalSMelt=0.0
!TotalMMelt=0.0
!
!DO I=2,BASE_X-1
! DO J=2,BASE_Y-1
!  DO K=2,BASE_Z-1
!IF (MaterialSwitch(I,J,K)/=2 .AND. MaterialSwitch(I,J,K)/=MANTLE_MAT) Then
!TotalSMelt=TotalSmelt+MeltFracCrockN1(I,J,K)
!ELSE IF (MaterialSwitch(I,J,K)==2 .OR. MaterialSwitch(I,J,K)==MANTLE_MAT) Then
!TotalMMelt=TotalMMelt+ MeltFracDikeN1(I,J,K)
!END IF
! END DO
!END DO
!END DO

write(499,*) TotalSMelt*deltaX*deltaY*deltaZ
write(500,*) TotalMMelt*deltaX*deltaY*deltaZ


CALL sed_pore_water   ! (2026-12-20) sediment: grains and pore water (sediment.f90)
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
CALL set_face_coefficients   ! (2026-12-19) conductances from this step's kcond



!-----------------------------------------------------------------------!

!The 3-D conduction calculation here is performed by decoupling x,y,z directions, ADI

!----------------------------------------------------------------------!



!---------------------------
END SUBROUTINE prepare_heat_solve


!----------------------------------------------------------------------------!
! set_face_coefficients (2026-12-19): the conductances of the heat solver from
!   the current kcond, every step. Before, alpha/beta (y), alphaX/betaX (x) and
!   alphaZ/betaZ (z) were set once in init_coefficients from the set-up
!   conductivity and never again (also in the original code), so a change of
!   conductivity during a run (melt, new sills, moved material) never reached
!   the solver. alpha* is the face toward the +1 neighbor, beta* toward the -1
!   neighbor; each face takes the harmonic mean of its two cells (face_kc; next to air the rock's own value), the same
!   value from both sides, so the heat leaving one cell enters the other. A
!   face on the domain boundary keeps the cell's own conductivity. With one
!   conductivity everywhere this is the same as before.
!----------------------------------------------------------------------------!
SUBROUTINE set_face_coefficients
USE run
IMPLICIT NONE
INTEGER::fI,fJ,fK
DOUBLE PRECISION::fc_own
!$OMP PARALLEL DO PRIVATE(fI,fJ,fK,fc_own)
DO fK=1,BASE_Z
 DO fJ=1,BASE_Y
  DO fI=1,BASE_X
   fc_own=kcond(fI,fJ,fK)
   alpha(fI,fJ,fK)=fc_own*deltaX*deltaZ/deltaY
   beta(fI,fJ,fK)=alpha(fI,fJ,fK)
   alphaX(fI,fJ,fK)=fc_own*deltaY*deltaZ/deltaX
   betaX(fI,fJ,fK)=alphaX(fI,fJ,fK)
   alphaZ(fI,fJ,fK)=fc_own*deltaX*deltaY/deltaZ
   betaZ(fI,fJ,fK)=alphaZ(fI,fJ,fK)
   IF (fJ<BASE_Y) alpha(fI,fJ,fK)=face_kc(fc_own,MaterialSwitch(fI,fJ,fK),kcond(fI,fJ+1,fK),MaterialSwitch(fI,fJ+1,fK))*deltaX*deltaZ/deltaY
   IF (fJ>1)      beta(fI,fJ,fK)=face_kc(fc_own,MaterialSwitch(fI,fJ,fK),kcond(fI,fJ-1,fK),MaterialSwitch(fI,fJ-1,fK))*deltaX*deltaZ/deltaY
   IF (fI<BASE_X) alphaX(fI,fJ,fK)=face_kc(fc_own,MaterialSwitch(fI,fJ,fK),kcond(fI+1,fJ,fK),MaterialSwitch(fI+1,fJ,fK))*deltaY*deltaZ/deltaX
   IF (fI>1)      betaX(fI,fJ,fK)=face_kc(fc_own,MaterialSwitch(fI,fJ,fK),kcond(fI-1,fJ,fK),MaterialSwitch(fI-1,fJ,fK))*deltaY*deltaZ/deltaX
   IF (fK<BASE_Z) alphaZ(fI,fJ,fK)=face_kc(fc_own,MaterialSwitch(fI,fJ,fK),kcond(fI,fJ,fK+1),MaterialSwitch(fI,fJ,fK+1))*deltaX*deltaY/deltaZ
   IF (fK>1)      betaZ(fI,fJ,fK)=face_kc(fc_own,MaterialSwitch(fI,fJ,fK),kcond(fI,fJ,fK-1),MaterialSwitch(fI,fJ,fK-1))*deltaX*deltaY/deltaZ
  END DO
 END DO
END DO
!$OMP END PARALLEL DO
END SUBROUTINE set_face_coefficients

