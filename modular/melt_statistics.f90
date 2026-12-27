!----------------------------------------------------------------------------!
! melt_statistics: Melt volumes, depth statistics and time-series output
! Moved verbatim from Sisters_BIN_2.f90 lines 6476-6660 (commit 3a8d90d).
!----------------------------------------------------------------------------!
SUBROUTINE melt_statistics
USE run
IMPLICIT NONE
INTEGER::mst_m
INTEGER(8)::mst_c(2)
INTEGER(8),ALLOCATABLE::mst_n(:,:)
DOUBLE PRECISION::mst_f,mst_q(19)
DOUBLE PRECISION,ALLOCATABLE::mst_p(:,:)




write(7991,*) S_VOLUME
write(7992,*) M_VOLUME
write(7993,*) (S_VOLUME/((REAL(ZZ)*deltaTime)*INJECT_WIDTHZ*INJECT_WIDTH))*86400.0*365.0
write(7994,*) (M_VOLUME/((REAL(ZZ)*deltaTime)*INJECT_WIDTHZ*INJECT_WIDTH))*86400.0*365.0


!--------------------------------------------------------------------------------------!
!------------------------Record interfacial area, distance and total melt--------------!

!If (mod(ZZ,5*TIMESTEPS)==0.0) Then


TotalSMelt=0.0
TotalMMelt=0.0
TotalMelt1=0.0
TotalMelt2=0.0
TotalMelt3=0.0
TotalMelt4=0.0
TotalMelt5=0.0
TotalMelt6=0.0
TotalMelt11=0.0

TotalEruptMelt1=0.0
TotalEruptMelt2=0.0
TotalEruptMelt3=0.0
TotalEruptMelt4=0.0
TotalEruptMelt5=0.0
TotalEruptMelt6=0.0
TotalEruptMelt11=0.0
ExtentMelt=0.0

TotalCount=0
DepthVar=0
LOW_BIN=0
HIGH_BIN=0

! (2026-12-27) OpenMP: one partial sum per K plane (x fastest), then the planes added in K order, so the totals do
! not depend on the thread count. Before, one running sum over I, J, K (K fastest): the totals now differ from the
! earlier code in the last digits only (output files only; nothing here feeds back into the run). Original loop
! kept below, commented out. mst_p: 1 TotalSMelt 2 TotalMMelt 3-8 TotalMelt1-6 9 TotalMelt11 10-15 TotalEruptMelt1-6
! 16 TotalEruptMelt11 17 ExtentMelt 18 LOW_BIN 19 HIGH_BIN; mst_n: 1 TotalCount 2 DepthVar.
ALLOCATE(mst_p(19,BASE_Z),mst_n(2,BASE_Z))
mst_p=0.0D0; mst_n=0
!$OMP PARALLEL DO PRIVATE(I,J,K,mst_m,mst_f,mst_q,mst_c) SCHEDULE(STATIC)
DO K=2,BASE_Z-1
 mst_q=0.0D0; mst_c=0
 DO J=2,BASE_Y-1
  DO I=2,BASE_X-1
   mst_m=MaterialSwitch(I,J,K)
   IF (mst_m==2) THEN
    mst_f=MeltFracDikeN2(I,J,K)
    mst_q(4)=mst_q(4)+mst_f; mst_q(2)=mst_q(2)+mst_f
    IF (mst_f>.01) mst_q(17)=mst_q(17)+1.0
    IF (mst_f>.4) mst_q(11)=mst_q(11)+mst_f
   ELSE IF (mst_m==1 .OR. (mst_m>=3 .AND. mst_m<=6)) THEN
    mst_f=MeltFracCrockN2(I,J,K)
    mst_q(2+mst_m)=mst_q(2+mst_m)+mst_f; mst_q(1)=mst_q(1)+mst_f
    IF (mst_f>.01) mst_q(17)=mst_q(17)+1.0
    IF (mst_f>.4) mst_q(9+mst_m)=mst_q(9+mst_m)+mst_f
   ELSE IF (mst_m==11) THEN
    mst_f=MeltFracCrockN2(I,J,K)
    mst_q(9)=mst_q(9)+mst_f; mst_q(1)=mst_q(1)+mst_f
    mst_c(1)=mst_c(1)+1
    mst_c(2)=mst_c(2)+J+(JSURF-JSRF(I,K))   ! (2026-12-18) so JSURF-JAVG is the mean depth below the local ground
    IF (mst_f>.1 .and. mst_f<.3) mst_q(18)=mst_q(18)+mst_f
    IF (mst_f>.7 .and. mst_f<.9) mst_q(19)=mst_q(19)+mst_f
    IF (mst_f>.01) mst_q(17)=mst_q(17)+1.0
    IF (mst_f>.4) mst_q(16)=mst_q(16)+mst_f
   END IF
  END DO
 END DO
 mst_p(:,K)=mst_q; mst_n(:,K)=mst_c
END DO
!$OMP END PARALLEL DO
mst_q=0.0D0; mst_c=0
DO K=2,BASE_Z-1
 mst_q=mst_q+mst_p(:,K); mst_c=mst_c+mst_n(:,K)
END DO
DEALLOCATE(mst_p,mst_n)
TotalSMelt=mst_q(1); TotalMMelt=mst_q(2)
TotalMelt1=mst_q(3); TotalMelt2=mst_q(4); TotalMelt3=mst_q(5); TotalMelt4=mst_q(6); TotalMelt5=mst_q(7); TotalMelt6=mst_q(8)
TotalMelt11=mst_q(9)
TotalEruptMelt1=mst_q(10); TotalEruptMelt2=mst_q(11); TotalEruptMelt3=mst_q(12); TotalEruptMelt4=mst_q(13)
TotalEruptMelt5=mst_q(14); TotalEruptMelt6=mst_q(15); TotalEruptMelt11=mst_q(16)
ExtentMelt=mst_q(17); LOW_BIN=mst_q(18); HIGH_BIN=mst_q(19)
TotalCount=INT(mst_c(1)); DepthVar=INT(mst_c(2))

!DO I=2,BASE_X-1
! DO J=2,BASE_Y-1
!  DO K=2,BASE_Z-1
! IF (MaterialSwitch(I,J,K)==1) Then 
!  TotalMelt1=TotalMelt1+MeltFracCrockN2(I,J,K)
!  TotalSMelt=TotalSMelt+MeltFracCrockN2(I,J,K)
!IF (MeltFracCrockN2(I,J,K)>.01) ExtentMelt=ExtentMelt+1.0

!  IF (MeltFracCrockN2(I,J,K)>.4) THEN
!    TotalEruptMelt1=TotalEruptMelt1+MeltFracCrockN2(I,J,K)
!  END IF

! END IF

!  IF (MaterialSwitch(I,J,K)==2) Then 
!  TotalMelt2=TotalMelt2+MeltFracDikeN2(I,J,K)
!  TotalMMelt=TotalMMelt+MeltFracDikeN2(I,J,K)
!IF (MeltFracDikeN2(I,J,K)>.01) ExtentMelt=ExtentMelt+1.0  
! IF (MeltFracDikeN2(I,J,K)>.4) THEN
!    TotalEruptMelt2=TotalEruptMelt2+MeltFracDikeN2(I,J,K)
!  END IF

! END IF

! IF (MaterialSwitch(I,J,K)==3) Then 
!  TotalMelt3=TotalMelt3+MeltFracCrockN2(I,J,K)
!  TotalSMelt=TotalSMelt+MeltFracCrockN2(I,J,K)
!IF (MeltFracCrockN2(I,J,K)>.01) ExtentMelt=ExtentMelt+1.0
! IF (MeltFracCrockN2(I,J,K)>.4) THEN
!    TotalEruptMelt3=TotalEruptMelt3+MeltFracCrockN2(I,J,K)
!  END IF
! END IF
    
! IF (MaterialSwitch(I,J,K)==4) Then
!  TotalMelt4=TotalMelt4+MeltFracCrockN2(I,J,K)
!  TotalSMelt=TotalSMelt+MeltFracCrockN2(I,J,K)
!IF (MeltFracCrockN2(I,J,K)>.01) ExtentMelt=ExtentMelt+1.0
! IF (MeltFracCrockN2(I,J,K)>.4) THEN
!    TotalEruptMelt4=TotalEruptMelt4+MeltFracCrockN2(I,J,K)
!  END IF

! END IF

! IF (MaterialSwitch(I,J,K)==5) Then
!  TotalMelt5=TotalMelt5+MeltFracCrockN2(I,J,K)
!  TotalSMelt=TotalSMelt+MeltFracCrockN2(I,J,K)
!IF (MeltFracCrockN2(I,J,K)>.01) ExtentMelt=ExtentMelt+1.0
! IF (MeltFracCrockN2(I,J,K)>.4) THEN
!    TotalEruptMelt5=TotalEruptMelt5+MeltFracCrockN2(I,J,K)
!  END IF

! END IF

! IF (MaterialSwitch(I,J,K)==6) Then
!  TotalMelt6=TotalMelt6+MeltFracCrockN2(I,J,K)
!  TotalSMelt=TotalSMelt+MeltFracCrockN2(I,J,K)
!IF (MeltFracCrockN2(I,J,K)>.01) ExtentMelt=ExtentMelt+1.0
! IF (MeltFracCrockN2(I,J,K)>.4) THEN
!    TotalEruptMelt6=TotalEruptMelt6+MeltFracCrockN2(I,J,K)
!  END IF

! END IF


! IF (MaterialSwitch(I,J,K)==11) Then
!  TotalMelt11=TotalMelt11+MeltFracCrockN2(I,J,K)
!  TotalSMelt=TotalSMelt+MeltFracCrockN2(I,J,K)

!!Find center
!TotalCount=TotalCount+1
!DepthVar=DepthVar+J+(JSURF-JSRF(I,K))   ! (2026-12-18) so JSURF-JAVG is the mean depth below the local ground

!!bin in .1 to .2
!IF (MeltFracCrockN2(I,J,K)>.1 .and. MeltFracCrockN2(I,J,K)<.3) THEN
!LOW_BIN=LOW_BIN+MeltFracCrockN2(I,J,K)
!END IF

!!bin in .1 to .2
!IF (MeltFracCrockN2(I,J,K)>.7 .and. MeltFracCrockN2(I,J,K)<.9) THEN
!HIGH_BIN=HIGH_BIN+MeltFracCrockN2(I,J,K)
!END IF



!IF (MeltFracCrockN2(I,J,K)>.01) ExtentMelt=ExtentMelt+1.0
! IF (MeltFracCrockN2(I,J,K)>.4) THEN
!    TotalEruptMelt11=TotalEruptMelt11+MeltFracCrockN2(I,J,K)
!  END IF

! END IF

! END DO
!END DO
!END DO

IF (LOW_BIN>0) THEN
 RATIO_MELT=HIGH_BIN/LOW_BIN
ELSE
 RATIO_MELT=0
END IF

IF (TotalCount>1) THEN
JAVG=DepthVar/TotalCount
DEPTHAVG=(REAL(JSURF-JAVG))*DY
ELSE
DEPTHAVG=0.0
END IF



write(919999,202) ZZ*DeltaTime/(86400.*365.),TotalMelt11*deltaX*deltaY*deltaZ, DEPTHAVG,RATIO_MELT



write(497,*) TotalSMelt*deltaX*deltaY*deltaZ
write(498,*) TotalMMelt*deltaX*deltaY*deltaZ


write(111001,300) TotalMelt1*deltaX*deltaY*deltaZ
write(111002,300) TotalMelt2*deltaX*deltaY*deltaZ
write(111003,300) TotalMelt3*deltaX*deltaY*deltaZ
write(111004,300) TotalMelt4*deltaX*deltaY*deltaZ
write(111005,300) TotalMelt5*deltaX*deltaY*deltaZ
write(111006,300) TotalMelt6*deltaX*deltaY*deltaZ
write(111011,300) TotalMelt11*deltaX*deltaY*deltaZ
write(111012,300) (TotalSMelt+TotalMMelt)*deltaX*deltaY*deltaZ
write(111013,300) (ExtentMelt)*deltaX*deltaY*deltaZ

write(311001,300) TotalEruptMelt1*deltaX*deltaY*deltaZ
write(311002,300) TotalEruptMelt2*deltaX*deltaY*deltaZ
write(311003,300) TotalEruptMelt3*deltaX*deltaY*deltaZ
write(311004,300) TotalEruptMelt4*deltaX*deltaY*deltaZ
write(311005,300) TotalEruptMelt5*deltaX*deltaY*deltaZ
write(311006,300) TotalEruptMelt6*deltaX*deltaY*deltaZ
write(311011,300) TotalEruptMelt11*deltaX*deltaY*deltaZ

write(400001,300) kcond(BASE_X/2,JSRF(BASE_X/2,BASE_Z/2),BASE_Z/2)*(newA(BASE_X/2,JSRF(BASE_X/2,BASE_Z/2)-3,BASE_Z/2)-&
   newA(BASE_X/2,JSRF(BASE_X/2,BASE_Z/2)-2,BASE_Z/2))/DeltaY   ! center column ground (2026-12-18)

!write(506,*) AreaInterface

!END IF

!This is currently deactivated for high frequency
!New Section of Code to write out filtered output for forward geophysics
! IF first timestep, or change of greater than 25% in TotalMelt11 writeout

! formats used in this routine
202 FORMAT(4F40.14)
300 FORMAT(1F40.15)
END SUBROUTINE melt_statistics
