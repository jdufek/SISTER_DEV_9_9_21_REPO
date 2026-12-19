!----------------------------------------------------------------------------!
! melt_statistics: Melt volumes, depth statistics and time-series output
! Moved verbatim from Sisters_BIN_2.f90 lines 6476-6660 (commit 3a8d90d).
!----------------------------------------------------------------------------!
SUBROUTINE melt_statistics
USE run
IMPLICIT NONE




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

DO I=2,BASE_X-1
 DO J=2,BASE_Y-1
  DO K=2,BASE_Z-1
 IF (MaterialSwitch(I,J,K)==1) Then 
  TotalMelt1=TotalMelt1+MeltFracCrockN2(I,J,K)
  TotalSMelt=TotalSMelt+MeltFracCrockN2(I,J,K)
IF (MeltFracCrockN2(I,J,K)>.01) ExtentMelt=ExtentMelt+1.0

  IF (MeltFracCrockN2(I,J,K)>.4) THEN
    TotalEruptMelt1=TotalEruptMelt1+MeltFracCrockN2(I,J,K)
  END IF

 END IF

  IF (MaterialSwitch(I,J,K)==2) Then 
  TotalMelt2=TotalMelt2+MeltFracDikeN2(I,J,K)
  TotalMMelt=TotalMMelt+MeltFracDikeN2(I,J,K)
IF (MeltFracDikeN2(I,J,K)>.01) ExtentMelt=ExtentMelt+1.0  
 IF (MeltFracDikeN2(I,J,K)>.4) THEN
    TotalEruptMelt2=TotalEruptMelt2+MeltFracDikeN2(I,J,K)
  END IF

 END IF

 IF (MaterialSwitch(I,J,K)==3) Then 
  TotalMelt3=TotalMelt3+MeltFracCrockN2(I,J,K)
  TotalSMelt=TotalSMelt+MeltFracCrockN2(I,J,K)
IF (MeltFracCrockN2(I,J,K)>.01) ExtentMelt=ExtentMelt+1.0
 IF (MeltFracCrockN2(I,J,K)>.4) THEN
    TotalEruptMelt3=TotalEruptMelt3+MeltFracCrockN2(I,J,K)
  END IF
 END IF
    
 IF (MaterialSwitch(I,J,K)==4) Then
  TotalMelt4=TotalMelt4+MeltFracCrockN2(I,J,K)
  TotalSMelt=TotalSMelt+MeltFracCrockN2(I,J,K)
IF (MeltFracCrockN2(I,J,K)>.01) ExtentMelt=ExtentMelt+1.0
 IF (MeltFracCrockN2(I,J,K)>.4) THEN
    TotalEruptMelt4=TotalEruptMelt4+MeltFracCrockN2(I,J,K)
  END IF

 END IF

 IF (MaterialSwitch(I,J,K)==5) Then
  TotalMelt5=TotalMelt5+MeltFracCrockN2(I,J,K)
  TotalSMelt=TotalSMelt+MeltFracCrockN2(I,J,K)
IF (MeltFracCrockN2(I,J,K)>.01) ExtentMelt=ExtentMelt+1.0
 IF (MeltFracCrockN2(I,J,K)>.4) THEN
    TotalEruptMelt5=TotalEruptMelt5+MeltFracCrockN2(I,J,K)
  END IF

 END IF

 IF (MaterialSwitch(I,J,K)==6) Then
  TotalMelt6=TotalMelt6+MeltFracCrockN2(I,J,K)
  TotalSMelt=TotalSMelt+MeltFracCrockN2(I,J,K)
IF (MeltFracCrockN2(I,J,K)>.01) ExtentMelt=ExtentMelt+1.0
 IF (MeltFracCrockN2(I,J,K)>.4) THEN
    TotalEruptMelt6=TotalEruptMelt6+MeltFracCrockN2(I,J,K)
  END IF

 END IF


 IF (MaterialSwitch(I,J,K)==11) Then
  TotalMelt11=TotalMelt11+MeltFracCrockN2(I,J,K)
  TotalSMelt=TotalSMelt+MeltFracCrockN2(I,J,K)

!Find center
TotalCount=TotalCount+1
DepthVar=DepthVar+J+(JSURF-JSRF(I,K))   ! (2026-12-18) so JSURF-JAVG is the mean depth below the local ground

!bin in .1 to .2
IF (MeltFracCrockN2(I,J,K)>.1 .and. MeltFracCrockN2(I,J,K)<.3) THEN
LOW_BIN=LOW_BIN+MeltFracCrockN2(I,J,K)
END IF

!bin in .1 to .2
IF (MeltFracCrockN2(I,J,K)>.7 .and. MeltFracCrockN2(I,J,K)<.9) THEN
HIGH_BIN=HIGH_BIN+MeltFracCrockN2(I,J,K)
END IF



IF (MeltFracCrockN2(I,J,K)>.01) ExtentMelt=ExtentMelt+1.0
 IF (MeltFracCrockN2(I,J,K)>.4) THEN
    TotalEruptMelt11=TotalEruptMelt11+MeltFracCrockN2(I,J,K)
  END IF

 END IF

 END DO
END DO
END DO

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
