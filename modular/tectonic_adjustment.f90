!----------------------------------------------------------------------------!
! tectonic_adjustment: Rifting / compression and sedimentation
! Moved verbatim from Sisters_BIN_2.f90 lines 2268-2406 (commit 3a8d90d).
!----------------------------------------------------------------------------!
SUBROUTINE tectonic_adjustment
USE run
IMPLICIT NONE


TectonicZone=int(TECTONIC_REGION/deltaX)

TRATE_ADJUST=TRATE_ADJUST+TRATE

DO WHILE (TRATE_ADJUST>deltaY)
TRATE_ADJUST=0.0
TectonicWidth=TectonicWidth+4

IF (TectonicWidth>TectonicZone) THEN
 TectonicWidth=TectonicZone
END IF

   DO II=1,BASE_X
    DO JJ=1,BASE_Y
     DO KK=1,BASE_Z
     MaterialSwitchC(II,JJ,KK)=MaterialSwitch(II,JJ,KK)
     MaterialSwitchC_B(II,JJ,KK)=MaterialSwitch_B(II,JJ,KK)
     oldAC(II,JJ,KK)=oldA(II,JJ,KK)
     newAC(II,JJ,KK)=newA(II,JJ,KK)
     TempC(II,JJ,KK)=Temp(II,JJ,KK)
     MeltFracDikeN1C(II,JJ,KK)=MeltFracDikeN1(II,JJ,KK)
     MeltFracCrockN1C(II,JJ,KK)=MeltFracCrockN1(II,JJ,KK)
     MeltFracDikeN2C(II,JJ,KK)=MeltFracDikeN2(II,JJ,KK)
     MeltFracCrockN2C(II,JJ,KK)=MeltFracCrockN2(II,JJ,KK)
     MeltFracDikeN3C(II,JJ,KK)=MeltFracDikeN3(II,JJ,KK)
     MeltFracCrockN3C(II,JJ,KK)=MeltFracCrockN3(II,JJ,KK)
   END DO
END DO
END DO

IF (TECTONIC_RATE<0.0) THEN
DO II=(BASE_X/2)-(TectonicWidth/2),(BASE_X/2)+(TectonicWidth/2)
 DO JJ=2,BASE_Y
  DO KK=1,BASE_Z
     MaterialSwitch(II,JJ,KK)=MaterialSwitchC(II,JJ-1,KK)
     MaterialSwitch_B(II,JJ,KK)=MaterialSwitchC_B(II,JJ-1,KK)
     oldA(II,JJ,KK)=oldAC(II,JJ-1,KK)
     newA(II,JJ,KK)=newAC(II,JJ-1,KK)
     Temp(II,JJ,KK)=TempC(II,JJ-1,KK)
     MeltFracDikeN1(II,JJ,KK)=MeltFracDikeN1C(II,JJ-1,KK)
     MeltFracCrockN1(II,JJ,KK)=MeltFracCrockN1C(II,JJ-1,KK)
     MeltFracDikeN2(II,JJ,KK)=MeltFracDikeN2C(II,JJ-1,KK)
     MeltFracCrockN2(II,JJ,KK)=MeltFracCrockN2C(II,JJ-1,KK)
     MeltFracDikeN3(II,JJ,KK)=MeltFracDikeN3C(II,JJ-1,KK)
     MeltFracCrockN3(II,JJ,KK)=MeltFracCrockN3C(II,JJ-1,KK)
 END DO
END DO
END DO
END IF


IF (TECTONIC_RATE>0.0) THEN
DO II=(BASE_X/2)-(TectonicWidth/2),(BASE_X/2)+(TectonicWidth/2)
 DO JJ=2,BASE_Y-1
   DO KK=1,BASE_Z
     MaterialSwitch(II,JJ,KK)=MaterialSwitchC(II,JJ+1,KK)
    MaterialSwitch_B(II,JJ,KK)=MaterialSwitchC_B(II,JJ+1,KK)
      oldA(II,JJ,KK)=oldAC(II,JJ+1,KK)
     newA(II,JJ,KK)=newAC(II,JJ+1,KK)
     Temp(II,JJ,KK)=TempC(II,JJ+1,KK)
     MeltFracDikeN1(II,JJ,KK)=MeltFracDikeN1C(II,JJ+1,KK)
     MeltFracCrockN1(II,JJ,KK)=MeltFracCrockN1C(II,JJ+1,KK)
     MeltFracDikeN2(II,JJ,KK)=MeltFracDikeN2C(II,JJ+1,KK)
     MeltFracCrockN2(II,JJ,KK)=MeltFracCrockN2C(II,JJ+1,KK)
     MeltFracDikeN3(II,JJ,KK)=MeltFracDikeN3C(II,JJ+1,KK)
     MeltFracCrockN3(II,JJ,KK)=MeltFracCrockN3C(II,JJ+1,KK)
 END DO
 END DO
END DO
END IF


END DO
!While Loop (tectonics)


!Sedimentation

SedZone=int(SED_REGION/deltaX)

SRATE_ADJUST=SRATE_ADJUST+SRATE

DO WHILE (SRATE_ADJUST>deltaY)
SRATE_ADJUST=0.0
SedWidth=SedWidth+4

IF (SedWidth>SedZone) THEN
 SedWidth=SedZone
END IF


   DO II=1,BASE_X
    DO JJ=1,BASE_Y
     DO KK=1,BASE_Z
     MaterialSwitchC(II,JJ,KK)=MaterialSwitch(II,JJ,KK)
    MaterialSwitchC_B(II,JJ,KK)=MaterialSwitch_B(II,JJ,KK)
     oldAC(II,JJ,KK)=oldA(II,JJ,KK)
     newAC(II,JJ,KK)=newA(II,JJ,KK)
     TempC(II,JJ,KK)=Temp(II,JJ,KK)
     MeltFracDikeN1C(II,JJ,KK)=MeltFracDikeN1(II,JJ,KK)
     MeltFracCrockN1C(II,JJ,KK)=MeltFracCrockN1(II,JJ,KK)
     MeltFracDikeN2C(II,JJ,KK)=MeltFracDikeN2(II,JJ,KK)
     MeltFracCrockN2C(II,JJ,KK)=MeltFracCrockN2(II,JJ,KK)
     MeltFracDikeN3C(II,JJ,KK)=MeltFracDikeN3(II,JJ,KK)
     MeltFracCrockN3C(II,JJ,KK)=MeltFracCrockN3(II,JJ,KK)
   END DO
 END DO
END DO

IF (SED_RATE>0.0) THEN
DO II=(BASE_X/2)-(SedWidth/2),(BASE_X/2)+(SedWidth/2)
 DO JJ=2,BASE_Y-1
   DO KK=1,BASE_Z
     MaterialSwitch(II,JJ,KK)=MaterialSwitchC(II,JJ+1,KK)
    MaterialSwitch_B(II,JJ,KK)=MaterialSwitchC_B(II,JJ+1,KK)
      oldA(II,JJ,KK)=oldAC(II,JJ+1,KK)
     newA(II,JJ,KK)=newAC(II,JJ+1,KK)
     Temp(II,JJ,KK)=TempC(II,JJ+1,KK)
     MeltFracDikeN1(II,JJ,KK)=MeltFracDikeN1C(II,JJ+1,KK)
     MeltFracCrockN1(II,JJ,KK)=MeltFracCrockN1C(II,JJ+1,KK)
     MeltFracDikeN2(II,JJ,KK)=MeltFracDikeN2C(II,JJ+1,KK)
     MeltFracCrockN2(II,JJ,KK)=MeltFracCrockN2C(II,JJ+1,KK)
     MeltFracDikeN3(II,JJ,KK)=MeltFracDikeN3C(II,JJ+1,KK)
     MeltFracCrockN3(II,JJ,KK)=MeltFracCrockN3C(II,JJ+1,KK)
 END DO
END DO
END DO
END IF


END DO
!While Loop (seds)



!WRITE(10000,*) ZZ

END SUBROUTINE tectonic_adjustment
