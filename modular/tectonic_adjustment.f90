!----------------------------------------------------------------------------!
! tectonic_adjustment: Rifting / compression and sedimentation
! (2026-12-19) rifting/compression: tectonics.f90 (called from main); the strip shift below no longer runs.
! Moved verbatim from Sisters_BIN_2.f90 lines 2268-2406 (commit 3a8d90d).
!----------------------------------------------------------------------------!
SUBROUTINE tectonic_adjustment
USE run
IMPLICIT NONE
INTEGER::SH_SRC(BASE_Y)   ! (2026-12-18) source row of each row, for shift_column
!(2026-12-18) MAXTEMP now moves with the strip too (shift_column); it stayed in place before.


TectonicZone=int(TECTONIC_REGION/deltaX)

!(2026-12-19) the strip shift is replaced by tectonics.f90 (TECTONIC_RATES); the old TECTONIC RATE no longer moves it
!TRATE_ADJUST=TRATE_ADJUST+TRATE

DO WHILE (TRATE_ADJUST>deltaY)
TRATE_ADJUST=0.0
TectonicWidth=TectonicWidth+4

IF (TectonicWidth>TectonicZone) THEN
 TectonicWidth=TectonicZone
END IF

!(2026-12-18) no whole-domain copy: the strip columns are shifted by shift_column (shift.f90)

IF (TECTONIC_RATE<0.0) THEN
!Strip moves up one cell: row J takes row J-1 (row 1 keeps its contents)
DO II=(BASE_X/2)-(TectonicWidth/2),(BASE_X/2)+(TectonicWidth/2)
 DO KK=1,BASE_Z
  SH_SRC(1)=1
  DO JJ=2,BASE_Y
   SH_SRC(JJ)=JJ-1
  END DO
  CALL shift_column(II,KK,SH_SRC)
 END DO
END DO
END IF


IF (TECTONIC_RATE>0.0) THEN
!Strip moves down one cell: row J takes row J+1 for J=2..BASE_Y-1 (rows 1 and BASE_Y keep their contents)
DO II=(BASE_X/2)-(TectonicWidth/2),(BASE_X/2)+(TectonicWidth/2)
 DO KK=1,BASE_Z
  DO JJ=1,BASE_Y
   SH_SRC(JJ)=JJ
  END DO
  DO JJ=2,BASE_Y-1
   SH_SRC(JJ)=JJ+1
  END DO
  CALL shift_column(II,KK,SH_SRC)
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


!(2026-12-18) no whole-domain copy: the strip columns are shifted by shift_column (shift.f90)

IF (SED_RATE>0.0) THEN
!Strip moves down one cell: row J takes row J+1 for J=2..BASE_Y-1 (rows 1 and BASE_Y keep their contents)
DO II=(BASE_X/2)-(SedWidth/2),(BASE_X/2)+(SedWidth/2)
 DO KK=1,BASE_Z
  DO JJ=1,BASE_Y
   SH_SRC(JJ)=JJ
  END DO
  DO JJ=2,BASE_Y-1
   SH_SRC(JJ)=JJ+1
  END DO
  CALL shift_column(II,KK,SH_SRC)
 END DO
END DO
END IF


END DO
!While Loop (seds)



!WRITE(10000,*) ZZ

END SUBROUTINE tectonic_adjustment
