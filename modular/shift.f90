!----------------------------------------------------------------------------!
! shift_column (added 2026-12-18): move material within one column (sI,sK).
!   SRC(J) is the row whose contents end up in row J: every array that moves
!   with the material is gathered as A(sI,:,sK)=A(sI,SRC,sK) (the right-hand
!   side is read in full first, so any reordering is safe).
!   This is the one list of the arrays that move with material; intrusion
!   (sill push-down), eruption (compaction) and tectonic_adjustment (strip
!   shifts, sedimentation) all call this routine instead of keeping their
!   own copies and lists. Arrays that stay in place (not moved by any of the
!   three before either): kcond, cp, density, POROSITY, PRESSURE, the melt
!   composition fields, ERUPT_MARK, ...
!----------------------------------------------------------------------------!
SUBROUTINE shift_column(sI,sK,SRC)
USE run
IMPLICIT NONE
INTEGER,INTENT(IN)::sI,sK
INTEGER,INTENT(IN)::SRC(BASE_Y)
MaterialSwitch(sI,:,sK)=MaterialSwitch(sI,SRC,sK)
MaterialSwitch_B(sI,:,sK)=MaterialSwitch_B(sI,SRC,sK)
oldA(sI,:,sK)=oldA(sI,SRC,sK)
newA(sI,:,sK)=newA(sI,SRC,sK)
Temp(sI,:,sK)=Temp(sI,SRC,sK)
MAXTEMP(sI,:,sK)=MAXTEMP(sI,SRC,sK)
MeltFracDikeN1(sI,:,sK)=MeltFracDikeN1(sI,SRC,sK)
MeltFracDikeN2(sI,:,sK)=MeltFracDikeN2(sI,SRC,sK)
MeltFracDikeN3(sI,:,sK)=MeltFracDikeN3(sI,SRC,sK)
MeltFracCrockN1(sI,:,sK)=MeltFracCrockN1(sI,SRC,sK)
MeltFracCrockN2(sI,:,sK)=MeltFracCrockN2(sI,SRC,sK)
MeltFracCrockN3(sI,:,sK)=MeltFracCrockN3(sI,SRC,sK)
END SUBROUTINE shift_column
