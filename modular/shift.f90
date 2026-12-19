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
!   shift_row (below) moves the same arrays along x: keep the two lists in step.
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
MANTLE(sI,:,sK)=MANTLE(sI,SRC,sK)   ! mantle marker (2026-12-18)
END SUBROUTINE shift_column


!----------------------------------------------------------------------------!
! shift_row (added 2026-12-18, step 5): move material along x within one row
!   (sJ,sK). SRC(I) is the cell whose contents end up in cell I, as in
!   shift_column. Same array list as shift_column: keep the two in step.
!----------------------------------------------------------------------------!
SUBROUTINE shift_row(sJ,sK,SRC)
USE run
IMPLICIT NONE
INTEGER,INTENT(IN)::sJ,sK
INTEGER,INTENT(IN)::SRC(BASE_X)
MaterialSwitch(:,sJ,sK)=MaterialSwitch(SRC,sJ,sK)
MaterialSwitch_B(:,sJ,sK)=MaterialSwitch_B(SRC,sJ,sK)
oldA(:,sJ,sK)=oldA(SRC,sJ,sK)
newA(:,sJ,sK)=newA(SRC,sJ,sK)
Temp(:,sJ,sK)=Temp(SRC,sJ,sK)
MAXTEMP(:,sJ,sK)=MAXTEMP(SRC,sJ,sK)
MeltFracDikeN1(:,sJ,sK)=MeltFracDikeN1(SRC,sJ,sK)
MeltFracDikeN2(:,sJ,sK)=MeltFracDikeN2(SRC,sJ,sK)
MeltFracDikeN3(:,sJ,sK)=MeltFracDikeN3(SRC,sJ,sK)
MeltFracCrockN1(:,sJ,sK)=MeltFracCrockN1(SRC,sJ,sK)
MeltFracCrockN2(:,sJ,sK)=MeltFracCrockN2(SRC,sJ,sK)
MeltFracCrockN3(:,sJ,sK)=MeltFracCrockN3(SRC,sJ,sK)
MANTLE(:,sJ,sK)=MANTLE(SRC,sJ,sK)
END SUBROUTINE shift_row
