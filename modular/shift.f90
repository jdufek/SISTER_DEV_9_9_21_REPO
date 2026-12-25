!----------------------------------------------------------------------------!
! shift_column (added 2026-12-18): move material within one column (sI,sK).
!   SRC(J) is the row whose contents end up in row J: every array that moves
!   with the material is gathered as A(sI,:,sK)=A(sI,SRC,sK) (the right-hand
!   side is read in full first, so any reordering is safe).
!   This is the one list of the arrays that move with material; intrusion
!   (sill push-down), eruption (compaction) and tectonic_adjustment (strip
!   shifts, sedimentation) all call this routine instead of keeping their
!   own copies and lists. Arrays that stay in place (not moved by any of the
!   three before either): kcond, cp, density, PRESSURE, the melt
!   composition fields, ERUPT_MARK, ... (2026-12-20) POROSITY now moves with the rock: rock moved into
!   former air cells (uplift, sill room up, column moves) took the air's porosity 1 (water density) before.
!   shift_row (below) moves the same arrays along x: keep the two lists in step.
!----------------------------------------------------------------------------!
SUBROUTINE shift_column(sI,sK,SRC)
USE run
IMPLICIT NONE
INTEGER,INTENT(IN)::sI,sK
INTEGER,INTENT(IN)::SRC(BASE_Y)
MaterialSwitch(sI,:,sK)=MaterialSwitch(sI,SRC,sK)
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
UCMARK(sI,:,sK)=UCMARK(sI,SRC,sK)   ! (2026-12-19) upper-crust marker
SEDMARK(sI,:,sK)=SEDMARK(sI,SRC,sK)   ! (2026-12-20) sediment marker
POROSITY(sI,:,sK)=POROSITY(sI,SRC,sK)   ! (2026-12-20) moves with the rock (it stayed in place before)
IF (CHAMBER_MODE==1) THEN   ! (2026-12-21) chamber fields move with the rock
 PEX(sI,:,sK)=PEX(sI,SRC,sK); CHW(sI,:,sK)=CHW(sI,SRC,sK); CHC(sI,:,sK)=CHC(sI,SRC,sK); CHRHO(sI,:,sK)=CHRHO(sI,SRC,sK)
 CHPREV(sI,:,sK)=CHPREV(sI,SRC,sK); CHNEW(sI,:,sK)=CHNEW(sI,SRC,sK); CHSV(sI,:,sK)=CHSV(sI,SRC,sK)   ! CHSV 2026-12-22
END IF
IF (STRESS_MODE==1) SIGT(sI,:,sK)=SIGT(sI,SRC,sK)   ! (2026-12-24) tectonic stress moves with the rock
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
UCMARK(:,sJ,sK)=UCMARK(SRC,sJ,sK)   ! (2026-12-19) upper-crust marker
SEDMARK(:,sJ,sK)=SEDMARK(SRC,sJ,sK)   ! (2026-12-20) sediment marker
POROSITY(:,sJ,sK)=POROSITY(SRC,sJ,sK)   ! (2026-12-20) moves with the rock (it stayed in place before)
IF (CHAMBER_MODE==1) THEN   ! (2026-12-21) chamber fields move with the rock
 PEX(:,sJ,sK)=PEX(SRC,sJ,sK); CHW(:,sJ,sK)=CHW(SRC,sJ,sK); CHC(:,sJ,sK)=CHC(SRC,sJ,sK); CHRHO(:,sJ,sK)=CHRHO(SRC,sJ,sK)
 CHPREV(:,sJ,sK)=CHPREV(SRC,sJ,sK); CHNEW(:,sJ,sK)=CHNEW(SRC,sJ,sK); CHSV(:,sJ,sK)=CHSV(SRC,sJ,sK)   ! CHSV 2026-12-22
END IF
IF (STRESS_MODE==1) SIGT(:,sJ,sK)=SIGT(SRC,sJ,sK)   ! (2026-12-24) tectonic stress moves with the rock
END SUBROUTINE shift_row
