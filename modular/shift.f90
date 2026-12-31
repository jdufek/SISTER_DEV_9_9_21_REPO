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
!   (2026-12-30) shift_zrow (below) moves them along z: keep all three in step.
!   (2026-12-30) copy_cell (end of file, lower-crust creep) copies one cell: keep all four in step.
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


!----------------------------------------------------------------------------!
! shift_zrow (added 2026-12-30): move material along z within one row
!   (sI,sJ), for the z share of the sill side room. SRC(K) is the cell whose
!   contents end up in cell K, as in shift_column. Same array list as
!   shift_column and shift_row: keep the three in step.
!----------------------------------------------------------------------------!
SUBROUTINE shift_zrow(sI,sJ,SRC)
USE run
IMPLICIT NONE
INTEGER,INTENT(IN)::sI,sJ
INTEGER,INTENT(IN)::SRC(BASE_Z)
MaterialSwitch(sI,sJ,:)=MaterialSwitch(sI,sJ,SRC)
oldA(sI,sJ,:)=oldA(sI,sJ,SRC)
newA(sI,sJ,:)=newA(sI,sJ,SRC)
Temp(sI,sJ,:)=Temp(sI,sJ,SRC)
MAXTEMP(sI,sJ,:)=MAXTEMP(sI,sJ,SRC)
MeltFracDikeN1(sI,sJ,:)=MeltFracDikeN1(sI,sJ,SRC)
MeltFracDikeN2(sI,sJ,:)=MeltFracDikeN2(sI,sJ,SRC)
MeltFracDikeN3(sI,sJ,:)=MeltFracDikeN3(sI,sJ,SRC)
MeltFracCrockN1(sI,sJ,:)=MeltFracCrockN1(sI,sJ,SRC)
MeltFracCrockN2(sI,sJ,:)=MeltFracCrockN2(sI,sJ,SRC)
MeltFracCrockN3(sI,sJ,:)=MeltFracCrockN3(sI,sJ,SRC)
UCMARK(sI,sJ,:)=UCMARK(sI,sJ,SRC)   ! (2026-12-19) upper-crust marker
SEDMARK(sI,sJ,:)=SEDMARK(sI,sJ,SRC)   ! (2026-12-20) sediment marker
POROSITY(sI,sJ,:)=POROSITY(sI,sJ,SRC)   ! (2026-12-20) moves with the rock (it stayed in place before)
IF (CHAMBER_MODE==1) THEN   ! (2026-12-21) chamber fields move with the rock
 PEX(sI,sJ,:)=PEX(sI,sJ,SRC); CHW(sI,sJ,:)=CHW(sI,sJ,SRC); CHC(sI,sJ,:)=CHC(sI,sJ,SRC); CHRHO(sI,sJ,:)=CHRHO(sI,sJ,SRC)
 CHPREV(sI,sJ,:)=CHPREV(sI,sJ,SRC); CHNEW(sI,sJ,:)=CHNEW(sI,sJ,SRC); CHSV(sI,sJ,:)=CHSV(sI,sJ,SRC)   ! CHSV 2026-12-22
END IF
IF (STRESS_MODE==1) SIGT(sI,sJ,:)=SIGT(sI,sJ,SRC)   ! (2026-12-24) tectonic stress moves with the rock
END SUBROUTINE shift_zrow


!----------------------------------------------------------------------------!
! copy_cell (added 2026-12-30, creep.f90): copy every array that moves with the material (the list of
!   shift_column) from cell (fI,fJ,fK) to cell (tI,tJ,tK).
!----------------------------------------------------------------------------!
SUBROUTINE copy_cell(fI,fJ,fK,tI,tJ,tK)
USE run
IMPLICIT NONE
INTEGER,INTENT(IN)::fI,fJ,fK,tI,tJ,tK
MaterialSwitch(tI,tJ,tK)=MaterialSwitch(fI,fJ,fK)
oldA(tI,tJ,tK)=oldA(fI,fJ,fK)
newA(tI,tJ,tK)=newA(fI,fJ,fK)
Temp(tI,tJ,tK)=Temp(fI,fJ,fK)
MAXTEMP(tI,tJ,tK)=MAXTEMP(fI,fJ,fK)
MeltFracDikeN1(tI,tJ,tK)=MeltFracDikeN1(fI,fJ,fK)
MeltFracDikeN2(tI,tJ,tK)=MeltFracDikeN2(fI,fJ,fK)
MeltFracDikeN3(tI,tJ,tK)=MeltFracDikeN3(fI,fJ,fK)
MeltFracCrockN1(tI,tJ,tK)=MeltFracCrockN1(fI,fJ,fK)
MeltFracCrockN2(tI,tJ,tK)=MeltFracCrockN2(fI,fJ,fK)
MeltFracCrockN3(tI,tJ,tK)=MeltFracCrockN3(fI,fJ,fK)
UCMARK(tI,tJ,tK)=UCMARK(fI,fJ,fK)
SEDMARK(tI,tJ,tK)=SEDMARK(fI,fJ,fK)
POROSITY(tI,tJ,tK)=POROSITY(fI,fJ,fK)
IF (CHAMBER_MODE==1) THEN
 PEX(tI,tJ,tK)=PEX(fI,fJ,fK); CHW(tI,tJ,tK)=CHW(fI,fJ,fK); CHC(tI,tJ,tK)=CHC(fI,fJ,fK); CHRHO(tI,tJ,tK)=CHRHO(fI,fJ,fK)
 CHPREV(tI,tJ,tK)=CHPREV(fI,fJ,fK); CHNEW(tI,tJ,tK)=CHNEW(fI,fJ,fK); CHSV(tI,tJ,tK)=CHSV(fI,fJ,fK)
END IF
IF (STRESS_MODE==1) SIGT(tI,tJ,tK)=SIGT(fI,fJ,fK)
END SUBROUTINE copy_cell
