!----------------------------------------------------------------------------!
! Lower-crust creep (added 2026-12-30): pressure-driven flow of hot, deep crust between columns.
!
! INPUT (optional line after EROSION_KAPPA): CREEP_ETA (Pa s; 0 or a missing line: off), and optionally
! CREEP_TMIN (C, default 600) and CREEP_TOP (m below the local ground, default 15000).
!
! Thin-channel flow (Kruse et al. 1991 JGR; Clark & Royden 2000 Geology; McKenzie et al. 2000 JGR): the volume
! flux per unit width between two columns is q = -(h^3/(12 eta)) dP/dx, where h is the thickness of the ductile
! channel (rows deeper than CREEP_TOP below the local ground and hotter than CREEP_TMIN; the face uses the smaller
! h of its two columns) and P is the pressure at the base of each column (LITHO_P of row 1, plus the carried
! fraction of a cell below). Columns without a channel exchange nothing; no flux through the grid sides.
!
! The exchange is made at the grid base, as mantle flow beneath the grid (the reverse of the downward share of
! sill room, which sends the lowest rows out through the base):
!   - a column that gains a whole cell rises by one row: everything moves up, and the new row 1 is a copy of
!     row 1 of the neighbor with the highest base pressure (the donor: usually mantle); a rock cell pushed past
!     the grid top leaves the grid (CREEP_TOP_OUT), as with the top outflow of sill room;
!   - a column that loses a whole cell drops by one row: row 1 leaves through the base and the top row becomes
!     air.
! So a light column (an intrusion keel, a thinned or heated root) is lifted and refilled from below, and a heavy
! one (under a dome or a sediment load) subsides. Each column carries the fraction of a cell not yet moved in
! CREEP_ACC (volume is conserved in CREEP_ACC plus the cells moved). Explicit sub-steps keep the diffusion
! stable: CREEP_NSUB = ceiling(largest sum of a column's face gains / 0.9), from the current channel thickness,
! every step.
! Viscosity is constant within the channel (no temperature dependence yet).
!
! The INFO file CREEP_INFO has one line per step: sub-steps, the thickest channel (km), cells gained and lost,
! rock cells out the top (this step), base pressure range (MPa) and totals.
!----------------------------------------------------------------------------!
SUBROUTINE init_creep
USE run
IMPLICIT NONE
CREEP_ON=(CREEP_ETA>0.0)
IF (.NOT. CREEP_ON) RETURN
ALLOCATE(CREEP_ACC(BASE_X,BASE_Z))
CREEP_ACC=0.0
OPEN(987682,FILE='CREEP_INFO')
WRITE(987682,'(A,ES11.4,A,F8.1,A,F9.1)') '# CREEP_ETA (Pa s)',CREEP_ETA,'  CREEP_TMIN (C)',CREEP_TMIN, &
     '  CREEP_TOP (m)',CREEP_TOP
WRITE(987682,'(A)') '# step time_yr nsub h_max_km cells_gained cells_lost rock_out_top (this step) | '// &
     'base P min max (MPa) | totals gained lost out_top'
END SUBROUTINE init_creep


SUBROUTINE creep
USE run
IMPLICIT NONE
INTEGER::cI,cJ,cK,cS,c_ns,c_top,c_dI,c_dK,c_ng,c_nl,c_no
INTEGER::c_src(BASE_Y)
DOUBLE PRECISION::c_p0(BASE_X,BASE_Z),c_rb(BASE_X,BASE_Z),c_h(BASE_X,BASE_Z)
DOUBLE PRECISION::c_cx(BASE_X,BASE_Z),c_cz(BASE_X,BASE_Z),c_d(BASE_X,BASE_Z)
DOUBLE PRECISION::c_p(BASE_X,BASE_Z),c_dt,c_hm,c_r,c_f,c_pmax
DOUBLE PRECISION,EXTERNAL::litho_rho
IF (.NOT. CREEP_ON) RETURN

CALL update_pressure          ! base pressure from the materials after this step's intrusion, eruption, erosion
c_dt=DeltaTime
DO cK=1,BASE_Z
 DO cI=1,BASE_X
  c_p0(cI,cK)=LITHO_P(cI,1,cK)
  ! pressure change at the base per cell gained (Pa): one more row-1 cell under the column
  c_rb(cI,cK)=litho_rho(MaterialSwitch(cI,1,cK),POROSITY(cI,1,cK),c_p0(cI,cK)/1.0e8)*9.81*DY
  c_ns=0
  DO cJ=2,JSRF(cI,cK)
   IF (DBLE(JSRF(cI,cK)-cJ)*DY>=CREEP_TOP .AND. Temp(cI,cJ,cK)>=CREEP_TMIN) c_ns=c_ns+1
  END DO
  c_h(cI,cK)=DBLE(c_ns)*DY
 END DO
END DO
! conductances (cells per Pa per full step) of the faces I+1/2 (c_cx) and K+1/2 (c_cz)
c_cx=0.0; c_cz=0.0; c_r=0.0
DO cK=1,BASE_Z
 DO cI=1,BASE_X
  IF (cI<BASE_X) THEN
   c_hm=MIN(c_h(cI,cK),c_h(cI+1,cK))
   c_cx(cI,cK)=c_hm**3/(12.0D0*CREEP_ETA)/DX*c_dt/(DX*DY)
  END IF
  IF (cK<BASE_Z) THEN
   c_hm=MIN(c_h(cI,cK),c_h(cI,cK+1))
   c_cz(cI,cK)=c_hm**3/(12.0D0*CREEP_ETA)/DZ*c_dt/(DZ*DY)
  END IF
 END DO
END DO
DO cK=1,BASE_Z
 DO cI=1,BASE_X
  c_f=c_cx(cI,cK)+c_cz(cI,cK)
  IF (cI>1) c_f=c_f+c_cx(cI-1,cK)
  IF (cK>1) c_f=c_f+c_cz(cI,cK-1)
  c_r=MAX(c_r,c_rb(cI,cK)*c_f)
 END DO
END DO
CREEP_NSUB=MAX(1,CEILING(c_r/0.9D0))
c_cx=c_cx/DBLE(CREEP_NSUB); c_cz=c_cz/DBLE(CREEP_NSUB)

DO cS=1,CREEP_NSUB
 c_p=c_p0+c_rb*CREEP_ACC
 c_d=0.0
 DO cK=1,BASE_Z
  DO cI=1,BASE_X
   IF (cI<BASE_X) THEN
    c_f=c_cx(cI,cK)*(c_p(cI+1,cK)-c_p(cI,cK))   ! into (cI,cK) when its neighbor is at higher pressure
    c_d(cI,cK)=c_d(cI,cK)+c_f
    c_d(cI+1,cK)=c_d(cI+1,cK)-c_f
   END IF
   IF (cK<BASE_Z) THEN
    c_f=c_cz(cI,cK)*(c_p(cI,cK+1)-c_p(cI,cK))
    c_d(cI,cK)=c_d(cI,cK)+c_f
    c_d(cI,cK+1)=c_d(cI,cK+1)-c_f
   END IF
  END DO
 END DO
 CREEP_ACC=CREEP_ACC+c_d
END DO

! whole cells
c_ng=0; c_nl=0; c_no=0
DO cK=1,BASE_Z
 DO cI=1,BASE_X
  c_top=JSRF(cI,cK)   ! top rock row as the column moves (update_surface then sets JSRF, JLOFF, ZSRF)
  ! gain: the column rises one row; row 1 from the donor
  DO WHILE (CREEP_ACC(cI,cK)>=0.5D0)
   CREEP_ACC(cI,cK)=CREEP_ACC(cI,cK)-1.0D0
   IF (c_top>=BASE_Y) c_no=c_no+1     ! the ground is at the grid top: its top rock cell leaves the grid
   c_src(1)=1
   DO cJ=2,BASE_Y
    c_src(cJ)=cJ-1
   END DO
   CALL shift_column(cI,cK,c_src)
   ! donor: the neighbor with the highest base pressure among those sharing a channel face
   c_dI=cI; c_dK=cK; c_pmax=-1.0D30
   IF (cI>1) THEN
    IF (c_cx(cI-1,cK)>0.0 .AND. c_p0(cI-1,cK)>c_pmax) THEN; c_dI=cI-1; c_dK=cK; c_pmax=c_p0(cI-1,cK); END IF
   END IF
   IF (cI<BASE_X) THEN
    IF (c_cx(cI,cK)>0.0 .AND. c_p0(cI+1,cK)>c_pmax) THEN; c_dI=cI+1; c_dK=cK; c_pmax=c_p0(cI+1,cK); END IF
   END IF
   IF (cK>1) THEN
    IF (c_cz(cI,cK-1)>0.0 .AND. c_p0(cI,cK-1)>c_pmax) THEN; c_dI=cI; c_dK=cK-1; c_pmax=c_p0(cI,cK-1); END IF
   END IF
   IF (cK<BASE_Z) THEN
    IF (c_cz(cI,cK)>0.0 .AND. c_p0(cI,cK+1)>c_pmax) THEN; c_dI=cI; c_dK=cK+1; c_pmax=c_p0(cI,cK+1); END IF
   END IF
   IF (c_dI/=cI .OR. c_dK/=cK) CALL copy_cell(c_dI,1,c_dK,cI,1,cK)
   c_top=MIN(c_top+1,BASE_Y)
   c_ng=c_ng+1
  END DO
  ! loss: row 1 leaves through the base, the column drops one row, the top row becomes air
  DO WHILE (CREEP_ACC(cI,cK)<-0.5D0 .AND. c_top>2)
   CREEP_ACC(cI,cK)=CREEP_ACC(cI,cK)+1.0D0
   DO cJ=1,BASE_Y-1
    c_src(cJ)=cJ+1
   END DO
   c_src(BASE_Y)=BASE_Y
   CALL shift_column(cI,cK,c_src)
   IF (c_top>=BASE_Y) CALL creep_air_cell(cI,BASE_Y,cK)   ! the copied top row was rock
   c_top=c_top-1
   c_nl=c_nl+1
  END DO
 END DO
END DO
CREEP_GAINED=CREEP_GAINED+c_ng
CREEP_LOST=CREEP_LOST+c_nl
CREEP_TOP_OUT=CREEP_TOP_OUT+c_no
WRITE(987682,'(I8,F12.1,I6,F8.2,3I7,2F10.2,3I10)') ZZ,DBLE(ZZ)*DeltaTime/(86400.0D0*365.0D0),CREEP_NSUB, &
     MAXVAL(c_h)/1000.0,c_ng,c_nl,c_no,MINVAL(c_p0)/1.0e6,MAXVAL(c_p0)/1.0e6,CREEP_GAINED,CREEP_LOST,CREEP_TOP_OUT
END SUBROUTINE creep


! a cell made air (as init_air and erosion do; also zeroes the tectonic stress)
SUBROUTINE creep_air_cell(aI,aJ,aK)
USE run
IMPLICIT NONE
INTEGER,INTENT(IN)::aI,aJ,aK
MaterialSwitch(aI,aJ,aK)=AIR_MAT
MaterialSwitchReal(aI,aJ,aK)=REAL(AIR_MAT)
SEDMARK(aI,aJ,aK)=0
POROSITY(aI,aJ,aK)=1.0
oldA(aI,aJ,aK)=AIR_TEMP
newA(aI,aJ,aK)=AIR_TEMP
Temp(aI,aJ,aK)=AIR_TEMP
MeltFracCrockN1(aI,aJ,aK)=0.0
MeltFracCrockN2(aI,aJ,aK)=0.0
MeltFracCrockN3(aI,aJ,aK)=0.0
MeltFracDikeN1(aI,aJ,aK)=0.0
MeltFracDikeN2(aI,aJ,aK)=0.0
MeltFracDikeN3(aI,aJ,aK)=0.0
IF (CHAMBER_MODE==1) THEN
 PEX(aI,aJ,aK)=0.0; CHW(aI,aJ,aK)=0.0; CHC(aI,aJ,aK)=0.0; CHNEW(aI,aJ,aK)=.FALSE.; CHSV(aI,aJ,aK)=0.0
END IF
IF (STRESS_MODE==1) SIGT(aI,aJ,aK)=0.0
END SUBROUTINE creep_air_cell
