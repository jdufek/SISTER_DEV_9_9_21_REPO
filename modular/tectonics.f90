!----------------------------------------------------------------------------!
! tectonics (added 2026-12-19, design step 8): extension and compression along x, depth-dependent pure shear.
!
! Three layers stretch (or shorten) horizontally at their own rates (INPUT TECTONIC_RATES, m/yr, + extension,
! - compression; total opening across the domain width W):
!   1 upper crust: rock above UPPER_CRUST_DEPTH below the ground at the start (marker UCMARK, moves with the rock),
!   2 lower crust: the other crust (down to the Moho, the top of the mantle material),
!   3 mantle (MANTLE_MAT) down to the base of the domain.
! Equal rates give uniform (McKenzie) stretching; different rates give crustal (upper vs lower crust) or
! lithospheric (crust vs mantle) depth-dependent thinning (Royden and Keen 1980; Svartman Dias et al. 2016).
! A file TECTONIC_HISTORY in the run folder (lines: time_yr v_upper v_lower v_mantle; # comments) overrides the
! INPUT rates, linear in time between its lines and constant outside them.
!
! Whole-cell moves (no interpolation, so no numerical smearing of temperature, melt or material):
!  - horizontal: each time a layer's opening adds up to one cell width (deltaX) the layer gains a column: in every
!    row of the layer (the layer of a row is taken at the insertion column) the cells on the far side of an
!    insertion column, away from the center, move out by one cell; the edge cell leaves the domain. Compression:
!    the cell at the column is removed, the far side moves in and the edge cell is repeated (far field).
!    Insertion columns follow a golden-ratio sequence over each half, alternating sides, so the displacement is
!    on average proportional to the distance from the center (uniform strain).
!  - vertical (volume): each column gained removes NROWS/BASE_X rows of the layer (NROWS: its rows at the center
!    column); a whole row of the layer is removed in every column when that adds up to one (a row at a
!    golden-ratio fraction of the layer's thickness), so a layer's thickness follows H0*exp(-opening/W).
!    Compression repeats a row.
!  - Airy isostasy closes each removed row from above (everything above moves down one row, air enters at the
!    top) or from below (everything below moves up one row, mantle enters at the base), in the proportion
!    (rho_mantle - rho_row)/rho_mantle from above, the rest from below (densities: the lithostatic crystal
!    densities, pressure.f90). Crust: the ground moves about 10-15 % of the thickness change; mantle rows close
!    from below (no change at the ground; hot mantle comes up). Compression pushes up or down in the same
!    proportion (the top row must be air: AIR_THICKNESS must leave room; the crustal root must stay above the base
!    of the grid: the run stops if the crust reaches it).
!  - entering cells: at the base the bottom row is repeated, one row warmer by the starting geotherm's gradient at
!    the base (TECT_G0, the geotherm continues below the domain; a fixed gradient, so repeated inflow cannot follow
!    a transient or inverted gradient), at most TECT_TASTH (1330 C, the asthenosphere), and BOTTOM_BC=1 takes the
!    new bottom temperature; at the top air; at the x sides (compression) the edge column (the far field).
!    The mantle does not melt (melt_curve.f90 mc_has).
!  - every array that moves with the rock moves (shift_column, shift_row; UCMARK; HRAD, the radiogenic heat), and
!    the stored side and bottom temperatures of the boundaries move with the rows.
! Needs air rows (AIR_THICKNESS > 0). Writes TECTONICS_INFO.
!----------------------------------------------------------------------------!
SUBROUTINE init_tectonics
USE run
IMPLICIT NONE
INTEGER::tI,tJ,tK,t_ios,t_n
DOUBLE PRECISION::t_r(4)
CHARACTER(LEN=200)::t_line
! upper-crust marker: rock above UPPER_CRUST_DEPTH below the ground of its column
UCMARK=0
DO tK=1,BASE_Z
 DO tI=1,BASE_X
  DO tJ=1,JSRF(tI,tK)
   IF (MaterialSwitch(tI,tJ,tK)==AIR_MAT .OR. MaterialSwitch(tI,tJ,tK)==MANTLE_MAT) CYCLE
   IF ((REAL(JSRF(tI,tK)-tJ)+0.5)*deltaY<UPPER_CRUST_DEPTH) UCMARK(tI,tJ,tK)=1
  END DO
 END DO
END DO
! optional rate history
TH_N=0
OPEN(770011,FILE='TECTONIC_HISTORY',STATUS='OLD',IOSTAT=t_ios)
IF (t_ios==0) THEN
 t_n=0
 DO
  READ(770011,'(A)',IOSTAT=t_ios) t_line
  IF (t_ios/=0) EXIT
  IF (LEN_TRIM(t_line)==0 .OR. t_line(1:1)=='#') CYCLE
  t_n=t_n+1
 END DO
 ALLOCATE(TH_T(t_n),TH_V(3,t_n))
 REWIND(770011)
 t_n=0
 DO
  READ(770011,'(A)',IOSTAT=t_ios) t_line
  IF (t_ios/=0) EXIT
  IF (LEN_TRIM(t_line)==0 .OR. t_line(1:1)=='#') CYCLE
  READ(t_line,*,IOSTAT=t_ios) t_r
  IF (t_ios/=0) THEN
   WRITE(*,*) 'init_tectonics: TECTONIC_HISTORY lines must be: time_yr v_upper v_lower v_mantle'
   STOP 1
  END IF
  t_n=t_n+1
  TH_T(t_n)=t_r(1)
  TH_V(:,t_n)=t_r(2:4)
  IF (t_n>1) THEN
   IF (TH_T(t_n)<=TH_T(t_n-1)) THEN
    WRITE(*,*) 'init_tectonics: TECTONIC_HISTORY times must increase'
    STOP 1
   END IF
  END IF
 END DO
 CLOSE(770011)
 TH_N=t_n
END IF
TECT_ON=(ANY(TECTONIC_RATES/=0.0) .OR. TH_N>0)
IF (TECT_ON .AND. NAIR<=0) THEN
 WRITE(*,*) 'init_tectonics: extension/compression needs air rows above the ground (AIR_THICKNESS > 0)'
 STOP 1
END IF
IF (TECTONIC_RATE/=0.0) WRITE(*,*) 'init_tectonics: NOTE the old TECTONIC RATE line (strip shift) is no longer used;', &
   ' use TECTONIC_RATES'
TECT_OPEN=0.0; TECT_ROWS=0.0; TECT_SUB=0.0; TECT_CUM=0.0
TECT_NH=0; TECT_NV=0; TECT_NA=0; TECT_NB=0
OPEN(987675,FILE='TECTONICS_INFO')
WRITE(987675,'(A,3F10.5,A,F9.1,A)') '# TECTONIC_RATES (m/yr: upper crust, lower crust, mantle)',TECTONIC_RATES, &
   '  UPPER_CRUST_DEPTH',UPPER_CRUST_DEPTH,' m'
IF (TH_N>0) WRITE(987675,'(A,I4,A)') '# rates from TECTONIC_HISTORY (',TH_N,' lines)'
WRITE(987675,'(A,F10.1,A,F8.1,A)') '# domain width W ',REAL(BASE_X)*deltaX,' m, cell ',deltaX,' m'
WRITE(987675,'(A)') '# step time_yr opening_m(upper,lower,mantle) columns_gained(u,l,m) rows_removed(u,l,m) '// &
   'closed_from_above closed_from_below | center column: rows upper lower mantle, ground row, Moho row'
CALL tect_info
END SUBROUTINE init_tectonics


SUBROUTINE tectonics
USE run
IMPLICIT NONE
INTEGER::tL,t_nr,t_ev
DOUBLE PRECISION::t_v(3),t_dt,t_yr
INTEGER,EXTERNAL::tect_nrows
IF (.NOT. TECT_ON) RETURN
IF (.NOT. ALLOCATED(TECT_G0)) THEN   ! base gradient (C per row) of the geotherm at the first step (after any spin-up)
 ALLOCATE(TECT_G0(BASE_X,BASE_Z))
 TECT_G0=MAX(0.0D0,Temp(:,1,:)-Temp(:,2,:))
 WRITE(987675,'(A,F8.3,A,F7.1,A)') '# base inflow: starting base gradient',TECT_G0(BASE_X/2,BASE_Z/2), &
    ' C per row (center column), at most',TECT_TASTH,' C'
END IF
t_dt=DeltaTime/(86400.0*365.0)
t_yr=REAL(ZZ)*t_dt
CALL tect_rates(t_yr,t_v)
t_ev=0
DO tL=1,3
 TECT_OPEN(tL)=TECT_OPEN(tL)+t_v(tL)*t_dt
 TECT_CUM(tL)=TECT_CUM(tL)+t_v(tL)*t_dt
 DO WHILE (TECT_OPEN(tL)>=deltaX)
  TECT_OPEN(tL)=TECT_OPEN(tL)-deltaX
  t_nr=tect_nrows(tL)
  CALL tect_column(tL,1)
  TECT_ROWS(tL)=TECT_ROWS(tL)+REAL(t_nr)/REAL(BASE_X)
  t_ev=t_ev+1
 END DO
 DO WHILE (TECT_OPEN(tL)<=-deltaX)
  TECT_OPEN(tL)=TECT_OPEN(tL)+deltaX
  t_nr=tect_nrows(tL)
  CALL tect_column(tL,-1)
  TECT_ROWS(tL)=TECT_ROWS(tL)-REAL(t_nr)/REAL(BASE_X)
  t_ev=t_ev+1
 END DO
 DO WHILE (TECT_ROWS(tL)>=1.0)
  TECT_ROWS(tL)=TECT_ROWS(tL)-1.0
  CALL tect_row(tL,1)
  t_ev=t_ev+1
 END DO
 DO WHILE (TECT_ROWS(tL)<=-1.0)
  TECT_ROWS(tL)=TECT_ROWS(tL)+1.0
  CALL tect_row(tL,-1)
  t_ev=t_ev+1
 END DO
END DO
IF (t_ev>0 .OR. MOD(ZZ,100)==0) CALL tect_info
END SUBROUTINE tectonics


! rates (m/yr) of the three layers at time t_yr: INPUT, or TECTONIC_HISTORY interpolated
SUBROUTINE tect_rates(t_yr,t_v)
USE run
IMPLICIT NONE
DOUBLE PRECISION,INTENT(IN)::t_yr
DOUBLE PRECISION,INTENT(OUT)::t_v(3)
INTEGER::tn
DOUBLE PRECISION::tw
t_v=TECTONIC_RATES
IF (TH_N==0) RETURN
IF (t_yr<=TH_T(1)) THEN
 t_v=TH_V(:,1)
ELSE IF (t_yr>=TH_T(TH_N)) THEN
 t_v=TH_V(:,TH_N)
ELSE
 DO tn=1,TH_N-1
  IF (t_yr<TH_T(tn+1)) EXIT
 END DO
 tw=(t_yr-TH_T(tn))/(TH_T(tn+1)-TH_T(tn))
 t_v=(1.0-tw)*TH_V(:,tn)+tw*TH_V(:,tn+1)
END IF
END SUBROUTINE tect_rates


! layer of a cell: 0 air, 1 upper crust, 2 lower crust, 3 mantle
INTEGER FUNCTION tect_layer(lI,lJ,lK)
USE run
IMPLICIT NONE
INTEGER,INTENT(IN)::lI,lJ,lK
IF (MaterialSwitch(lI,lJ,lK)==AIR_MAT) THEN
 tect_layer=0
ELSE IF (MaterialSwitch(lI,lJ,lK)==MANTLE_MAT) THEN
 tect_layer=3
ELSE IF (UCMARK(lI,lJ,lK)==1) THEN
 tect_layer=1
ELSE
 tect_layer=2
END IF
END FUNCTION tect_layer


! rows of layer tL in the center column
INTEGER FUNCTION tect_nrows(tL)
USE run
IMPLICIT NONE
INTEGER,INTENT(IN)::tL
INTEGER::tJ
INTEGER,EXTERNAL::tect_layer
tect_nrows=0
DO tJ=1,BASE_Y
 IF (tect_layer(BASE_X/2,tJ,BASE_Z/2)==tL) tect_nrows=tect_nrows+1
END DO
END FUNCTION tect_nrows


! one column gained (tdir=1) or lost (tdir=-1) by layer tL
SUBROUTINE tect_column(tL,tdir)
USE run
IMPLICIT NONE
INTEGER,INTENT(IN)::tL,tdir
INTEGER::tI,tJ,tK,tc,tii,tside,tn
INTEGER::SRC(BASE_X)
DOUBLE PRECISION::tu
INTEGER,EXTERNAL::tect_layer
TECT_NH(tL)=TECT_NH(tL)+1
tn=TECT_NH(tL)
tu=MOD(DBLE(tn)*0.6180339887498949D0,1.0D0)
tside=1
IF (MOD(tn,2)==0) tside=-1
tc=BASE_X/2                                 ! the center lies between cells tc and tc+1
DO tI=1,BASE_X
 SRC(tI)=tI
END DO
IF (tside==1) THEN
 tii=MIN(BASE_X,tc+1+INT(tu*REAL(BASE_X-tc)))
 IF (tdir==1) THEN
  DO tI=tii+1,BASE_X
   SRC(tI)=tI-1
  END DO
 ELSE
  DO tI=tii,BASE_X-1
   SRC(tI)=tI+1
  END DO
 END IF
ELSE
 tii=MAX(1,tc-INT(tu*REAL(tc)))
 IF (tdir==1) THEN
  DO tI=1,tii-1
   SRC(tI)=tI+1
  END DO
 ELSE
  DO tI=2,tii
   SRC(tI)=tI-1
  END DO
 END IF
END IF
DO tK=1,BASE_Z
 DO tJ=1,BASE_Y
  IF (tect_layer(tii,tJ,tK)/=tL) CYCLE
  CALL shift_row(tJ,tK,SRC)
  IF (RADIOGENIC==1) HRAD(:,tJ,tK)=HRAD(SRC,tJ,tK)
  IF (tK==1) TB_ZLO(:,tJ)=TB_ZLO(SRC,tJ)
  IF (tK==BASE_Z) TB_ZHI(:,tJ)=TB_ZHI(SRC,tJ)
 END DO
END DO
END SUBROUTINE tect_column


! one row removed from (tdir=1) or repeated in (tdir=-1) layer tL, in every column
SUBROUTINE tect_row(tL,tdir)
USE run
IMPLICIT NONE
INTEGER,INTENT(IN)::tL,tdir
INTEGER::tI,tJ,tK,tn,tjb,tjt,tnl,tjr,tcnt
INTEGER::SRC(BASE_Y)
DOUBLE PRECISION::tu,t_rr,t_rm,t_fa,t1,t2
LOGICAL::t_above
INTEGER,EXTERNAL::tect_layer
DOUBLE PRECISION,EXTERNAL::litho_rho
TECT_NV(tL)=TECT_NV(tL)+1
tn=TECT_NV(tL)
tu=MOD(DBLE(tn)*0.6180339887498949D0,1.0D0)
! Airy split: mean lithostatic density of the rows to be removed (repeated) and of the bottom row
t_rr=0.0; t_rm=0.0; tcnt=0
DO tK=1,BASE_Z
 DO tI=1,BASE_X
  CALL tect_span(tI,tK,tL,tjb,tjt)
  IF (tjt<tjb) CYCLE
  tjr=tjb+MIN(tjt-tjb,INT(tu*REAL(tjt-tjb+1)))
  t_rr=t_rr+litho_rho(MaterialSwitch(tI,tjr,tK),POROSITY(tI,tjr,tK),LITHO_P(tI,tjr,tK)/1.0e8)
  t_rm=t_rm+litho_rho(MaterialSwitch(tI,1,tK),POROSITY(tI,1,tK),LITHO_P(tI,1,tK)/1.0e8)
  tcnt=tcnt+1
 END DO
END DO
IF (tcnt==0) RETURN
t_fa=MAX(0.0D0,MIN(1.0D0,(t_rm-t_rr)/t_rm))
TECT_SUB=TECT_SUB+t_fa
t_above=(TECT_SUB>=1.0)
IF (t_above) THEN
 TECT_SUB=TECT_SUB-1.0
 TECT_NA=TECT_NA+1
ELSE
 TECT_NB=TECT_NB+1
END IF
DO tK=1,BASE_Z
 DO tI=1,BASE_X
  CALL tect_span(tI,tK,tL,tjb,tjt)
  tnl=tjt-tjb+1
  IF (tnl<1) CYCLE
  tjr=tjb+MIN(tnl-1,INT(tu*REAL(tnl)))
  DO tJ=1,BASE_Y
   SRC(tJ)=tJ
  END DO
  IF (tdir==1 .AND. t_above) THEN          ! remove row tjr; above moves down, air enters at the top
   DO tJ=tjr,BASE_Y-1
    SRC(tJ)=tJ+1
   END DO
  ELSE IF (tdir==1) THEN                   ! remove row tjr; below moves up, the base row is repeated
   DO tJ=2,tjr
    SRC(tJ)=tJ-1
   END DO
  ELSE IF (t_above) THEN                   ! repeat row tjr; above moves up, the top (air) row leaves
   IF (MaterialSwitch(tI,BASE_Y,tK)/=AIR_MAT) THEN
    WRITE(*,*) 'tectonics: the ground reached the top of the grid; more AIR_THICKNESS is needed'
    STOP 1
   END IF
   DO tJ=tjr+1,BASE_Y
    SRC(tJ)=tJ-1
   END DO
  ELSE                                     ! repeat row tjr; below moves down, the base row leaves
   IF (tL<3 .AND. MaterialSwitch(tI,1,tK)/=MANTLE_MAT) THEN
    WRITE(*,*) 'tectonics: the thickening crust reached the base of the grid; a deeper domain is needed'
    STOP 1
   END IF
   DO tJ=1,tjr-1
    SRC(tJ)=tJ+1
   END DO
  END IF
  t1=newA(tI,1,tK)
  t2=MAX(t1,MIN(t1+TECT_G0(tI,tK),TECT_TASTH))   ! inflow temperature
  CALL shift_column(tI,tK,SRC)
  IF (RADIOGENIC==1) HRAD(tI,:,tK)=HRAD(tI,SRC,tK)
  IF (tdir==1 .AND. .NOT. t_above) THEN    ! the geotherm continues below the base
   newA(tI,1,tK)=t2
   oldA(tI,1,tK)=newA(tI,1,tK)
   Temp(tI,1,tK)=newA(tI,1,tK)
   MAXTEMP(tI,1,tK)=MAX(MAXTEMP(tI,1,tK),newA(tI,1,tK))
  END IF
  IF (tI==1) CALL tect_side(TB_XLO(:,tK),SRC,tdir==1 .AND. .NOT. t_above,TECT_G0(tI,tK))
  IF (tI==BASE_X) CALL tect_side(TB_XHI(:,tK),SRC,tdir==1 .AND. .NOT. t_above,TECT_G0(tI,tK))
  IF (tK==1) CALL tect_side(TB_ZLO(tI,:),SRC,tdir==1 .AND. .NOT. t_above,TECT_G0(tI,tK))
  IF (tK==BASE_Z) CALL tect_side(TB_ZHI(tI,:),SRC,tdir==1 .AND. .NOT. t_above,TECT_G0(tI,tK))
  IF (BOTTOM_BC==1 .AND. .NOT. t_above) TB_BOT(tI,tK)=newA(tI,1,tK)
 END DO
END DO
END SUBROUTINE tect_row


! stored boundary temperatures of one side column moved with its rows (warmer by the base gradient on inflow)
SUBROUTINE tect_side(sT,SRC,s_in,s_g)
USE run, ONLY: BASE_Y,TECT_TASTH
IMPLICIT NONE
DOUBLE PRECISION,INTENT(INOUT)::sT(BASE_Y)
INTEGER,INTENT(IN)::SRC(BASE_Y)
LOGICAL,INTENT(IN)::s_in
DOUBLE PRECISION,INTENT(IN)::s_g
DOUBLE PRECISION::s1
s1=sT(1)
sT=sT(SRC)
IF (s_in) sT(1)=MAX(s1,MIN(s1+s_g,TECT_TASTH))
END SUBROUTINE tect_side


! rows tjb..tjt of layer tL in column (sI,sK) (tjt<tjb: none); the layer's lowest and highest rows
SUBROUTINE tect_span(sI,sK,tL,tjb,tjt)
USE run
IMPLICIT NONE
INTEGER,INTENT(IN)::sI,sK,tL
INTEGER,INTENT(OUT)::tjb,tjt
INTEGER::sJ
INTEGER,EXTERNAL::tect_layer
tjb=BASE_Y+1; tjt=0
DO sJ=1,BASE_Y
 IF (tect_layer(sI,sJ,sK)==tL) THEN
  tjb=MIN(tjb,sJ); tjt=MAX(tjt,sJ)
 END IF
END DO
END SUBROUTINE tect_span


SUBROUTINE tect_info
USE run
IMPLICIT NONE
INTEGER::tJ,tn(0:3),tI,tK,tg
INTEGER,EXTERNAL::tect_layer
tI=BASE_X/2; tK=BASE_Z/2
tn=0
tg=0
DO tJ=1,BASE_Y
 tn(tect_layer(tI,tJ,tK))=tn(tect_layer(tI,tJ,tK))+1
 IF (tect_layer(tI,tJ,tK)/=0) tg=tJ
END DO
WRITE(987675,'(I8,F12.1,3F11.1,6I6,2I6,3X,3I5,2I6)') ZZ,REAL(ZZ)*DeltaTime/(86400.0*365.0),TECT_CUM,TECT_NH,TECT_NV, &
   TECT_NA,TECT_NB,tn(1),tn(2),tn(3),tg,tn(3)
FLUSH(987675)
END SUBROUTINE tect_info
