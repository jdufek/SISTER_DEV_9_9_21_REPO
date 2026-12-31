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
! Localized thinning (INPUT TECTONIC_WIDTHS > 0 for a layer): the layer's strain rate across x is a Gaussian of
! that width (standard deviation) centered in the domain, eps(x) = v*g(x) with the integral of g over the width 1,
! so the center thins more than the edges (a rift neck); different widths per layer give the depth-dependent
! geometry of Svartman Dias et al. (2016, Fig. 1): e.g. a mantle zone narrower than the crust's. Width 0: uniform.
! A file TECTONIC_HISTORY in the run folder (lines: time_yr v_upper v_lower v_mantle; # comments) overrides the
! INPUT rates, linear in time between its lines and constant outside them.
!
! Whole-cell moves (no interpolation, so no numerical smearing of temperature, melt or material):
!  - horizontal: each time a layer's opening adds up to one cell width (deltaX) the layer gains a column: in every
!    row of the layer (the layer of a row is taken at the insertion column) the cells on the far side of an
!    insertion column, away from the center, move out by one cell; the edge cell leaves the domain. Compression:
!    the cell at the column is removed, the far side moves in and the edge cell is repeated (far field).
!    Insertion columns follow a golden-ratio sequence over each half, alternating sides, mapped through the
!    cumulative strain weight of that half, so the displacement is on average the integral of the strain rate from
!    the center (uniform strain: proportional to the distance). A row moves with the layer it belongs to in the far
!    field (the edge column of that side, before the layer's column moves; flat layers there), so each row moves once per
!    column gained even where the layer boundaries slope (horizontal velocity by depth band, an approximation).
!  - vertical (volume): each column gained removes NROWS/BASE_X rows of the layer (NROWS: its rows at the center
!    column); a whole row of the layer is removed in every column when that adds up to one (a row at a
!    golden-ratio fraction of the layer's thickness), so a layer's thickness follows H0*exp(-opening/W).
!    Compression repeats a row. Localized thinning: each column instead thins at its own rate, eps(x)*NROWS(x),
!    a row of that column removed when that adds up to one, with its own Airy split (local isostasy, no flexure);
!    these accumulators move with the rock in the column moves (positions fixed in x would thin columns unevenly as
!    the rock passes through them). All column moves of a step come before its vertical moves.
!  - flexural isostasy (INPUT ELASTIC_THICKNESS Te > 0, localized thinning): each removed (or repeated) row closes
!    from below, and adds its Airy deflection (rho_mantle - rho_row)/rho_mantle rows (TECT_Q, moving with the
!    rock) to its column. The column deflection is the Airy deflection spread along x by a thin elastic plate over
!    the mantle with air above (Turcotte and Schubert 2014, line load on an unbroken plate):
!    w(x) = sum over columns of q*dx*exp(-|x|/a)*(cos(|x|/a)+sin(|x|/a))/(2a), a = (4D/(rho_mantle*g))**0.25,
!    D = E*Te**3/(12*(1-nu**2)), E = 70 GPa, nu = 0.25, integrated over each cell so the weights add up to 1 (load
!    beyond the sides: the edge column's, the far field). Each column then moves down (rows move down one, the
!    base row leaves, air enters at the top) or up (rows move up one, base inflow, the top air row leaves) to the
!    nearest whole row of its deflection (TECT_S). Te -> 0 is local Airy; the flexure of uniform (width 0) layers
!    is their Airy split (a uniform load). No thermal (temperature) density: crystal densities only, as for Airy.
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
!(2026-12-30) SILL_ROOM side share along z not given: half along z without tectonics (no preferred horizontal
!direction), none with tectonics (the side room goes along x, the direction of extension or compression)
IF (ROOM_SIDE_Z<0.0) THEN
 IF (TECT_ON) THEN
  ROOM_SIDE_Z=0.0
 ELSE
  ROOM_SIDE_Z=0.5
 END IF
END IF
! strain weight of each column for each layer (1/m; uniform, or a Gaussian of width TECTONIC_WIDTHS centered in x)
ALLOCATE(TECT_GW(BASE_X,3),TECT_RC(BASE_X,BASE_Z,3),TECT_SC(BASE_X,BASE_Z),TECT_NC(BASE_X,BASE_Z,3))
ALLOCATE(TECT_BAND(BASE_Y,BASE_Z,2))
TECT_RC=0.0; TECT_SC=0.0; TECT_NC=0
DO tJ=1,3
 DO tI=1,BASE_X
  IF (TECTONIC_WIDTHS(tJ)>0.0) THEN
   TECT_GW(tI,tJ)=EXP(-0.5*(((REAL(tI)-0.5)*deltaX-0.5*REAL(BASE_X)*deltaX)/TECTONIC_WIDTHS(tJ))**2)
  ELSE
   TECT_GW(tI,tJ)=1.0
  END IF
 END DO
 t_r(1)=0.0   ! (the run module has a variable SUM, so no SUM intrinsic here)
 DO tI=1,BASE_X
  t_r(1)=t_r(1)+TECT_GW(tI,tJ)
 END DO
 TECT_GW(:,tJ)=TECT_GW(:,tJ)/(t_r(1)*deltaX)
END DO
! flexure weights (ELASTIC_THICKNESS > 0): fraction of a column's Airy deflection that lands d cells away
ALLOCATE(TECT_Q(BASE_X,BASE_Z),TECT_S(BASE_X,BASE_Z),TECT_FK(0:BASE_X-1),TECT_FL(BASE_X),TECT_FR(BASE_X))
TECT_Q=0.0; TECT_S=0; TECT_FK=0.0; TECT_FL=0.0; TECT_FR=0.0
TECT_FK(0)=1.0
IF (ELASTIC_THICKNESS>0.0) THEN
 t_r(1)=7.0D10*DBLE(ELASTIC_THICKNESS)**3/(12.0D0*(1.0D0-0.25D0**2))   ! flexural rigidity D (N m)
 TECT_ALPHA=(4.0D0*t_r(1)/(3229.0D0*9.81D0))**0.25D0                  ! flexural parameter (m), mantle density
 t_r(2)=0.5D0*deltaX/TECT_ALPHA
 TECT_FK(0)=1.0D0-EXP(-t_r(2))*COS(t_r(2))
 DO tI=1,BASE_X-1
  t_r(2)=(DBLE(tI)-0.5D0)*deltaX/TECT_ALPHA
  t_r(3)=(DBLE(tI)+0.5D0)*deltaX/TECT_ALPHA
  TECT_FK(tI)=0.5D0*(EXP(-t_r(2))*COS(t_r(2))-EXP(-t_r(3))*COS(t_r(3)))
 END DO
 DO tI=1,BASE_X
  t_r(2)=(DBLE(tI)-0.5D0)*deltaX/TECT_ALPHA
  t_r(3)=(DBLE(BASE_X-tI)+0.5D0)*deltaX/TECT_ALPHA
  TECT_FL(tI)=0.5D0*EXP(-t_r(2))*COS(t_r(2))
  TECT_FR(tI)=0.5D0*EXP(-t_r(3))*COS(t_r(3))
 END DO
END IF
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
WRITE(987675,'(A,3F10.1,A)') '# TECTONIC_WIDTHS (m, Gaussian thinning zone; 0 uniform)',TECTONIC_WIDTHS, &
   '; localized layers: rows_removed and closed_from_above/below count the center column'
IF (ELASTIC_THICKNESS>0.0) THEN
 WRITE(987675,'(A,F9.1,A,F9.1,A)') '# flexural isostasy: ELASTIC_THICKNESS',ELASTIC_THICKNESS,' m, flexural parameter', &
    TECT_ALPHA,' m'
ELSE
 WRITE(987675,'(A)') '# local (Airy) isostasy (ELASTIC_THICKNESS 0)'
END IF
OPEN(987676,FILE='TECTONICS_PROFILE')
WRITE(987676,'(A)') '# every 100 steps, middle K: step time_yr I x_m rows upper lower mantle, ground row, Moho row, '// &
   'Airy deflection (rows), flexural rows moved down'
WRITE(987675,'(A)') '# step time_yr opening_m(upper,lower,mantle) columns_gained(u,l,m) rows_removed(u,l,m) '// &
   'closed_from_above closed_from_below | center column: rows upper lower mantle, ground row, Moho row'
CALL tect_info
IF (TECT_ON) CALL tect_profile
END SUBROUTINE init_tectonics


SUBROUTINE tectonics
USE run
IMPLICIT NONE
INTEGER::tL,t_nr,t_ev,tK,tjb
LOGICAL::t_loc
DOUBLE PRECISION::t_v(3),t_dt,t_yr
INTEGER,EXTERNAL::tect_nrows,tect_layer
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
! localized thinning (any TECTONIC_WIDTHS > 0): the column moves of every layer first, then the vertical moves,
! so the far-field bands match the rows they move; uniform: layer by layer (as first built)
t_loc=ANY(TECTONIC_WIDTHS>0.0)
DO tL=1,3
 DO tK=1,BASE_Z   ! far-field layer of each row (edge columns), for this layer's column moves
  DO tjb=1,BASE_Y
   TECT_BAND(tjb,tK,1)=tect_layer(1,tjb,tK)
   TECT_BAND(tjb,tK,2)=tect_layer(BASE_X,tjb,tK)
  END DO
 END DO
 ! (2026-12-20) rows of air above the far-field ground move with the upper crust: where the ground stands higher than at
 ! the edge (a thickened, uplifted center; flexure; relief) its top rows would otherwise stay while the rock below them
 ! moves, leaving one-column steps in the ground (air moved over air changes nothing)
 WHERE (TECT_BAND==0) TECT_BAND=1
 TECT_OPEN(tL)=TECT_OPEN(tL)+t_v(tL)*t_dt
 TECT_CUM(tL)=TECT_CUM(tL)+t_v(tL)*t_dt
 DO WHILE (TECT_OPEN(tL)>=deltaX)
  TECT_OPEN(tL)=TECT_OPEN(tL)-deltaX
  t_nr=tect_nrows(tL)
  CALL tect_column(tL,1)
  IF (TECTONIC_WIDTHS(tL)<=0.0) TECT_ROWS(tL)=TECT_ROWS(tL)+REAL(t_nr)/REAL(BASE_X)
  t_ev=t_ev+1
 END DO
 DO WHILE (TECT_OPEN(tL)<=-deltaX)
  TECT_OPEN(tL)=TECT_OPEN(tL)+deltaX
  t_nr=tect_nrows(tL)
  CALL tect_column(tL,-1)
  IF (TECTONIC_WIDTHS(tL)<=0.0) TECT_ROWS(tL)=TECT_ROWS(tL)-REAL(t_nr)/REAL(BASE_X)
  t_ev=t_ev+1
 END DO
 IF (.NOT. t_loc) CALL tect_vertical(tL,t_v(tL)*t_dt,t_ev)
END DO
IF (t_loc) THEN
 DO tL=1,3
  CALL tect_vertical(tL,t_v(tL)*t_dt,t_ev)
 END DO
 IF (ELASTIC_THICKNESS>0.0) CALL tect_flexure(t_ev)
END IF
IF (t_ev>0 .OR. MOD(ZZ,100)==0) CALL tect_info
IF (MOD(ZZ,100)==0) CALL tect_profile
END SUBROUTINE tectonics


! vertical moves of layer tL in one step (t_open: its opening this step, m): localized, each column at its own rate;
! uniform, whole rows as the columns gained add up (TECT_ROWS)
SUBROUTINE tect_vertical(tL,t_open,t_ev)
USE run
IMPLICIT NONE
INTEGER,INTENT(IN)::tL
DOUBLE PRECISION,INTENT(IN)::t_open
INTEGER,INTENT(INOUT)::t_ev
INTEGER::tI,tK,tjb,tjt
IF (TECTONIC_WIDTHS(tL)>0.0) THEN
 DO tK=1,BASE_Z
  DO tI=1,BASE_X
   CALL tect_span(tI,tK,tL,tjb,tjt)
   TECT_RC(tI,tK,tL)=TECT_RC(tI,tK,tL)+t_open*TECT_GW(tI,tL)*REAL(MAX(0,tjt-tjb+1))
   DO WHILE (TECT_RC(tI,tK,tL)>=1.0)
    TECT_RC(tI,tK,tL)=TECT_RC(tI,tK,tL)-1.0
    CALL tect_row_local(tI,tK,tL,1)
    IF (tI==BASE_X/2 .AND. tK==BASE_Z/2) t_ev=t_ev+1
   END DO
   DO WHILE (TECT_RC(tI,tK,tL)<=-1.0)
    TECT_RC(tI,tK,tL)=TECT_RC(tI,tK,tL)+1.0
    CALL tect_row_local(tI,tK,tL,-1)
    IF (tI==BASE_X/2 .AND. tK==BASE_Z/2) t_ev=t_ev+1
   END DO
  END DO
 END DO
END IF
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
END SUBROUTINE tect_vertical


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
DOUBLE PRECISION::tu,tcum,tsum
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
 IF (TECTONIC_WIDTHS(tL)>0.0) THEN   ! first column whose cumulative weight from the center reaches tu
  tsum=0.0
  DO tI=tc+1,BASE_X
   tsum=tsum+TECT_GW(tI,tL)
  END DO
  tcum=0.0; tii=BASE_X
  DO tI=tc+1,BASE_X
   tcum=tcum+TECT_GW(tI,tL)/tsum
   IF (tcum>=tu) THEN
    tii=tI; EXIT
   END IF
  END DO
 ELSE
  tii=MIN(BASE_X,tc+1+INT(tu*REAL(BASE_X-tc)))
 END IF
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
 IF (TECTONIC_WIDTHS(tL)>0.0) THEN
  tsum=0.0
  DO tI=1,tc
   tsum=tsum+TECT_GW(tI,tL)
  END DO
  tcum=0.0; tii=1
  DO tI=tc,1,-1
   tcum=tcum+TECT_GW(tI,tL)/tsum
   IF (tcum>=tu) THEN
    tii=tI; EXIT
   END IF
  END DO
 ELSE
  tii=MAX(1,tc-INT(tu*REAL(tc)))
 END IF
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
  IF (TECT_BAND(tJ,tK,(3+tside)/2)/=tL) CYCLE   ! side -1: band 1 (I=1), side 1: band 2 (I=BASE_X)
  CALL shift_row(tJ,tK,SRC)
  IF (RADIOGENIC==1) HRAD(:,tJ,tK)=HRAD(SRC,tJ,tK)
  IF (tK==1) TB_ZLO(:,tJ)=TB_ZLO(SRC,tJ)
  IF (tK==BASE_Z) TB_ZHI(:,tJ)=TB_ZHI(SRC,tJ)
 END DO
 ! localized thinning: the per-column accumulators move with the rock (each column keeps its own strain history)
 TECT_RC(:,tK,tL)=TECT_RC(SRC,tK,tL)
 TECT_NC(:,tK,tL)=TECT_NC(SRC,tK,tL)
 IF (tL==1) THEN
  TECT_SC(:,tK)=TECT_SC(SRC,tK)
  TECT_Q(:,tK)=TECT_Q(SRC,tK)
  TECT_S(:,tK)=TECT_S(SRC,tK)
  IF (SED_ON) THEN   ! (2026-12-20) the sediment's column accumulators move with it too (upper layer, as TECT_SC)
   SED_CG(:,tK)=SED_CG(SRC,tK)   ! grain gained by compaction, not yet given back (else grains drift in a rift)
   SED_SC(:,tK)=SED_SC(SRC,tK)
   IF (SED_FLEX) SED_Q(:,tK)=SED_Q(SRC,tK)
   SED_NS(:,tK)=SED_NS(SRC,tK)
  END IF
 END IF
END DO
END SUBROUTINE tect_column


! one row removed from (tdir=1) or repeated in (tdir=-1) layer tL, in every column
SUBROUTINE tect_row(tL,tdir)
USE run
IMPLICIT NONE
INTEGER,INTENT(IN)::tL,tdir
INTEGER::tI,tK,tn,tjb,tjt,tjr,tcnt
DOUBLE PRECISION::tu,t_rr,t_rm,t_fa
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
  CALL tect_move(tI,tK,tL,tdir,tu,t_above)
 END DO
END DO
END SUBROUTINE tect_row


! one row of layer tL removed (tdir=1) or repeated (tdir=-1) in column (tI,tK), at fraction tu of the layer's
! thickness, closed from above (t_above) or below, with base inflow and the stored boundary temperatures
SUBROUTINE tect_move(tI,tK,tL,tdir,tu,t_above)
USE run
IMPLICIT NONE
INTEGER,INTENT(IN)::tI,tK,tL,tdir
DOUBLE PRECISION,INTENT(IN)::tu
LOGICAL,INTENT(IN)::t_above
INTEGER::tJ,tjb,tjt,tnl,tjr
INTEGER::SRC(BASE_Y)
CALL tect_span(tI,tK,tL,tjb,tjt)
tnl=tjt-tjb+1
IF (tnl<1) RETURN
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
CALL tect_apply(tI,tK,SRC,tdir==1 .AND. .NOT. t_above,.NOT. t_above)
END SUBROUTINE tect_move


! column (tI,tK) rearranged by SRC (rows from SRC(J) to J), with base inflow (t_in: the base row repeated, warmer
! by the base gradient), the stored boundary temperatures and, if the base changed (t_base), the bottom temperature
SUBROUTINE tect_apply(tI,tK,SRC,t_in,t_base)
USE run
IMPLICIT NONE
INTEGER,INTENT(IN)::tI,tK
INTEGER,INTENT(IN)::SRC(BASE_Y)
LOGICAL,INTENT(IN)::t_in,t_base
DOUBLE PRECISION::t1,t2
t1=newA(tI,1,tK)
t2=MAX(t1,MIN(t1+TECT_G0(tI,tK),TECT_TASTH))   ! inflow temperature
CALL shift_column(tI,tK,SRC)
IF (RADIOGENIC==1) HRAD(tI,:,tK)=HRAD(tI,SRC,tK)
IF (t_in) THEN                           ! the geotherm continues below the base
 newA(tI,1,tK)=t2
 oldA(tI,1,tK)=newA(tI,1,tK)
 Temp(tI,1,tK)=newA(tI,1,tK)
 MAXTEMP(tI,1,tK)=MAX(MAXTEMP(tI,1,tK),newA(tI,1,tK))
END IF
IF (tI==1) CALL tect_side(TB_XLO(:,tK),SRC,t_in,TECT_G0(tI,tK))
IF (tI==BASE_X) CALL tect_side(TB_XHI(:,tK),SRC,t_in,TECT_G0(tI,tK))
IF (tK==1) CALL tect_side(TB_ZLO(tI,:),SRC,t_in,TECT_G0(tI,tK))
IF (tK==BASE_Z) CALL tect_side(TB_ZHI(tI,:),SRC,t_in,TECT_G0(tI,tK))
IF (BOTTOM_BC==1 .AND. t_base) TB_BOT(tI,tK)=newA(tI,1,tK)
END SUBROUTINE tect_apply


! flexural isostasy: the deflection of every column (Airy deflections TECT_Q spread by the plate weights), each
! column moved down or up whole rows to the nearest row of its deflection
SUBROUTINE tect_flexure(t_ev)
USE run
IMPLICIT NONE
INTEGER,INTENT(INOUT)::t_ev
INTEGER::tI,tK,tj2,tn,tJ
INTEGER::SRC(BASE_Y)
DOUBLE PRECISION::tw(BASE_X)
DO tK=1,BASE_Z
 DO tI=1,BASE_X
  tw(tI)=TECT_FL(tI)*TECT_Q(1,tK)+TECT_FR(tI)*TECT_Q(BASE_X,tK)
  DO tj2=1,BASE_X
   tw(tI)=tw(tI)+TECT_FK(ABS(tI-tj2))*TECT_Q(tj2,tK)
  END DO
 END DO
 DO tI=1,BASE_X
  tn=NINT(tw(tI))
  DO WHILE (TECT_S(tI,tK)<tn)              ! down: the base row leaves, air enters at the top
   IF (MaterialSwitch(tI,BASE_Y,tK)/=AIR_MAT) THEN
    WRITE(*,*) 'tectonics: the ground reached the top of the grid; more AIR_THICKNESS is needed'
    STOP 1
   END IF
   DO tJ=1,BASE_Y-1
    SRC(tJ)=tJ+1
   END DO
   SRC(BASE_Y)=BASE_Y
   CALL tect_apply(tI,tK,SRC,.FALSE.,.TRUE.)
   TECT_S(tI,tK)=TECT_S(tI,tK)+1
   IF (tI==BASE_X/2 .AND. tK==BASE_Z/2) t_ev=t_ev+1
  END DO
  DO WHILE (TECT_S(tI,tK)>tn)              ! up: base inflow, the top (air) row leaves
   IF (MaterialSwitch(tI,BASE_Y,tK)/=AIR_MAT) THEN
    WRITE(*,*) 'tectonics: the ground reached the top of the grid; more AIR_THICKNESS is needed'
    STOP 1
   END IF
   SRC(1)=1
   DO tJ=2,BASE_Y
    SRC(tJ)=tJ-1
   END DO
   CALL tect_apply(tI,tK,SRC,.TRUE.,.TRUE.)
   TECT_S(tI,tK)=TECT_S(tI,tK)-1
   IF (tI==BASE_X/2 .AND. tK==BASE_Z/2) t_ev=t_ev+1
  END DO
 END DO
END DO
END SUBROUTINE tect_flexure


! localized thinning: one row of layer tL removed (tdir=1) or repeated (tdir=-1) in column (tI,tK) alone, with the
! column's own Airy split (lithostatic densities of the row and of the column's base row)
SUBROUTINE tect_row_local(tI,tK,tL,tdir)
USE run
IMPLICIT NONE
INTEGER,INTENT(IN)::tI,tK,tL,tdir
INTEGER::tjb,tjt,tjr
DOUBLE PRECISION::tu,t_rr,t_rm,t_fa
LOGICAL::t_above
DOUBLE PRECISION,EXTERNAL::litho_rho
CALL tect_span(tI,tK,tL,tjb,tjt)
IF (tjt<tjb) RETURN
TECT_NC(tI,tK,tL)=TECT_NC(tI,tK,tL)+1
tu=MOD(DBLE(TECT_NC(tI,tK,tL))*0.6180339887498949D0,1.0D0)
tjr=tjb+MIN(tjt-tjb,INT(tu*REAL(tjt-tjb+1)))
t_rr=litho_rho(MaterialSwitch(tI,tjr,tK),POROSITY(tI,tjr,tK),LITHO_P(tI,tjr,tK)/1.0e8)
t_rm=litho_rho(MaterialSwitch(tI,1,tK),POROSITY(tI,1,tK),LITHO_P(tI,1,tK)/1.0e8)
t_fa=MAX(0.0D0,MIN(1.0D0,(t_rm-t_rr)/t_rm))
TECT_Q(tI,tK)=TECT_Q(tI,tK)+REAL(tdir)*t_fa   ! Airy deflection (rows; the flexural load)
IF (ELASTIC_THICKNESS>0.0) THEN               ! flexure: close from below; the column moves in tect_flexure
 t_above=.FALSE.
ELSE
 TECT_SC(tI,tK)=TECT_SC(tI,tK)+t_fa
 t_above=(TECT_SC(tI,tK)>=1.0)
 IF (t_above) TECT_SC(tI,tK)=TECT_SC(tI,tK)-1.0
END IF
IF (tI==BASE_X/2 .AND. tK==BASE_Z/2) THEN
 TECT_NV(tL)=TECT_NV(tL)+1
 IF (t_above) THEN
  TECT_NA=TECT_NA+1
 ELSE
  TECT_NB=TECT_NB+1
 END IF
END IF
CALL tect_move(tI,tK,tL,tdir,tu,t_above)
END SUBROUTINE tect_row_local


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


! layer rows across x (middle K) every 100 steps: TECTONICS_PROFILE
SUBROUTINE tect_profile
USE run
IMPLICIT NONE
INTEGER::tI,tJ,tK,tn(0:3),tg
INTEGER,EXTERNAL::tect_layer
tK=BASE_Z/2
DO tI=1,BASE_X
 tn=0; tg=0
 DO tJ=1,BASE_Y
  tn(tect_layer(tI,tJ,tK))=tn(tect_layer(tI,tJ,tK))+1
  IF (tect_layer(tI,tJ,tK)/=0) tg=tJ
 END DO
 WRITE(987676,'(I8,F12.1,I6,F11.1,3I5,2I6,F9.2,I6)') ZZ,REAL(ZZ)*DeltaTime/(86400.0*365.0),tI,(REAL(tI)-0.5)*deltaX, &
    tn(1),tn(2),tn(3),tg,tn(3),TECT_Q(tI,tK),TECT_S(tI,tK)
END DO
FLUSH(987676)
END SUBROUTINE tect_profile
