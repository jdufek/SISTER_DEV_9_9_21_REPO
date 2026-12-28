!----------------------------------------------------------------------------!
! melt_curve: melt fraction against temperature for every material, from the MELTS tables at the
! pressure of the cell (added 2026-12-19). Used by the heat sweeps, the starting melt fraction, eruptions and
! intrusions when MELT_LINEAR=0 (the default); MELT_LINEAR=1 keeps the linearized relationships (crust: a
! straight line between table rows 1 and 20 of the 3 kbar column; sills: the 3 kbar table curve).
!
! TEMPERATURE_TABLE_n(P,k) is the temperature at melt fraction 0.05k (k=1..20) in pressure column P (1..10).
! The columns are TABLE_P1(n) kbar for P=1 and 1 kbar apart: 1-10 kbar for every repo table (PRESSURE_TABLE_n).
! (2026-12-19: TABLE_P1 was 6 for composition 1, taken from THERMO's driver 1, which now steps 6-15 kbar; rerun at
! 1-10 kbar with the repo's INPUT_COMPOSITION_1 it reproduces the repo's composition 1 tables.)
!
! Near the solidus the tables are not MELTS results and are not used:
!  - rows of 0 (no MELTS result);
!  - the gap-filler rows at the bottom of a column: the table drivers stop cooling at about 10 % melt and
!    fill the rows below with the row above minus 2 K (row 1 is row 2 - 2 K in every repo table; for
!    composition 11 at 1-2 kbar rows 1 and 2);
!  - rows below SOLIDUS_MIN (C): MELTS states with a fluid-dominated or non-silicate "melt" near the solidus
!    can give very low temperatures (hundreds of C), which are not a physical solidus.
! Below the lowest row used (T1 at melt fraction f1) the melt fraction goes to 0 along the slope of the first
! segment of the table curve, f1/(T2-T1)*(T-T1)+f1, but the solidus (melt fraction 0) is kept at or above
! T1-SOLIDUS_DT_MAX and at or above SOLIDUS_MIN. SOLIDUS_INFO lists every column: rows used, extrapolated
! solidus, solidus used and which limit set it.
! Points less than 1 C above the previous one are merged into it (the steeper point keeps the higher melt
! fraction), so every segment has a finite slope. Between two pressure columns the melt fraction and its
! slope are interpolated linearly in pressure; outside the columns the nearest column is used.
! The mantle (MANTLE_MAT) has no table: 0 at 1300 C to 1 at 1500 C, as before; since 2026-12-19 it does not melt
! (mc_has is false for it; the line remains the reference temperature of its subsolidus cp shape).
!
! (2026-12-19) Heat capacity and latent heat (MELTS_THERMO=1): CP_TABLE_n and LATENT_TABLE_n, made from the MELTS
! cooling paths (THERMO/enthalpy, make_tables.py) on the rows and columns of TEMPERATURE_TABLE_n: cp is the system's
! heat capacity at fixed assemblage (J/kg/K), L the latent heat per unit melt fraction (J/kg; everything MELTS
! releases beyond cp dT: melting, fluid exsolution, changes of the solid assemblage). The two belong together: with
! both, the model releases MELTS's enthalpy along the melting path. Row k is melt fraction 0.05k as for the curves.
! The latent heat enters as a latent enthalpy Lam(f) = integral of L df (trapezoids between rows, L of row 1 below
! it): the source is density*volume*(Lam(f1)-Lam(f))/dt, linearized like the constant-L form, so a converged cell
! conserves energy exactly although L varies (mc_source). cp: interpolated between rows, row 1 between the solidus
! and its melt fraction, and in pressure as the curves. Below the solidus (2026-12-19) cp falls with temperature:
! cp(T) = cp(row 1) * R(T)/R(Ts), Ts the solidus at the cell's pressure, R the mean shape of the Berman (1988) heat
! capacities of ten rock-forming silicates (albite, anorthite, sanidine, quartz without its alpha-beta peak, diopside,
! hedenbergite, forsterite, fayalite, pargasite, phlogopite; coefficients as in MELTS), whose shapes agree within
! about 3 %: R = c0 + c1 T^-0.5 + c2 T^-2 + c3 T^-3, T in K (mc_cpshape). From 1200 J/kg/K at a 900 C solidus this
! gives about 780 at 20 C and 1040 at 300 C (rocks at room temperature: about 750-900).
! Materials without tables (mantle) and MELTS_THERMO=0 keep the constants.
!
! (2026-12-19) Density (MELTS_DENSITY=1): DENSITY_TABLE_n is MELTS's density of the whole system (crystals, liquid and
! any fluid) at row k (melt fraction 0.05k), the density that goes with the per-kg cp and latent heat;
! SOLID_DENSITY_TABLE_n is the crystals alone. mc_rho: the system density, interpolated between rows and in pressure;
! below row 1 linear in melt fraction to the crystal density of row 1 at melt fraction 0, and that below the solidus
! (no thermal contraction: cold rock is about 2 % denser). mc_rho at melt fraction 0 is also the lithostatic density
! (pressure.f90). Materials without tables (mantle) and MELTS_DENSITY=0 keep the constants.
!----------------------------------------------------------------------------!
MODULE melt_curve
USE run, ONLY: TEMPERATURE_TABLE_1,TEMPERATURE_TABLE_2,TEMPERATURE_TABLE_3,TEMPERATURE_TABLE_4, &
    TEMPERATURE_TABLE_5,TEMPERATURE_TABLE_6,TEMPERATURE_TABLE_11,MANTLE_MAT,SOLIDUS_MIN,SOLIDUS_DT_MAX,TABLE_P1, &
    MELTS_THERMO,MELT_LINEAR,MELTS_DENSITY
IMPLICIT NONE
INTEGER,PARAMETER::MC_NM=8,MC_NP=10,MC_NX=21
INTEGER,PARAMETER,DIMENSION(MC_NM)::MCV_MAT=(/1,2,3,4,5,6,11,MANTLE_MAT/)
INTEGER::MCV_ID(0:99)=0                         ! material code -> curve index (0: no curve)
INTEGER::MCV_N(MC_NP,MC_NM)=0                   ! points 0..MCV_N of each column
DOUBLE PRECISION::MCV_T(0:MC_NX,MC_NP,MC_NM)=0.0,MCV_F(0:MC_NX,MC_NP,MC_NM)=0.0
DOUBLE PRECISION::MCV_PK1(MC_NM)=1.0            ! pressure (kbar) of column 1
DOUBLE PRECISION::MCV_TLO(MC_NM)=0.0,MCV_THI(MC_NM)=0.0   ! lowest solidus, highest liquidus of all columns (fast path)
LOGICAL::MCT_ON(MC_NM)=.FALSE.                   ! (2026-12-19) MELTS cp and latent heat for this curve
DOUBLE PRECISION::MCT_LAM(0:20,MC_NP,MC_NM)=0.0  ! latent enthalpy (J/kg) at melt fraction 0.05k
DOUBLE PRECISION::MCT_CP(20,MC_NP,MC_NM)=0.0     ! heat capacity (J/kg/K) at melt fraction 0.05k
LOGICAL::MCD_ON(MC_NM)=.FALSE.                   ! (2026-12-19) MELTS density for this curve
DOUBLE PRECISION::MCD_RHO(20,MC_NP,MC_NM)=0.0    ! system density (kg/m3) at melt fraction 0.05k
DOUBLE PRECISION::MCD_RS(MC_NP,MC_NM)=0.0        ! crystal density (kg/m3) of row 1
CONTAINS

SUBROUTINE init_melt_curves
DOUBLE PRECISION::mc_tb(10,20),mc_sl,mc_text,mc_ts
INTEGER::mc_i,mc_m,mc_p,mc_k,mc_k0,mc_n,mc_rule,mc_nlow
CHARACTER(LEN=12)::mc_rname(3)=(/'table slope ','dT limit    ','SOLIDUS_MIN '/)
OPEN(987670,FILE='SOLIDUS_INFO')
WRITE(987670,'(A)') '# melting curves (melt_curve.f90): SOLIDUS_MIN, SOLIDUS_DT_MAX (C)'
WRITE(987670,'(A,2F10.2)') '#',SOLIDUS_MIN,SOLIDUS_DT_MAX
WRITE(987670,'(A)') '# mat col P_kbar first_row T_first f_first rows_below_min T_extrap T_solidus limit T_liquidus points'
DO mc_i=1,MC_NM
 mc_m=MCV_MAT(mc_i)
 MCV_ID(mc_m)=mc_i
 IF (mc_m==MANTLE_MAT) THEN
  DO mc_p=1,MC_NP
   MCV_N(mc_p,mc_i)=1
   MCV_T(0,mc_p,mc_i)=1300.0
   MCV_F(0,mc_p,mc_i)=0.0
   MCV_T(1,mc_p,mc_i)=1500.0
   MCV_F(1,mc_p,mc_i)=1.0
  END DO
  CYCLE
 END IF
 SELECT CASE (mc_m)
 CASE (1)
  mc_tb=TEMPERATURE_TABLE_1
  MCV_PK1(mc_i)=TABLE_P1(1)
 CASE (2)
  mc_tb=TEMPERATURE_TABLE_2
  MCV_PK1(mc_i)=TABLE_P1(2)
 CASE (3)
  mc_tb=TEMPERATURE_TABLE_3
  MCV_PK1(mc_i)=TABLE_P1(3)
 CASE (4)
  mc_tb=TEMPERATURE_TABLE_4
  MCV_PK1(mc_i)=TABLE_P1(4)
 CASE (5)
  mc_tb=TEMPERATURE_TABLE_5
  MCV_PK1(mc_i)=TABLE_P1(5)
 CASE (6)
  mc_tb=TEMPERATURE_TABLE_6
  MCV_PK1(mc_i)=TABLE_P1(6)
 CASE DEFAULT
  mc_tb=TEMPERATURE_TABLE_11
  MCV_PK1(mc_i)=TABLE_P1(7)
 END SELECT
 DO mc_p=1,MC_NP
  ! lowest row used: past rows of 0 and the gap-filler rows (exactly 2 K below the row above)
  mc_k0=1
  DO WHILE (mc_k0<20)
   IF (mc_tb(mc_p,mc_k0)<=0.0) THEN
    mc_k0=mc_k0+1
   ELSE IF (mc_tb(mc_p,mc_k0+1)>0.0 .AND. ABS(mc_tb(mc_p,mc_k0+1)-mc_tb(mc_p,mc_k0)-2.0)<0.01) THEN
    mc_k0=mc_k0+1
   ELSE
    EXIT
   END IF
  END DO
  ! and past rows below SOLIDUS_MIN
  mc_nlow=0
  DO WHILE (mc_k0<20 .AND. mc_tb(mc_p,mc_k0)<SOLIDUS_MIN)
   mc_k0=mc_k0+1
   mc_nlow=mc_nlow+1
  END DO
  IF (mc_tb(mc_p,mc_k0)<=0.0) THEN
   WRITE(*,*) 'init_melt_curves: no usable table rows for material',mc_m,' column',mc_p
   STOP
  END IF
  mc_n=1
  MCV_T(1,mc_p,mc_i)=mc_tb(mc_p,mc_k0)
  MCV_F(1,mc_p,mc_i)=0.05*mc_k0
  DO mc_k=mc_k0+1,20
   IF (mc_tb(mc_p,mc_k)<=0.0) CYCLE
   IF (mc_tb(mc_p,mc_k)>MCV_T(mc_n,mc_p,mc_i)+1.0) THEN
    mc_n=mc_n+1
    MCV_T(mc_n,mc_p,mc_i)=mc_tb(mc_p,mc_k)
   END IF
   MCV_F(mc_n,mc_p,mc_i)=0.05*mc_k
  END DO
  MCV_F(mc_n,mc_p,mc_i)=1.0
  ! solidus: first segment extended to melt fraction 0, within SOLIDUS_DT_MAX of the first point, not
  ! below SOLIDUS_MIN
  IF (mc_n>=2) THEN
   mc_sl=(MCV_F(2,mc_p,mc_i)-MCV_F(1,mc_p,mc_i))/(MCV_T(2,mc_p,mc_i)-MCV_T(1,mc_p,mc_i))
   mc_text=MCV_T(1,mc_p,mc_i)-MCV_F(1,mc_p,mc_i)/mc_sl
  ELSE
   mc_text=MCV_T(1,mc_p,mc_i)-SOLIDUS_DT_MAX
  END IF
  mc_ts=mc_text
  mc_rule=1
  IF (mc_ts<MCV_T(1,mc_p,mc_i)-SOLIDUS_DT_MAX) THEN
   mc_ts=MCV_T(1,mc_p,mc_i)-SOLIDUS_DT_MAX
   mc_rule=2
  END IF
  IF (mc_ts<SOLIDUS_MIN) THEN
   mc_ts=SOLIDUS_MIN
   mc_rule=3
  END IF
  IF (mc_ts>MCV_T(1,mc_p,mc_i)-1.0) mc_ts=MCV_T(1,mc_p,mc_i)-1.0
  MCV_T(0,mc_p,mc_i)=mc_ts
  MCV_F(0,mc_p,mc_i)=0.0
  MCV_N(mc_p,mc_i)=mc_n
  WRITE(987670,'(2I4,F7.1,I5,F9.1,F6.2,I5,2F9.1,1X,A12,F9.1,I4)') mc_m,mc_p,MCV_PK1(mc_i)+mc_p-1,mc_k0, &
     MCV_T(1,mc_p,mc_i),MCV_F(1,mc_p,mc_i),mc_nlow,mc_text,mc_ts,mc_rname(mc_rule),MCV_T(mc_n,mc_p,mc_i),mc_n
 END DO
END DO
CLOSE(987670)
DO mc_i=1,MC_NM
 MCV_TLO(mc_i)=MINVAL(MCV_T(0,:,mc_i))
 MCV_THI(mc_i)=MCV_T(MCV_N(1,mc_i),1,mc_i)
 DO mc_p=2,MC_NP
  MCV_THI(mc_i)=MAX(MCV_THI(mc_i),MCV_T(MCV_N(mc_p,mc_i),mc_p,mc_i))
 END DO
END DO
! every curve point, for checks and figures: a header line per column, then T (C) and melt fraction
OPEN(987671,FILE='MELT_CURVES')
WRITE(987671,'(A)') '# mat col P_kbar npoints / then npoints lines T_C f'
DO mc_i=1,MC_NM
 DO mc_p=1,MC_NP
  WRITE(987671,'(2I4,F7.1,I4)') MCV_MAT(mc_i),mc_p,MCV_PK1(mc_i)+mc_p-1,MCV_N(mc_p,mc_i)+1
  DO mc_k=0,MCV_N(mc_p,mc_i)
   WRITE(987671,'(F10.3,F8.4)') MCV_T(mc_k,mc_p,mc_i),MCV_F(mc_k,mc_p,mc_i)
  END DO
 END DO
END DO
CLOSE(987671)
CALL init_melt_thermo
CALL init_melt_density
END SUBROUTINE init_melt_curves

! (2026-12-19) read CP_TABLE_n and LATENT_TABLE_n (MELTS_THERMO=1); THERMO_INFO lists, per material and pressure
! column, cp at melt fraction 0.05 and 1, and Lam(1) (the latent heat of full melting) against the constant 4.0e5
SUBROUTINE init_melt_thermo
DOUBLE PRECISION::mt_l(10,20),mt_c(10,20)
INTEGER::mt_i,mt_m,mt_p,mt_k,mt_ios
CHARACTER(LEN=40)::mt_f
IF (MELTS_THERMO/=1 .OR. MELT_LINEAR/=0) RETURN   ! with the linear curves (MELT_LINEAR=1) the constants
OPEN(987672,FILE='THERMO_INFO')
WRITE(987672,'(A)') '# MELTS heat capacity and latent heat (melt_curve.f90; Berman cp shape below the solidus): mat col P_kbar cp(f=0.05) cp(f=1) Lam(1) J/kg'
DO mt_i=1,MC_NM
 mt_m=MCV_MAT(mt_i)
 IF (mt_m==MANTLE_MAT) CYCLE
 DO mt_k=1,2
  IF (mt_k==1) WRITE(mt_f,'(A,I0)') 'CP_TABLE_',mt_m
  IF (mt_k==2) WRITE(mt_f,'(A,I0)') 'LATENT_TABLE_',mt_m
  OPEN(987673,FILE=TRIM(mt_f),STATUS='OLD',IOSTAT=mt_ios)
  IF (mt_ios/=0) THEN
   WRITE(*,*) 'init_melt_thermo: missing ',TRIM(mt_f),' (MELTS_THERMO=1; set MELTS_THERMO 0 for the constants)'
   STOP
  END IF
  IF (mt_k==1) READ(987673,*,IOSTAT=mt_ios) mt_c
  IF (mt_k==2) READ(987673,*,IOSTAT=mt_ios) mt_l
  CLOSE(987673)
  IF (mt_ios/=0) THEN
   WRITE(*,*) 'init_melt_thermo: cannot read 20 rows of 10 values in ',TRIM(mt_f)
   STOP
  END IF
 END DO
 IF (ANY(mt_c<500.0) .OR. ANY(mt_c>2500.0) .OR. ANY(mt_l<0.0) .OR. ANY(mt_l>2.0e6)) THEN
  WRITE(*,*) 'init_melt_thermo: values out of range in the tables of material',mt_m
  STOP
 END IF
 MCT_ON(mt_i)=.TRUE.
 DO mt_p=1,MC_NP
  MCT_LAM(0,mt_p,mt_i)=0.0
  MCT_LAM(1,mt_p,mt_i)=0.05*mt_l(mt_p,1)
  DO mt_k=2,20
   MCT_LAM(mt_k,mt_p,mt_i)=MCT_LAM(mt_k-1,mt_p,mt_i)+0.05*0.5*(mt_l(mt_p,mt_k-1)+mt_l(mt_p,mt_k))
  END DO
  MCT_CP(:,mt_p,mt_i)=mt_c(mt_p,:)
  WRITE(987672,'(2I4,F7.1,2F9.1,F11.0)') mt_m,mt_p,MCV_PK1(mt_i)+mt_p-1,mt_c(mt_p,1),mt_c(mt_p,20), &
     MCT_LAM(20,mt_p,mt_i)
 END DO
END DO
CLOSE(987672)
END SUBROUTINE init_melt_thermo

! (2026-12-19) MELTS density tables (MELTS_DENSITY=1): DENSITY_TABLE_n and SOLID_DENSITY_TABLE_n; DENSITY_INFO
SUBROUTINE init_melt_density
DOUBLE PRECISION::md_s(10,20),md_r(10,20)
INTEGER::md_i,md_m,md_p,md_k,md_ios
CHARACTER(LEN=40)::md_f
IF (MELTS_DENSITY/=1 .OR. MELT_LINEAR/=0) RETURN
OPEN(987674,FILE='DENSITY_INFO')
WRITE(987674,'(A)') '# MELTS density (melt_curve.f90): mat col P_kbar crystals(row 1) system(f=0.05) system(f=0.5) system(f=1) kg/m3'
DO md_i=1,MC_NM
 md_m=MCV_MAT(md_i)
 IF (md_m==MANTLE_MAT) CYCLE
 DO md_k=1,2
  IF (md_k==1) WRITE(md_f,'(A,I0)') 'DENSITY_TABLE_',md_m
  IF (md_k==2) WRITE(md_f,'(A,I0)') 'SOLID_DENSITY_TABLE_',md_m
  OPEN(987673,FILE=TRIM(md_f),STATUS='OLD',IOSTAT=md_ios)
  IF (md_ios/=0) THEN
   WRITE(*,*) 'init_melt_density: missing ',TRIM(md_f),' (MELTS_DENSITY=1; set MELTS_DENSITY 0 for the constants)'
   STOP
  END IF
  IF (md_k==1) READ(987673,*,IOSTAT=md_ios) md_r
  IF (md_k==2) READ(987673,*,IOSTAT=md_ios) md_s
  CLOSE(987673)
  IF (md_ios/=0) THEN
   WRITE(*,*) 'init_melt_density: cannot read 20 rows of 10 values in ',TRIM(md_f)
   STOP
  END IF
 END DO
 IF (ANY(md_r<1800.0) .OR. ANY(md_r>3600.0) .OR. ANY(md_s(:,1)<1800.0) .OR. ANY(md_s(:,1)>3600.0)) THEN
  WRITE(*,*) 'init_melt_density: values out of range in the density tables of material',md_m
  STOP
 END IF
 MCD_ON(md_i)=.TRUE.
 DO md_p=1,MC_NP
  MCD_RHO(:,md_p,md_i)=md_r(md_p,:)
  MCD_RS(md_p,md_i)=md_s(md_p,1)
  WRITE(987674,'(2I4,F7.1,4F9.1)') md_m,md_p,MCV_PK1(md_i)+md_p-1,md_s(md_p,1),md_r(md_p,1),md_r(md_p,10),md_r(md_p,20)
 END DO
END DO
CLOSE(987674)
END SUBROUTINE init_melt_density

! (2026-12-19) density (kg/m3) of material mc_mat at melt fraction mc_f, pressure mc_pk (kbar); mc_rc (the constant-based
! value) for a material without MELTS density tables or with MELTS_DENSITY=0
PURE DOUBLE PRECISION FUNCTION mc_rho(mc_mat,mc_pk,mc_f,mc_rc)
INTEGER,INTENT(IN)::mc_mat
DOUBLE PRECISION,INTENT(IN)::mc_pk,mc_f,mc_rc
INTEGER::mc_i,mc_a,mc_b,mc_k
DOUBLE PRECISION::mc_w,mc_u,mc_ra,mc_rb
mc_rho=mc_rc
IF (mc_mat<0 .OR. mc_mat>99) RETURN
mc_i=MCV_ID(mc_mat)
IF (mc_i==0) RETURN
IF (.NOT. MCD_ON(mc_i)) RETURN
CALL mc_pcol(mc_i,mc_pk,mc_a,mc_b,mc_w)
IF (mc_f<0.05) THEN   ! crystals of row 1 at melt fraction 0, linear to the system density of row 1
 mc_u=MAX(0.0D0,mc_f)/0.05
 mc_ra=(1.0-mc_u)*MCD_RS(mc_a,mc_i)+mc_u*MCD_RHO(1,mc_a,mc_i)
 mc_rb=(1.0-mc_u)*MCD_RS(mc_b,mc_i)+mc_u*MCD_RHO(1,mc_b,mc_i)
ELSE
 IF (mc_f>=1.0) THEN
  mc_k=19; mc_u=1.0
 ELSE
  mc_k=MIN(19,INT(mc_f/0.05)); mc_u=(mc_f-0.05*mc_k)/0.05
 END IF
 mc_ra=(1.0-mc_u)*MCD_RHO(mc_k,mc_a,mc_i)+mc_u*MCD_RHO(mc_k+1,mc_a,mc_i)
 mc_rb=(1.0-mc_u)*MCD_RHO(mc_k,mc_b,mc_i)+mc_u*MCD_RHO(mc_k+1,mc_b,mc_i)
END IF
mc_rho=(1.0-mc_w)*mc_ra+mc_w*mc_rb
END FUNCTION mc_rho

! (2026-12-19) pressure columns and weight for curve mc_i at mc_pk (kbar), as mc_eval: columns mc_a, mc_b, weight mc_w of mc_b
PURE SUBROUTINE mc_pcol(mc_i,mc_pk,mc_a,mc_b,mc_w)
INTEGER,INTENT(IN)::mc_i
DOUBLE PRECISION,INTENT(IN)::mc_pk
INTEGER,INTENT(OUT)::mc_a,mc_b
DOUBLE PRECISION,INTENT(OUT)::mc_w
DOUBLE PRECISION::mc_x
mc_x=mc_pk-MCV_PK1(mc_i)+1.0
IF (mc_x<=1.0) THEN
 mc_a=1; mc_b=1; mc_w=0.0
ELSE IF (mc_x>=REAL(MC_NP)) THEN
 mc_a=MC_NP; mc_b=MC_NP; mc_w=0.0
ELSE
 mc_a=INT(mc_x); mc_b=mc_a+1; mc_w=mc_x-mc_a
END IF
END SUBROUTINE mc_pcol

! (2026-12-19) .TRUE. if material mc_mat uses the MELTS heat capacity and latent heat
PURE LOGICAL FUNCTION mc_thermo(mc_mat)
INTEGER,INTENT(IN)::mc_mat
mc_thermo=.FALSE.
IF (mc_mat>=0 .AND. mc_mat<=99) THEN
 IF (MCV_ID(mc_mat)>0) mc_thermo=MCT_ON(MCV_ID(mc_mat))
END IF
END FUNCTION mc_thermo

! (2026-12-19) latent enthalpy mc_lam (J/kg) and its slope mc_dl = L (J/kg per unit melt fraction) at melt fraction
! mc_f, pressure mc_pk (kbar); mc_lc*f and mc_lc for a material without MELTS tables. Lam is linear between the rows
! (so L is constant within a 0.05 band); at a row the band above is used (the band below at f=1).
PURE SUBROUTINE mc_lam(mc_mat,mc_pk,mc_f,mc_lc,mc_la,mc_dl)
INTEGER,INTENT(IN)::mc_mat
DOUBLE PRECISION,INTENT(IN)::mc_pk,mc_f,mc_lc
DOUBLE PRECISION,INTENT(OUT)::mc_la,mc_dl
INTEGER::mc_i,mc_a,mc_b,mc_k
DOUBLE PRECISION::mc_w,mc_ff,mc_u
IF (.NOT. mc_thermo(mc_mat)) THEN
 mc_la=mc_lc*mc_f
 mc_dl=mc_lc
 RETURN
END IF
mc_i=MCV_ID(mc_mat)
CALL mc_pcol(mc_i,mc_pk,mc_a,mc_b,mc_w)
mc_ff=MIN(1.0D0,MAX(0.0D0,mc_f))
mc_k=MIN(19,INT(mc_ff/0.05))
mc_u=(mc_ff-0.05*mc_k)/0.05
mc_dl=((1.0-mc_w)*(MCT_LAM(mc_k+1,mc_a,mc_i)-MCT_LAM(mc_k,mc_a,mc_i)) &
       +mc_w*(MCT_LAM(mc_k+1,mc_b,mc_i)-MCT_LAM(mc_k,mc_b,mc_i)))/0.05
mc_la=(1.0-mc_w)*MCT_LAM(mc_k,mc_a,mc_i)+mc_w*MCT_LAM(mc_k,mc_b,mc_i)+mc_u*0.05*mc_dl
END SUBROUTINE mc_lam

! (2026-12-19) latent heat released going from melt fraction mc_fa to mc_fb, Lam(mc_fa)-Lam(mc_fb) (J/kg of rock);
! mc_lc*(mc_fa-mc_fb) without MELTS tables
PURE DOUBLE PRECISION FUNCTION mc_dlat(mc_mat,mc_pk,mc_fa,mc_fb,mc_lc)
INTEGER,INTENT(IN)::mc_mat
DOUBLE PRECISION,INTENT(IN)::mc_pk,mc_fa,mc_fb,mc_lc
DOUBLE PRECISION::mc_la,mc_lb,mc_d
IF (.NOT. mc_thermo(mc_mat)) THEN
 mc_dlat=mc_lc*(mc_fa-mc_fb)
 RETURN
END IF
CALL mc_lam(mc_mat,mc_pk,mc_fa,mc_lc,mc_la,mc_d)
CALL mc_lam(mc_mat,mc_pk,mc_fb,mc_lc,mc_lb,mc_d)
mc_dlat=mc_la-mc_lb
END FUNCTION mc_dlat

! (2026-12-19) mean latent heat per unit melt fraction between mc_fa and mc_fb (J/kg); mc_lc without MELTS tables
PURE DOUBLE PRECISION FUNCTION mc_lavg(mc_mat,mc_pk,mc_fa,mc_fb,mc_lc)
INTEGER,INTENT(IN)::mc_mat
DOUBLE PRECISION,INTENT(IN)::mc_pk,mc_fa,mc_fb,mc_lc
DOUBLE PRECISION::mc_la,mc_d
mc_lavg=mc_lc
IF (.NOT. mc_thermo(mc_mat)) RETURN
IF (ABS(mc_fa-mc_fb)>1.0D-9) THEN
 mc_lavg=mc_dlat(mc_mat,mc_pk,mc_fa,mc_fb,mc_lc)/(mc_fa-mc_fb)
ELSE
 CALL mc_lam(mc_mat,mc_pk,mc_fa,mc_lc,mc_la,mc_d)
 mc_lavg=mc_d
END IF
END FUNCTION mc_lavg

! (2026-12-19) heat capacity (J/kg/K) of material mc_mat at melt fraction mc_f, pressure mc_pk (kbar), temperature
! mc_tt (C; used below the solidus); mc_cc (the constant-based value) for a material without MELTS tables
PURE DOUBLE PRECISION FUNCTION mc_cp(mc_mat,mc_pk,mc_f,mc_tt,mc_cc)
INTEGER,INTENT(IN)::mc_mat
DOUBLE PRECISION,INTENT(IN)::mc_pk,mc_f,mc_tt,mc_cc
INTEGER::mc_i,mc_a,mc_b,mc_k
DOUBLE PRECISION::mc_w,mc_u,mc_ca,mc_cb,mc_ts
mc_cp=mc_cc
IF (.NOT. mc_thermo(mc_mat)) RETURN
mc_i=MCV_ID(mc_mat)
CALL mc_pcol(mc_i,mc_pk,mc_a,mc_b,mc_w)
IF (mc_f<=0.05) THEN
 mc_k=1; mc_u=0.0
ELSE IF (mc_f>=1.0) THEN
 mc_k=19; mc_u=1.0
ELSE
 mc_k=MIN(19,INT(mc_f/0.05)); mc_u=(mc_f-0.05*mc_k)/0.05
END IF
mc_ca=(1.0-mc_u)*MCT_CP(mc_k,mc_a,mc_i)+mc_u*MCT_CP(mc_k+1,mc_a,mc_i)
mc_cb=(1.0-mc_u)*MCT_CP(mc_k,mc_b,mc_i)+mc_u*MCT_CP(mc_k+1,mc_b,mc_i)
mc_cp=(1.0-mc_w)*mc_ca+mc_w*mc_cb
IF (mc_f<=0.0) THEN   ! below the solidus: Berman shape from the solidus down (2026-12-19)
 mc_ts=(1.0-mc_w)*MCV_T(0,mc_a,mc_i)+mc_w*MCV_T(0,mc_b,mc_i)
 IF (mc_tt<mc_ts) mc_cp=mc_cp*mc_cpshape(MAX(0.0D0,mc_tt))/mc_cpshape(mc_ts)
END IF
END FUNCTION mc_cp

! (2026-12-19) shape of silicate heat capacity with temperature mc_tt (C): mean of the Berman (1988) cp of ten
! rock-forming silicates (MELTS coefficients; see the header), normalized to 1 at 1000 C
PURE DOUBLE PRECISION FUNCTION mc_cpshape(mc_tt)
DOUBLE PRECISION,INTENT(IN)::mc_tt
DOUBLE PRECISION::mc_tk
mc_tk=mc_tt+273.15
mc_cpshape=1.21335421+(-7.14657201)/SQRT(mc_tk)+(-2.35171254e4)/mc_tk**2+2.97947716e6/mc_tk**3
END FUNCTION mc_cpshape

! melt fraction and its slope (per C) in column mc_p of curve mc_i at temperature mc_tt
PURE SUBROUTINE mc_col(mc_i,mc_p,mc_tt,mc_f,mc_s)
INTEGER,INTENT(IN)::mc_i,mc_p
DOUBLE PRECISION,INTENT(IN)::mc_tt
DOUBLE PRECISION,INTENT(OUT)::mc_f,mc_s
INTEGER::mc_k,mc_n
mc_n=MCV_N(mc_p,mc_i)
IF (mc_tt<=MCV_T(0,mc_p,mc_i)) THEN
 mc_f=0.0
 mc_s=0.0
ELSE IF (mc_tt>=MCV_T(mc_n,mc_p,mc_i)) THEN
 mc_f=1.0
 mc_s=0.0
ELSE
 mc_k=0
 DO WHILE (mc_k<mc_n-1)
  IF (mc_tt<MCV_T(mc_k+1,mc_p,mc_i)) EXIT
  mc_k=mc_k+1
 END DO
 mc_s=(MCV_F(mc_k+1,mc_p,mc_i)-MCV_F(mc_k,mc_p,mc_i))/(MCV_T(mc_k+1,mc_p,mc_i)-MCV_T(mc_k,mc_p,mc_i))
 mc_f=MCV_F(mc_k,mc_p,mc_i)+mc_s*(mc_tt-MCV_T(mc_k,mc_p,mc_i))
END IF
END SUBROUTINE mc_col

! melt fraction mc_f and slope mc_s (per C) of material mc_mat at pressure mc_pk (kbar), temperature mc_tt (C);
! 0 and 0 for a material without a curve
PURE SUBROUTINE mc_eval(mc_mat,mc_pk,mc_tt,mc_f,mc_s)
INTEGER,INTENT(IN)::mc_mat
DOUBLE PRECISION,INTENT(IN)::mc_pk,mc_tt
DOUBLE PRECISION,INTENT(OUT)::mc_f,mc_s
INTEGER::mc_i,mc_a
DOUBLE PRECISION::mc_x,mc_w,mc_fa,mc_sa,mc_fb,mc_sb
mc_f=0.0
mc_s=0.0
IF (mc_mat<0 .OR. mc_mat>99) RETURN
mc_i=MCV_ID(mc_mat)
IF (mc_i==0) RETURN
IF (mc_tt<=MCV_TLO(mc_i)) RETURN   ! below the solidus at every pressure
IF (mc_tt>=MCV_THI(mc_i)) THEN    ! above the liquidus at every pressure
 mc_f=1.0
 RETURN
END IF
mc_x=mc_pk-MCV_PK1(mc_i)+1.0
IF (mc_x<=1.0) THEN
 CALL mc_col(mc_i,1,mc_tt,mc_f,mc_s)
ELSE IF (mc_x>=REAL(MC_NP)) THEN
 CALL mc_col(mc_i,MC_NP,mc_tt,mc_f,mc_s)
ELSE
 mc_a=INT(mc_x)
 mc_w=mc_x-mc_a
 CALL mc_col(mc_i,mc_a,mc_tt,mc_fa,mc_sa)
 CALL mc_col(mc_i,mc_a+1,mc_tt,mc_fb,mc_sb)
 mc_f=(1.0-mc_w)*mc_fa+mc_w*mc_fb
 mc_s=(1.0-mc_w)*mc_sa+mc_w*mc_sb
END IF
END SUBROUTINE mc_eval

! temperature (C) at which material mc_mat at pressure mc_pk (kbar) has melt fraction mc_fx (bisection; for
! mc_fx>=1 the liquidus, for mc_fx<=0 the solidus)
FUNCTION mc_temp(mc_mat,mc_pk,mc_fx)
INTEGER,INTENT(IN)::mc_mat
DOUBLE PRECISION,INTENT(IN)::mc_pk,mc_fx
DOUBLE PRECISION::mc_temp,mc_lo,mc_hi,mc_mid,mc_f,mc_s,mc_target
INTEGER::mc_it
mc_lo=0.0
mc_hi=2000.0
mc_target=MIN(1.0D0,MAX(1.0D-9,mc_fx))
IF (mc_fx>=1.0) mc_target=1.0D0-1.0D-12
DO mc_it=1,60
 mc_mid=0.5*(mc_lo+mc_hi)
 CALL mc_eval(mc_mat,mc_pk,mc_mid,mc_f,mc_s)
 IF (mc_f>=mc_target) THEN
  mc_hi=mc_mid
 ELSE
  mc_lo=mc_mid
 END IF
END DO
mc_temp=mc_hi
END FUNCTION mc_temp

! .TRUE. if material mc_mat has a melting curve
PURE LOGICAL FUNCTION mc_has(mc_mat)
INTEGER,INTENT(IN)::mc_mat
mc_has=.FALSE.
IF (mc_mat>=0 .AND. mc_mat<=99) mc_has=(MCV_ID(mc_mat)>0)
! (2026-12-19) the mantle does not melt: no latent heat, melt fraction stays 0 (its 1300-1500 C line is kept only as
! the reference temperature of the subsolidus cp shape). Mantle melting is not modeled; magma enters as intrusions.
IF (mc_mat==MANTLE_MAT) mc_has=.FALSE.
END FUNCTION mc_has

! the point of the melting curve of material mc_mat at pressure mc_pk where the melt fraction is mc_fx: temperature
! mc_ts (C) and the slope mc_ss (per C) of the segment above it (the curve, interpolated between two pressure
! columns, is piecewise linear with corners at the points of both columns; it is walked from low T). For
! mc_fx>=1: the liquidus and slope 0.
PURE SUBROUTINE mc_inv(mc_mat,mc_pk,mc_fx,mc_ts,mc_ss)
INTEGER,INTENT(IN)::mc_mat
DOUBLE PRECISION,INTENT(IN)::mc_pk,mc_fx
DOUBLE PRECISION,INTENT(OUT)::mc_ts,mc_ss
INTEGER::mc_i,mc_a,mc_b,mc_ka,mc_kb
DOUBLE PRECISION::mc_x,mc_w,mc_t0,mc_t1,mc_f0,mc_f1,mc_fa,mc_fb,mc_sa,mc_sb
mc_ts=0.0
mc_ss=0.0
IF (mc_mat<0 .OR. mc_mat>99) RETURN
mc_i=MCV_ID(mc_mat)
IF (mc_i==0) RETURN
mc_x=mc_pk-MCV_PK1(mc_i)+1.0
IF (mc_x<=1.0) THEN
 mc_a=1
 mc_b=1
 mc_w=0.0
ELSE IF (mc_x>=REAL(MC_NP)) THEN
 mc_a=MC_NP
 mc_b=MC_NP
 mc_w=0.0
ELSE
 mc_a=INT(mc_x)
 mc_b=mc_a+1
 mc_w=mc_x-mc_a
END IF
! walk the corners of both columns in increasing T; mc_ka, mc_kb: next corner of each not yet passed
mc_t0=MIN(MCV_T(0,mc_a,mc_i),MCV_T(0,mc_b,mc_i))
mc_f0=0.0
mc_ka=0
mc_kb=0
IF (MCV_T(0,mc_a,mc_i)<=mc_t0) mc_ka=1
IF (MCV_T(0,mc_b,mc_i)<=mc_t0) mc_kb=1
DO
 IF (mc_ka>MCV_N(mc_a,mc_i) .AND. mc_kb>MCV_N(mc_b,mc_i)) EXIT
 IF (mc_ka>MCV_N(mc_a,mc_i)) THEN
  mc_t1=MCV_T(mc_kb,mc_b,mc_i)
 ELSE IF (mc_kb>MCV_N(mc_b,mc_i)) THEN
  mc_t1=MCV_T(mc_ka,mc_a,mc_i)
 ELSE
  mc_t1=MIN(MCV_T(mc_ka,mc_a,mc_i),MCV_T(mc_kb,mc_b,mc_i))
 END IF
 CALL mc_col(mc_i,mc_a,mc_t1,mc_fa,mc_sa)
 CALL mc_col(mc_i,mc_b,mc_t1,mc_fb,mc_sb)
 mc_f1=(1.0-mc_w)*mc_fa+mc_w*mc_fb
 IF (mc_ka<=MCV_N(mc_a,mc_i)) THEN
  IF (MCV_T(mc_ka,mc_a,mc_i)<=mc_t1) mc_ka=mc_ka+1
 END IF
 IF (mc_kb<=MCV_N(mc_b,mc_i)) THEN
  IF (MCV_T(mc_kb,mc_b,mc_i)<=mc_t1) mc_kb=mc_kb+1
 END IF
 IF (mc_f1>mc_fx .AND. mc_f1>mc_f0 .AND. mc_t1>mc_t0) THEN
  mc_ss=(mc_f1-mc_f0)/(mc_t1-mc_t0)
  mc_ts=mc_t0+(MAX(mc_fx,mc_f0)-mc_f0)/mc_ss
  RETURN
 END IF
 mc_t0=mc_t1
 mc_f0=mc_f1
END DO
mc_ts=mc_t0   ! the liquidus
mc_ss=0.0
END SUBROUTINE mc_inv

! latent-heat source terms of a cell (Voller and Swaminathan 1991): melt fraction f1 at the last time step, f2 at
! the last iteration, temperature mc_tt of the last iteration, mc_coef=L*density*volume/dt. The melt fraction at
! the new temperature T is linearized about the point of the curve where it is f2, f2+s*(T-T*) with T*=F^-1(f2)
! and s the slope there, so the source L*density*volume*(f1-f(T))/dt is Su+Sp*T. A solid (f2=0) or molten (f2=1)
! cell has s=0: only the difference f1-f2 remains, the heat released or taken up when the cell crossed the solidus
! or liquidus in this time step (the linear form, MELT_LINEAR=1, sets Su=Sp=0 there); if its new temperature is
! inside the melting range, the update gives it melt and the next iteration takes the slope. Linearizing about
! F^-1(f2) rather than about the last temperature makes the iteration Newton's method on the enthalpy, which
! converges across the corners of the curve, and as T* and s depend on f2 alone the source and the update below
! always use the same line, so a converged cell (f unchanged) conserves energy exactly. mc_tt is not used.
! (2026-12-19) mc_c=density*volume/dt, mc_lc the constant latent heat (J/kg). With the MELTS latent heat
! (mc_thermo) the source is mc_c*(Lam(f1)-Lam(f)), linearized the same way: Lam(f) = Lam(f2)+L(f2)*s*(T-T*), so
! Su=mc_c*((Lam(f1)-Lam(f2))+L(f2)*s*T*) and Sp=-mc_c*L(f2)*s; a converged cell releases exactly Lam(f1)-Lam(f2).
! Without it, the constant-L form as before (same arithmetic).
PURE SUBROUTINE mc_source(mc_mat,mc_pk,mc_tt,mc_f1,mc_f2,mc_c,mc_lc,mc_su,mc_sp)
INTEGER,INTENT(IN)::mc_mat
DOUBLE PRECISION,INTENT(IN)::mc_pk,mc_tt,mc_f1,mc_f2,mc_c,mc_lc
DOUBLE PRECISION,INTENT(OUT)::mc_su,mc_sp
DOUBLE PRECISION::mc_ts,mc_s,mc_coef,mc_la1,mc_la2,mc_dl1,mc_dl2
! (2026-12-27) fast path: a solid or molten cell (slope 0) whose melt fraction has not changed this step (f1 = f2)
! has Su = 0 exactly (both forms below reduce to mc_c*0); Sp is 0 or -0, which enters the solver only as
! ap0+alpha+beta-Sp, so 0 gives the same result. Most cells of a large grid are solid, so this skips the lookups.
IF (mc_f1==mc_f2 .AND. (mc_f2<=0.0 .OR. mc_f2>=1.0)) THEN
 mc_su=0.0D0
 mc_sp=0.0D0
 RETURN
END IF
CALL mc_lin(mc_mat,mc_pk,mc_tt,mc_f2,mc_ts,mc_s)
IF (mc_thermo(mc_mat)) THEN
 CALL mc_lam(mc_mat,mc_pk,mc_f1,mc_lc,mc_la1,mc_dl1)
 CALL mc_lam(mc_mat,mc_pk,mc_f2,mc_lc,mc_la2,mc_dl2)
 mc_sp=-mc_c*mc_dl2*mc_s
 mc_su=mc_c*((mc_la1-mc_la2)+mc_dl2*mc_s*mc_ts)
ELSE
 mc_coef=mc_lc*mc_c
 mc_sp=-mc_coef*mc_s
 mc_su=mc_coef*((mc_f1-mc_f2)+mc_s*mc_ts)
END IF
END SUBROUTINE mc_source

! the linearization of mc_source and mc_update: T* and the slope (0 for a solid or a molten cell)
PURE SUBROUTINE mc_lin(mc_mat,mc_pk,mc_tt,mc_f2,mc_ts,mc_s)
INTEGER,INTENT(IN)::mc_mat
DOUBLE PRECISION,INTENT(IN)::mc_pk,mc_tt,mc_f2
DOUBLE PRECISION,INTENT(OUT)::mc_ts,mc_s
INTEGER::mc_i
mc_ts=0.0
mc_s=0.0
IF (mc_mat<0 .OR. mc_mat>99) RETURN
mc_i=MCV_ID(mc_mat)
IF (mc_i==0) RETURN
IF (mc_f2<=0.0 .OR. mc_f2>=1.0) RETURN   ! solid or molten
CALL mc_inv(mc_mat,mc_pk,mc_f2,mc_ts,mc_s)
END SUBROUTINE mc_lin

! melt fraction after an iteration: the line of mc_source at the new temperature, f2+s*(T-T*), within 0 and 1, moved
! from f2 by the relaxation factor; for a solid or molten cell (s=0), f(T). Both f2+s*(T-T*) and f(T) lie on the
! same side of f2; the step taken is the smaller of the two. Within a segment they are equal; past a corner where
! the curve gets flatter (e.g. the solidus extension steeper than the first table segment) the line overshoots,
! and two iterations can otherwise jump back and forth across the corner without converging (found 2026-12-19
! with SOLIDUS_DT_MAX 50). The converged state (f2 = f(T*), T = T*) is the same.
PURE DOUBLE PRECISION FUNCTION mc_update(mc_mat,mc_pk,mc_tt,mc_f2,mc_relax)
INTEGER,INTENT(IN)::mc_mat
DOUBLE PRECISION,INTENT(IN)::mc_pk,mc_tt,mc_f2,mc_relax
DOUBLE PRECISION::mc_ts,mc_s,mc_f,mc_ft
! (2026-12-27) fast path: a solid cell (f2 = 0) below the lowest solidus of its curve stays at 0 (below: slope 0,
! f(T) = 0, so f2+relax*(0-f2) clamped to 0 and 1 is 0)
IF (mc_f2==0.0 .AND. mc_mat>=0 .AND. mc_mat<=99) THEN
 IF (MCV_ID(mc_mat)>0) THEN
  IF (mc_tt<=MCV_TLO(MCV_ID(mc_mat))) THEN
   mc_update=0.0D0
   RETURN
  END IF
 END IF
END IF
CALL mc_lin(mc_mat,mc_pk,mc_tt,mc_f2,mc_ts,mc_s)
mc_ft=mc_frac(mc_mat,mc_pk,mc_tt)
IF (mc_s>0.0) THEN
 mc_f=mc_f2+mc_s*(mc_tt-mc_ts)
 IF (ABS(mc_ft-mc_f2)<ABS(mc_f-mc_f2)) mc_f=mc_ft
ELSE
 mc_f=mc_ft
END IF
mc_update=MIN(1.0D0,MAX(0.0D0,mc_f2+mc_relax*(mc_f-mc_f2)))
END FUNCTION mc_update

! melt fraction alone
PURE DOUBLE PRECISION FUNCTION mc_frac(mc_mat,mc_pk,mc_tt)
INTEGER,INTENT(IN)::mc_mat
DOUBLE PRECISION,INTENT(IN)::mc_pk,mc_tt
DOUBLE PRECISION::mc_s
CALL mc_eval(mc_mat,mc_pk,mc_tt,mc_frac,mc_s)
END FUNCTION mc_frac

END MODULE melt_curve
