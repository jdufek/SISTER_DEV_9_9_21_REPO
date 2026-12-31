!----------------------------------------------------------------------------!
! Fast-run support (added 2026-12-31; scenario_suite/FAST_SUITE_PLAN.md): step timers, the compact thermal output
! that replaces the 3-D write-out in Monte Carlo runs, and the setup of the flux-based supply.
!
! INPUT (optional line after CREEP): OUTPUT_TIER THERMAL_DT SLICE_DT RING
!   OUTPUT_TIER 0 (default): output as before. 1 (trend): the 3-D write-out only at the last step, and none of the
!     large per-step files GEOTHERM_SIDE, CHAMBER_INFO, STRESS_BODIES. 2 (Monte Carlo): as 1 with no 3-D files at
!     all (not the initial TEMP, TEMP_F, DENSITY0, POROSITY0 either); THERMAL_SLICES is then the only spatial record.
!   THERMAL_DT (yr, 0 off; default 250): THERMAL_PROFILES and THERMAL_SUMMARY at the first step at or after each
!     multiple of THERMAL_DT, and at the last step.
!   SLICE_DT (yr, 0 off; default 2500): THERMAL_SLICES (centre x-y slice, K = BASE_Z/2, of T and melt fraction).
!   RING (m, default 5000): width of the ring region around the sill box.
! INPUT (optional line after that): SUPPLY_FLUX (km3/kyr; 0 or missing: FREQUENCY steps between intrusions, as
!   before). With a flux, the time between sills is drawn uniformly in 0..2 tau years, tau = mean sill volume / flux,
!   independent of the time step (several sills in one step when tau < dt). The mean sill volume comes from the sill
!   size rules (lengths uniform in DIKE_WIDTH..SILL_LENGTH, rounded to cells; SILL_WIDTH cells thick).
!
! Regions for the thermal output (on the x-z plane): 1 footprint = the sill box (INTRUDE_I1..I2, K1..K2),
! 2 ring = within RING (TH_RING, default 5 km) of the box, 3 far = the rest. Depth is below the starting ground (row JSURF).
! THERMAL_PROFILES (unformatted, big-endian): a header record (NY, nreg, niso, iso(1:niso) C, JSURF, dx dy dz m,
!   columns per region), then per output a record (step, time_yr, intrusion cells (material 2) in the domain) and a record with, as REAL(4) arrays (NY,nreg):
!   ncell, T_mean, T_max, f_mean, n_f01 (cells f>0.1), n_f04 (f>=0.4), and n_hot (NY,nreg,niso) above each isotherm.
! THERMAL_SUMMARY (text): per output and region: V_f01, V_f04 (km3), surface heat flow (mW/m2, k dT/dz over the top
!   400 m of rock, column mean), that gradient (C/km), intrusion cells in the domain, and for each isotherm: volume above it (km3), its depth under the region (mean, min,
!   max of the shallowest cell at or above it, columns that reach it) and the share of columns that reach it.
! TIMING: seconds per part of the step (cumulative), every 1000 steps and at the end.
!----------------------------------------------------------------------------!
SUBROUTINE tm_lap(tm_i)
USE run
IMPLICIT NONE
INTEGER,INTENT(IN)::tm_i
INTEGER(8)::tm_c
CALL SYSTEM_CLOCK(tm_c,TM_RATE)
IF (tm_i>0 .AND. TM_LAST>0) TM_ACC(tm_i)=TM_ACC(tm_i)+DBLE(tm_c-TM_LAST)/DBLE(TM_RATE)
TM_LAST=tm_c
END SUBROUTINE tm_lap


SUBROUTINE tm_write
USE run, run_sum=>SUM   ! the module has a variable SUM, which hides the intrinsic
IMPLICIT NONE
CHARACTER(LEN=20),PARAMETER::tm_name(TM_N)=(/ 'random, stress      ','surface, tect. adj. ','intrusion           ', &
  'eruption, chamber   ','erosion, sed., creep','pressure, flux rec. ','prepare heat solve  ','heat sweeps x y z   ', &
  'edges, properties   ','3-D write-out       ','melt stats, HF out  ','thermal output      ' /)
INTEGER::tm_i
OPEN(987800,FILE='TIMING',STATUS='REPLACE')
WRITE(987800,'(A,I8,A,F12.1,A,F9.4)') '# step',ZZ,'  total s',SUM(TM_ACC),'  s/step',SUM(TM_ACC)/DBLE(MAX(ZZ,1))
DO tm_i=1,TM_N
 WRITE(987800,'(A20,F12.2,F9.4,F7.1)') tm_name(tm_i),TM_ACC(tm_i),TM_ACC(tm_i)/DBLE(MAX(ZZ,1)), &
   100.0D0*TM_ACC(tm_i)/MAX(SUM(TM_ACC),1.0D-9)
END DO
CLOSE(987800)
END SUBROUTINE tm_write


SUBROUTINE init_fastrun
USE run
IMPLICIT NONE
INTEGER::fI,fK,fn
DOUBLE PRECISION::fdx,fdz,fu,fnx,fnz,dt_yr
dt_yr=DeltaTime/(86400.0D0*365.0D0)
TH_EVERY=0; TH_SLICE=0
IF (TH_DT>0.0) TH_EVERY=MAX(1,NINT(TH_DT/dt_yr))
IF (TH_SDT>0.0) TH_SLICE=MAX(1,NINT(TH_SDT/dt_yr))
! supply: mean sill volume (km3) from the size rules
fnx=0.0; fnz=0.0
DO fn=1,10000
 fu=(DBLE(fn)-0.5D0)/10000.0D0
 fnx=fnx+MAX(1,NINT((DIKE_WIDTH+fu*(SILL_LENGTH-DIKE_WIDTH))/deltaX))
 fnz=fnz+MAX(1,NINT((DIKE_WIDTH+fu*(SILL_LENGTH-DIKE_WIDTH))/deltaZ))
END DO
SUP_VMEAN=(fnx/10000.0D0)*(fnz/10000.0D0)*DBLE(SILL_WIDTH)*deltaX*deltaY*deltaZ/1.0D9
IF (SUPPLY_FLUX>0.0) THEN
 SUP_TAU=SUP_VMEAN/SUPPLY_FLUX*1000.0D0
 SUP_NEXT=DBLE(FREQUENCYADJUST)*dt_yr      ! the first sill keeps its step (init_diking)
 SUP_STATE=MOD(ABS(INT(random_seed1,8))*7919_8+12345_8,2147483647_8)
 IF (SUP_STATE==0) SUP_STATE=1
 WRITE(*,'(A,F9.3,A,ES11.4,A,F9.2,A)') ' supply: flux',SUPPLY_FLUX,' km3/kyr, mean sill',SUP_VMEAN,' km3, mean interval', &
   SUP_TAU,' yr'
END IF
IF (TH_EVERY==0 .AND. TH_SLICE==0) RETURN
! regions
ALLOCATE(TH_REG(BASE_X,BASE_Z))
DO fK=1,BASE_Z
 DO fI=1,BASE_X
  fdx=MAX(0.0D0,DBLE(INTRUDE_I1-fI),DBLE(fI-INTRUDE_I2))*deltaX
  fdz=MAX(0.0D0,DBLE(INTRUDE_K1-fK),DBLE(fK-INTRUDE_K2))*deltaZ
  IF (fdx==0.0 .AND. fdz==0.0) THEN
   TH_REG(fI,fK)=1
  ELSE IF (SQRT(fdx*fdx+fdz*fdz)<=TH_RING) THEN
   TH_REG(fI,fK)=2
  ELSE
   TH_REG(fI,fK)=3
  END IF
 END DO
END DO
IF (TH_EVERY>0) THEN
 OPEN(987801,FILE='THERMAL_PROFILES',FORM='unformatted')
 WRITE(987801) BASE_Y,3,TH_NISO,TH_ISO,JSURF,DBLE(deltaX),DBLE(deltaY),DBLE(deltaZ),COUNT(TH_REG==1),COUNT(TH_REG==2), &
   COUNT(TH_REG==3)
 OPEN(987802,FILE='THERMAL_SUMMARY')
 WRITE(987802,'(A,F9.1,A,F9.1,A,4F7.1)') '# every',TH_DT,' yr; ring',TH_RING,' m; isotherms (C)',TH_ISO
 WRITE(987802,'(A)') '# step time_yr region(1 footprint 2 ring 3 far) V_f01_km3 V_f04_km3 q_mW_m2 grad_C_per_km n_intrusion_cells | per isotherm: '// &
   'V_hot_km3 z_mean_km z_min_km z_max_km frac_columns'
END IF
IF (TH_SLICE>0) THEN
 OPEN(987803,FILE='THERMAL_SLICES',FORM='unformatted')
 WRITE(987803) BASE_X,BASE_Y,BASE_Z/2,JSURF,DBLE(deltaX),DBLE(deltaY)
END IF
END SUBROUTINE init_fastrun


SUBROUTINE thermal_output
USE run, run_sum=>SUM, run_qs=>qs, run_ttop=>Ttop
IMPLICIT NONE
INTEGER::tI,tJ,tK,tr,tp,tmat,ttop,tng
REAL(4)::pn(BASE_Y,3),pt(BASE_Y,3),pmx(BASE_Y,3),pf(BASE_Y,3),p1(BASE_Y,3),p4(BASE_Y,3),ph(BASE_Y,3,TH_NISO)
REAL(4)::sl_t(BASE_X,BASE_Y),sl_f(BASE_X,BASE_Y)
DOUBLE PRECISION::tf,tT,tyr,cv,zd,zs(3,TH_NISO),zmn(3,TH_NISO),zmx(3,TH_NISO),nz(3,TH_NISO),qs(3),nq(3),gs(3)
INTEGER(8)::tni
LOGICAL::tdo,sdo,tfound(TH_NISO)
tdo=.FALSE.; sdo=.FALSE.
! the first step at or after each multiple of THERMAL_DT (SLICE_DT), so runs with other time steps line up, and the last
tyr=DeltaTime/(86400.0D0*365.0D0)
IF (TH_EVERY>0) tdo=(INT(DBLE(ZZ)*tyr/TH_DT+1.0D-9)>INT(DBLE(ZZ-1)*tyr/TH_DT+1.0D-9)) .OR. ZZ==TIMESTEPS
IF (TH_SLICE>0) sdo=(INT(DBLE(ZZ)*tyr/TH_SDT+1.0D-9)>INT(DBLE(ZZ-1)*tyr/TH_SDT+1.0D-9)) .OR. ZZ==TIMESTEPS
IF (.NOT. (tdo .OR. sdo)) RETURN
tyr=DBLE(ZZ)*DeltaTime/(86400.0D0*365.0D0)
cv=deltaX*deltaY*deltaZ/1.0D9
IF (tdo) THEN
 pn=0.0; pt=0.0; pmx=-1.0E30; pf=0.0; p1=0.0; p4=0.0; ph=0.0
 zs=0.0; zmn=1.0D30; zmx=-1.0D30; nz=0.0; qs=0.0; nq=0.0; gs=0.0; tni=0
 tng=MAX(1,NINT(400.0D0/deltaY))
 DO tK=1,BASE_Z
  DO tI=1,BASE_X
   tr=TH_REG(tI,tK)
   ttop=JSRF(tI,tK)
   tfound=.FALSE.
   DO tJ=ttop,1,-1
    tmat=MaterialSwitch(tI,tJ,tK)
    IF (tmat==AIR_MAT) CYCLE
    IF (tmat==2 .OR. tmat==MANTLE_MAT) THEN
     tf=MeltFracDikeN2(tI,tJ,tK)
    ELSE
     tf=MeltFracCrockN2(tI,tJ,tK)
    END IF
    tT=newA(tI,tJ,tK)
    IF (tmat==2) tni=tni+1
    pn(tJ,tr)=pn(tJ,tr)+1.0
    pt(tJ,tr)=pt(tJ,tr)+REAL(tT,4)
    pmx(tJ,tr)=MAX(pmx(tJ,tr),REAL(tT,4))
    pf(tJ,tr)=pf(tJ,tr)+REAL(tf,4)
    IF (tf>0.1D0) p1(tJ,tr)=p1(tJ,tr)+1.0
    IF (tf>=0.4D0) p4(tJ,tr)=p4(tJ,tr)+1.0
    DO tp=1,TH_NISO
     IF (tT>=TH_ISO(tp)) THEN
      ph(tJ,tr,tp)=ph(tJ,tr,tp)+1.0
      IF (.NOT. tfound(tp)) THEN
       tfound(tp)=.TRUE.
       zd=(DBLE(JSURF-tJ)+0.5D0)*deltaY/1000.0D0
       zs(tr,tp)=zs(tr,tp)+zd; zmn(tr,tp)=MIN(zmn(tr,tp),zd); zmx(tr,tp)=MAX(zmx(tr,tp),zd); nz(tr,tp)=nz(tr,tp)+1.0
      END IF
     END IF
    END DO
   END DO
   IF (ttop-tng>=1) THEN   ! surface heat flow (W/m2) over the top 400 m of rock
    qs(tr)=qs(tr)+kcond(tI,ttop,tK)*(newA(tI,ttop-tng,tK)-newA(tI,ttop,tK))/(DBLE(tng)*deltaY)
    gs(tr)=gs(tr)+(newA(tI,ttop-tng,tK)-newA(tI,ttop,tK))/(DBLE(tng)*deltaY/1000.0D0)
    nq(tr)=nq(tr)+1.0
   END IF
  END DO
 END DO
 WHERE (pn>0.0)
  pt=pt/pn; pf=pf/pn
 ELSEWHERE
  pt=0.0; pf=0.0; pmx=0.0
 END WHERE
 WRITE(987801) ZZ,tyr,tni
 WRITE(987801) pn,pt,pmx,pf,p1,p4,ph
 DO tr=1,3
  WRITE(987802,'(I8,F12.1,I3,2ES12.4,2F9.2,I10)',ADVANCE='NO') ZZ,tyr,tr,SUM(p1(:,tr))*cv,SUM(p4(:,tr))*cv, &
    1000.0D0*qs(tr)/MAX(nq(tr),1.0D0),gs(tr)/MAX(nq(tr),1.0D0),tni
  DO tp=1,TH_NISO
   IF (nz(tr,tp)>0.0) THEN
    WRITE(987802,'(ES12.4,3F9.3,F7.3)',ADVANCE='NO') SUM(ph(:,tr,tp))*cv,zs(tr,tp)/nz(tr,tp),zmn(tr,tp),zmx(tr,tp), &
      nz(tr,tp)/MAX(1.0D0,DBLE(COUNT(TH_REG==tr)))
   ELSE
    WRITE(987802,'(ES12.4,3F9.3,F7.3)',ADVANCE='NO') 0.0D0,-1.0D0,-1.0D0,-1.0D0,0.0D0
   END IF
  END DO
  WRITE(987802,*)
 END DO
 CALL FLUSH(987802)
END IF
IF (sdo) THEN
 tK=BASE_Z/2
 DO tJ=1,BASE_Y
  DO tI=1,BASE_X
   tmat=MaterialSwitch(tI,tJ,tK)
   IF (tmat==2 .OR. tmat==MANTLE_MAT) THEN
    sl_f(tI,tJ)=REAL(MeltFracDikeN2(tI,tJ,tK),4)
   ELSE
    sl_f(tI,tJ)=REAL(MeltFracCrockN2(tI,tJ,tK),4)
   END IF
   sl_t(tI,tJ)=REAL(newA(tI,tJ,tK),4)
  END DO
 END DO
 WRITE(987803) ZZ,tyr
 WRITE(987803) sl_t,sl_f,INT(MaterialSwitch(:,:,tK),2)
END IF
END SUBROUTINE thermal_output


! (2026-12-31) melt oxide (wt%) of material m_mat at pressure m_pk (kbar) and melt fraction m_f from the MELTS tables
! OXIDEn_mat (n = m_ox: 1 SiO2, 15 H2O): row XVAL is melt fraction 0.05*XVAL, column the pressure index as in hf_output
! (INT of kbar, 1..10). Linear in melt fraction, clamped to 0.05..1. (hf_output's weights sum to 0 when the melt
! fraction is below 0.05 or at 1, so its MELT_SIO2 etc. are 0 there; not used here.)
DOUBLE PRECISION FUNCTION melt_ox(m_mat,m_ox,m_pk,m_f)
USE run
IMPLICIT NONE
INTEGER,INTENT(IN)::m_mat,m_ox
DOUBLE PRECISION,INTENT(IN)::m_pk,m_f
INTEGER::mp,mx,mx1
DOUBLE PRECISION::ma,mb,mr
mp=MIN(10,MAX(1,INT(m_pk)))
mr=MIN(20.0D0,MAX(1.0D0,m_f/0.05D0))
mx=MIN(19,INT(mr)); mx1=mx+1
mb=mr-DBLE(mx); ma=1.0D0-mb
IF (m_ox==1) THEN
 SELECT CASE (m_mat)
 CASE (1); melt_ox=ma*OXIDE1_1(mp,mx)+mb*OXIDE1_1(mp,mx1)
 CASE (2); melt_ox=ma*OXIDE1_2(mp,mx)+mb*OXIDE1_2(mp,mx1)
 CASE (3); melt_ox=ma*OXIDE1_3(mp,mx)+mb*OXIDE1_3(mp,mx1)
 CASE (4); melt_ox=ma*OXIDE1_4(mp,mx)+mb*OXIDE1_4(mp,mx1)
 CASE (5); melt_ox=ma*OXIDE1_5(mp,mx)+mb*OXIDE1_5(mp,mx1)
 CASE (6); melt_ox=ma*OXIDE1_6(mp,mx)+mb*OXIDE1_6(mp,mx1)
 CASE DEFAULT; melt_ox=ma*OXIDE1_11(mp,mx)+mb*OXIDE1_11(mp,mx1)
 END SELECT
ELSE
 SELECT CASE (m_mat)
 CASE (1); melt_ox=ma*OXIDE15_1(mp,mx)+mb*OXIDE15_1(mp,mx1)
 CASE (2); melt_ox=ma*OXIDE15_2(mp,mx)+mb*OXIDE15_2(mp,mx1)
 CASE (3); melt_ox=ma*OXIDE15_3(mp,mx)+mb*OXIDE15_3(mp,mx1)
 CASE (4); melt_ox=ma*OXIDE15_4(mp,mx)+mb*OXIDE15_4(mp,mx1)
 CASE (5); melt_ox=ma*OXIDE15_5(mp,mx)+mb*OXIDE15_5(mp,mx1)
 CASE (6); melt_ox=ma*OXIDE15_6(mp,mx)+mb*OXIDE15_6(mp,mx1)
 CASE DEFAULT; melt_ox=ma*OXIDE15_11(mp,mx)+mb*OXIDE15_11(mp,mx1)
 END SELECT
END IF
END FUNCTION melt_ox


! (2026-12-31) uniform 0..1 for the sill intervals of SUPPLY_FLUX: MINSTD (Park and Miller 1993, multiplier 48271),
! state SUP_STATE seeded from the run's seed in init_fastrun; 64-bit products do not overflow
SUBROUTINE sup_rand(sr_u)
USE run
IMPLICIT NONE
DOUBLE PRECISION,INTENT(OUT)::sr_u
SUP_STATE=MOD(48271_8*SUP_STATE,2147483647_8)
sr_u=DBLE(SUP_STATE)/2147483647.0D0
END SUBROUTINE sup_rand
