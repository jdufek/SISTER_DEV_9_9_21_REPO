!----------------------------------------------------------------------------!
! stress (added 2026-12-24): crustal stress, stage 1 step S1 of DESIGN_stress.md (STRESS_MODE 1; 0 leaves the
! model as before). Sign convention: compression positive, stress beyond lithostatic.
!
! Tectonic stress SIGT = s_xx in every rock cell, a Maxwell element driven by the tectonic strain rate along x:
!  - plane strain along z (eps_zz = 0) with a free vertical (s_yy = 0): s_xx = E' eps_xx, E' = 2G/(1-nu), and
!    s_zz = nu s_xx (not stored);
!  - strain rate of the cell's layer from tectonics.f90 (rate v of its layer times the column's strain weight
!    TECT_GW; + extension), so the stress rate is -E' eps_dot (extension makes s_xx negative, tension);
!  - relaxation ds/dt = -E' eps_dot - s/tau_M, tau_M = eta(T)/G, with the chamber's wall law
!    eta = CH_VISC_A exp(CH_VISC_E/(R T)) and G = CH_SHEAR; integrated exactly over a step at constant T and
!    eps_dot: s <- s exp(-x) + (-E' eps_dot) dt (1 - exp(-x))/x, x = dt/tau_M;
!  - mobile cells (melt fraction above CRITICAL_MELT) and air carry s = 0; the mantle is stressed like rock;
!  - frictional cap (Anderson faulting, Byerlee friction ST_MUF, hydrostatic pore pressure from the local ground):
!    P_eff = LITHO_P - rho_w g z, f = (sqrt(1+mu^2)+mu)^2 (3.12 for mu 0.6), and
!      extension (sigma3 = sigma_xx):   s_xx >= -P_eff (1 - 1/f)
!      compression (sigma1 = sigma_xx): s_xx <=  P_eff (f - 1)
!    (the design text writes P_eff as (1-lambda) P_L; here the pore pressure is taken from the depth directly).
! SIGT moves with the rock (shift.f90). The step is taken after the tectonic moves, with the temperature of the
! previous heat solve.
!
! Files: STRESS_INFO (settings, temperatures of given Maxwell times), STRESS_XX (SIGT in MPa at each write-out,
! unformatted like the other 3-D fields), STRESS_PROFILE (center column at each write-out: depth, T, eta, tau_M,
! s_xx, the elastic-viscous steady value -E' eps_dot tau_M and the two caps).
!
! (2026-12-25) Step S2, bodies and the wall-failure trigger (CHAMBER_MODE 1; DESIGN_stress.md 1.2 and 1.4a):
!  - each chamber body is a center of dilatation (full space): for r >= R2 (outside its relaxed shell)
!      s_ij = G dV_c/(pi r^3) (3/2 rr - 1/2 delta_ij),   dV_c = beta_c V dP + dV_s,  beta_c = 3/(4G),
!    i.e. s_rr = G dV_c/(pi r^3), s_tt = -s_rr/2 (at the wall of an elastic body s_rr = dP, s_tt = -dP/2);
!    inside the shell (R1 <= r < R2) the deviatoric stress has relaxed: isotropic, s = s_rr(r) (design decision 3,
!    proposed); inside the body isotropic at the wall value. st_body_field sums these over the bodies of the LAST
!    chamber step (a one-step lag: the bodies are processed one after another, so this step's list is not complete
!    when a body is checked); a body counts only beyond the near-field guard (2026-12-25): distance >= the checked
!    body's extent radius + max(its extent radius, its R2) (extent: farthest cell center + half a cell), which also
!    drops the body's own entry from the last step.
!  - remote stress at a body: tectonic (s_xx = mean SIGT of the rock in the body's wall shell, the CH_SHELL cells used
!    for T_w; s_zz = nu s_xx; s_yy = 0) plus the other bodies at its center. Relaxed (hot) walls carry no tectonic
!    stress in stage 1, so the tectonic term acts on bodies with stiff walls (stage-1 limitation, see 1.7).
!  - wall stress (tension positive, sigma = -s): the body's own hoop tension dP/2 (isotropic in the wall plane) plus
!    the remote stress concentrated by a spherical cavity (Goodier 1933), in tensor form at a wall point of normal n
!      sigma_t = a tr(S) P + b P S P + c (n.S.n) P,  P = I - n n,
!      a = (15 nu - 3)/(2(7 - 5 nu)),  b = 15(1 - nu)/(7 - 5 nu),  c = -15 nu/(7 - 5 nu)
!    (checked against the full Papkovich-Neuber solution: SURFACE_DEV/stress/goodier_check_fast.py; uniaxial S
!    gives 2.02 S at the equator and -0.59 S at the pole for nu 0.25, all-round S gives 1.5 S). The largest
!    in-plane principal value over 406 wall directions (a Fibonacci sphere and the 6 axes) is the wall tension T.
!  - TRIGGER_MODE 1: a body triggers when T >= TENSILE_STRENGTH (ST_TS) and it has eruptible melt, in place of
!    dP >= CH_DP_CRIT; with no remote stress T = dP/2, so ST_TS = 10 MPa is the default 20 MPa rule. TRIGGER_MODE 0
!    keeps the overpressure rule, and T is still computed and written (diagnostic).
!    (2026-12-25) TRIGGER_MODE 1 also needs dP > 0 (the magma pushes; remote stress alone opens no dike), and any
!    trigger (either mode) sets SIGT to 0 in the body's wall cells (the dike takes up the strain), so stiff walls
!    under tectonic stress no longer fail every step; the stress then builds again at the tectonic rate.
!  - STRESS_BODIES: every body of at least CH_VOUT, or that triggered, each step: center, R1, R2, dP, dV_c, the
!    tectonic s_xx, the body and remote parts of T, T, the failure direction n, outcome.
!
! (2026-12-25) Step S3, dike paths from the Moho (DIKE_PATH 1; DESIGN_stress.md 1.4b, 1.9): st_dike_path steps a dike
! along its plane perpendicular to sigma3 (st_stress_at: SIGT + bodies; st_eig3), with a remembered plane normal,
! and ends it at the drawn depth (SILL_DEPTH_MODE 0) or where it stalls, the stress turns sigma3 vertical, or melt
! captures it (SILL_DEPTH_MODE 1); reaching the ground with SILL_DEPTH_MODE 1 is a vent. DIKE_PATHS, DIKE_VENTS.
!----------------------------------------------------------------------------!
SUBROUTINE init_stress
USE run
IMPLICIT NONE
DOUBLE PRECISION::s_f,s_ep,s_t(4),s_tc
INTEGER::s_n
DOUBLE PRECISION,PARAMETER::s_R=8.314D0,s_yr=86400.0D0*365.0D0
IF (STRESS_MODE==0) RETURN
ALLOCATE(SIGT(BASE_X,BASE_Y,BASE_Z))
SIGT=0.0D0
OPEN(987711,FILE='STRESS_XX',form='unformatted')
OPEN(987712,FILE='STRESS_INFO')
OPEN(987713,FILE='STRESS_PROFILE')
s_f=(SQRT(1.0D0+ST_MUF**2)+ST_MUF)**2
s_ep=2.0D0*CH_SHEAR/(1.0D0-ST_NU)
WRITE(987712,'(A)') '# stress stage 1, step S1: tectonic stress s_xx (Maxwell element, frictional cap); stress.f90'
WRITE(987712,'(A,I3)')    'STRESS_MODE              ',STRESS_MODE
WRITE(987712,'(A,ES12.4)') 'SHEAR G (Pa)             ',CH_SHEAR
WRITE(987712,'(A,F8.4)')   'POISSON nu               ',ST_NU
WRITE(987712,'(A,ES12.4)') "E' = 2G/(1-nu) (Pa)      ",s_ep
WRITE(987712,'(A,2ES12.4)') 'VISC_A (Pa s) VISC_E (J/mol)',CH_VISC_A,CH_VISC_E
WRITE(987712,'(A,2F8.4)')  'FRICTION mu, f           ',ST_MUF,s_f
WRITE(987712,'(A,F8.3)')   'TENSILE_STRENGTH (MPa)   ',ST_TS/1.0D6
WRITE(987712,'(A,I3)')    'SHELL_STRESS             ',ST_SHELL   ! (2026-12-26) 1 corrected Maxwell-shell source and tension
WRITE(987712,'(A)') '# temperature (C) where the Maxwell time eta/G equals:'
s_t=(/1.0D0,1.0D2,1.0D4,1.0D6/)
DO s_n=1,4
 s_tc=CH_VISC_E/(s_R*LOG(MAX(CH_SHEAR*s_t(s_n)*s_yr/CH_VISC_A,1.0001D0)))-273.15D0
 WRITE(987712,'(A,ES9.1,A,F8.1)') '  tau_M',s_t(s_n),' yr:',s_tc
END DO
WRITE(987712,'(A)') '# per write-out: step time_yr max_tension(MPa) max_compression(MPa) capped_cells relaxed_cells'
WRITE(987713,'(A)') '# center column at each write-out; after each "# step time_yr" line: row depth_m T_C log10eta_Pas '// &
   'log10tauM_yr s_xx_MPa steady_MPa cap_ext_MPa cap_comp_MPa'
CALL FLUSH(987712); CALL FLUSH(987713)
! (2026-12-25) wall sample directions: a Fibonacci sphere of 400 points and the 6 axes
DO s_n=1,400
 s_t(1)=1.0D0-(2.0D0*REAL(s_n,8)-1.0D0)/400.0D0                     ! cos of the polar angle from y
 s_t(2)=SQRT(MAX(0.0D0,1.0D0-s_t(1)**2))
 s_t(3)=REAL(s_n,8)*3.14159265358979D0*(3.0D0-SQRT(5.0D0))           ! golden angle
 ST_SPT(:,s_n)=(/s_t(2)*COS(s_t(3)),s_t(1),s_t(2)*SIN(s_t(3))/)
END DO
ST_SPT(:,401)=(/1.0D0,0.0D0,0.0D0/); ST_SPT(:,402)=(/-1.0D0,0.0D0,0.0D0/)
ST_SPT(:,403)=(/0.0D0,1.0D0,0.0D0/); ST_SPT(:,404)=(/0.0D0,-1.0D0,0.0D0/)
ST_SPT(:,405)=(/0.0D0,0.0D0,1.0D0/); ST_SPT(:,406)=(/0.0D0,0.0D0,-1.0D0/)
ALLOCATE(ST_BC(3,1),ST_BR1(1),ST_BR2(1),ST_BDV(1),ST_NC(3,1),ST_NR1(1),ST_NR2(1),ST_NDV(1),ST_BRB(1),ST_NRB(1))
ST_NB=0; ST_NBN=0
IF (DIKE_PATH==1) THEN   ! (2026-12-25, S3)
 OPEN(987716,FILE='DIKE_PATHS')
 WRITE(987716,'(A,I2,A,F8.2,A,F6.1)') '# dike paths (stress.f90, st_dike_path); SILL_DEPTH_MODE',SILL_DEPTH_MODE, &
    '  SOURCE_DP (MPa)',ST_SOURCE_DP/1.0D6,'  SILL_ROTATION (deg)',ST_SILL_ROT
 WRITE(987716,'(A)') '# ending: 0 drawn depth, 1 shallowest allowed row, 2 captured by melt, 3 stalled (dP_tip < 0), '// &
    '4 sigma3 near vertical'
 WRITE(987716,'(A)') '# step i0 j0 k0 i_end j_end k_end rows_below_ground depth_m ending dP_tip_MPa n3x n3y n3z '// &
    'length_km dx_km dz_km'
 IF (SILL_DEPTH_MODE==1) THEN
  OPEN(987717,FILE='DIKE_VENTS')
  WRITE(987717,'(A)') '# dikes from the Moho that reached the ground (vents; no sill placed): step i k volume_km3'
 END IF
END IF
IF (CHAMBER_MODE==1) THEN
 OPEN(987714,FILE='STRESS_BODIES')
 WRITE(987714,'(A,I2,A,F7.2,A)') '# TRIGGER_MODE',TRIGGER_MODE,' (0 dP >= DP_CRIT, 1 wall tension >= TENSILE_STRENGTH =', &
    ST_TS/1.0D6,' MPa); all stresses MPa, tension positive in T'
 WRITE(987714,'(A)') '# step time_yr body x_km y_km z_km R1_m R2_m dP_MPa dVc_m3 Sx_tect_MPa T_body_MPa T_remote_MPa '// &
    'T_MPa nx ny nz trigger outcome'
END IF
END SUBROUTINE init_stress


SUBROUTINE stress_step
USE run
IMPLICIT NONE
INTEGER::sI,sJ,sK,s_mat,s_lay
INTEGER,EXTERNAL::tect_layer
DOUBLE PRECISION::s_v(3),s_dt,s_yr,s_rate,s_tau,s_x,s_phi,s_f,s_ep,s_z,s_pe,s_lo,s_hi,s_fm
DOUBLE PRECISION,PARAMETER::s_R=8.314D0,s_ys=86400.0D0*365.0D0
IF (STRESS_MODE==0) RETURN
s_dt=DeltaTime/s_ys
s_yr=REAL(ZZ,8)*s_dt
CALL tect_rates(s_yr,s_v)
s_f=(SQRT(1.0D0+ST_MUF**2)+ST_MUF)**2
s_ep=2.0D0*CH_SHEAR/(1.0D0-ST_NU)
! (2026-12-27) OpenMP: every cell is independent (profile: 18% of the 8-thread step on the 100 m scenario grid)
!$OMP PARALLEL DO PRIVATE(sI,sJ,sK,s_mat,s_lay,s_rate,s_tau,s_x,s_phi,s_z,s_pe,s_lo,s_hi,s_fm)
DO sK=1,BASE_Z
 DO sJ=1,BASE_Y
  DO sI=1,BASE_X
   s_mat=MaterialSwitch(sI,sJ,sK)
   IF (s_mat==AIR_MAT) THEN
    SIGT(sI,sJ,sK)=0.0D0
    CYCLE
   END IF
   IF (s_mat==2) THEN
    s_fm=MeltFracDikeN1(sI,sJ,sK)
   ELSE IF (s_mat==MANTLE_MAT) THEN
    s_fm=0.0D0
   ELSE
    s_fm=MeltFracCrockN1(sI,sJ,sK)
   END IF
   IF (s_fm>CRITICAL_MELT) THEN   ! mobile: no stress carried
    SIGT(sI,sJ,sK)=0.0D0
    CYCLE
   END IF
   s_lay=tect_layer(sI,sJ,sK)
   s_rate=-s_ep*s_v(s_lay)*TECT_GW(sI,s_lay)                                  ! Pa/yr
   s_tau=CH_VISC_A*EXP(MIN(600.0D0,CH_VISC_E/(s_R*(newA(sI,sJ,sK)+273.15D0))))/CH_SHEAR/s_ys   ! yr
   s_x=s_dt/s_tau
   IF (s_x<1.0D-6) THEN
    s_phi=1.0D0-0.5D0*s_x
   ELSE
    s_phi=(1.0D0-EXP(-s_x))/s_x
   END IF
   SIGT(sI,sJ,sK)=SIGT(sI,sJ,sK)*EXP(-s_x)+s_rate*s_dt*s_phi
   ! frictional cap
   s_z=MAX(0.0D0,(REAL(JSRF(sI,sK)-sJ,8)+0.5D0)*deltaY)
   s_pe=MAX(0.0D0,LITHO_P(sI,sJ,sK)-1000.0D0*9.81D0*s_z)
   s_lo=-s_pe*(1.0D0-1.0D0/s_f)
   s_hi=s_pe*(s_f-1.0D0)
   SIGT(sI,sJ,sK)=MIN(s_hi,MAX(s_lo,SIGT(sI,sJ,sK)))
  END DO
 END DO
END DO
!$OMP END PARALLEL DO
END SUBROUTINE stress_step


SUBROUTINE stress_output
USE run
IMPLICIT NONE
INTEGER::sI,sJ,sK,s_mat,s_lay,s_nc,s_nr
INTEGER,EXTERNAL::tect_layer
DOUBLE PRECISION::s_v(3),s_dt,s_yr,s_eta,s_tau,s_f,s_ep,s_z,s_pe,s_lo,s_hi,s_st,s_tol
DOUBLE PRECISION,PARAMETER::s_R=8.314D0,s_ys=86400.0D0*365.0D0
IF (STRESS_MODE==0) RETURN
write(987711) SIGT/1.0D6
s_dt=DeltaTime/s_ys
s_yr=REAL(ZZ,8)*s_dt
CALL tect_rates(s_yr,s_v)
s_f=(SQRT(1.0D0+ST_MUF**2)+ST_MUF)**2
s_ep=2.0D0*CH_SHEAR/(1.0D0-ST_NU)
! capped and relaxed (tau_M below the step) cells
s_nc=0; s_nr=0
DO sK=1,BASE_Z
 DO sJ=1,BASE_Y
  DO sI=1,BASE_X
   s_mat=MaterialSwitch(sI,sJ,sK)
   IF (s_mat==AIR_MAT) CYCLE
   s_z=MAX(0.0D0,(REAL(JSRF(sI,sK)-sJ,8)+0.5D0)*deltaY)
   s_pe=MAX(0.0D0,LITHO_P(sI,sJ,sK)-1000.0D0*9.81D0*s_z)
   s_tol=1.0D-9*MAX(1.0D0,s_pe)
   IF (SIGT(sI,sJ,sK)<=-s_pe*(1.0D0-1.0D0/s_f)+s_tol .AND. SIGT(sI,sJ,sK)<0.0D0) s_nc=s_nc+1
   IF (SIGT(sI,sJ,sK)>=s_pe*(s_f-1.0D0)-s_tol .AND. SIGT(sI,sJ,sK)>0.0D0) s_nc=s_nc+1
   s_tau=CH_VISC_A*EXP(MIN(600.0D0,CH_VISC_E/(s_R*(newA(sI,sJ,sK)+273.15D0))))/CH_SHEAR/s_ys
   IF (s_tau<s_dt) s_nr=s_nr+1
  END DO
 END DO
END DO
WRITE(987712,'(I8,F14.1,2F12.4,2I10)') ZZ,s_yr,-MINVAL(SIGT)/1.0D6,MAXVAL(SIGT)/1.0D6,s_nc,s_nr
CALL FLUSH(987712)
! center column profile
sI=BASE_X/2; sK=BASE_Z/2
WRITE(987713,'(A,I8,F14.1)') '# step time_yr',ZZ,s_yr
DO sJ=JSRF(sI,sK),1,-1
 s_mat=MaterialSwitch(sI,sJ,sK)
 IF (s_mat==AIR_MAT) CYCLE
 s_lay=tect_layer(sI,sJ,sK)
 s_eta=CH_VISC_A*EXP(MIN(600.0D0,CH_VISC_E/(s_R*(newA(sI,sJ,sK)+273.15D0))))
 s_tau=s_eta/CH_SHEAR/s_ys
 s_st=-s_ep*s_v(s_lay)*TECT_GW(sI,s_lay)*s_tau
 s_z=MAX(0.0D0,(REAL(JSRF(sI,sK)-sJ,8)+0.5D0)*deltaY)
 s_pe=MAX(0.0D0,LITHO_P(sI,sJ,sK)-1000.0D0*9.81D0*s_z)
 s_lo=-s_pe*(1.0D0-1.0D0/s_f)
 s_hi=s_pe*(s_f-1.0D0)
 WRITE(987713,'(I6,F10.1,F9.2,F8.3,F9.3,5ES13.5)') sJ,s_z,newA(sI,sJ,sK),LOG10(s_eta),LOG10(s_tau), &
    SIGT(sI,sJ,sK)/1.0D6,s_st/1.0D6,s_lo/1.0D6,s_hi/1.0D6
END DO
CALL FLUSH(987713)
END SUBROUTINE stress_output


! (2026-12-25, S2) list of bodies built during a chamber step; the last complete list is used for the stress sums
SUBROUTINE st_bodies_begin(s_n)
USE run
IMPLICIT NONE
INTEGER,INTENT(IN)::s_n
IF (STRESS_MODE==0) RETURN
IF (SIZE(ST_NR1)<MAX(1,s_n)) THEN
 DEALLOCATE(ST_NC,ST_NR1,ST_NR2,ST_NDV,ST_NRB)
 ALLOCATE(ST_NC(3,MAX(1,s_n)),ST_NR1(MAX(1,s_n)),ST_NR2(MAX(1,s_n)),ST_NDV(MAX(1,s_n)),ST_NRB(MAX(1,s_n)))
END IF
ST_NBN=s_n
ST_NR1=0.0D0; ST_NR2=0.0D0; ST_NDV=0.0D0; ST_NC=0.0D0; ST_NRB=0.0D0
END SUBROUTINE st_bodies_begin


SUBROUTINE st_body_set(s_b,s_c,s_r1,s_r2,s_rb,s_dv)
USE run
IMPLICIT NONE
INTEGER,INTENT(IN)::s_b
DOUBLE PRECISION,INTENT(IN)::s_c(3),s_r1,s_r2,s_rb,s_dv
IF (STRESS_MODE==0 .OR. s_b<1 .OR. s_b>ST_NBN) RETURN
ST_NC(:,s_b)=s_c; ST_NR1(s_b)=s_r1; ST_NR2(s_b)=s_r2; ST_NDV(s_b)=s_dv; ST_NRB(s_b)=MAX(s_rb,s_r1)
END SUBROUTINE st_body_set


SUBROUTINE st_bodies_end
USE run
IMPLICIT NONE
IF (STRESS_MODE==0) RETURN
IF (SIZE(ST_BR1)<MAX(1,ST_NBN)) THEN
 DEALLOCATE(ST_BC,ST_BR1,ST_BR2,ST_BDV,ST_BRB)
 ALLOCATE(ST_BC(3,MAX(1,ST_NBN)),ST_BR1(MAX(1,ST_NBN)),ST_BR2(MAX(1,ST_NBN)),ST_BDV(MAX(1,ST_NBN)),ST_BRB(MAX(1,ST_NBN)))
END IF
ST_NB=ST_NBN
IF (ST_NB>0) THEN
 ST_BC(:,1:ST_NB)=ST_NC(:,1:ST_NB); ST_BR1(1:ST_NB)=ST_NR1(1:ST_NB)
 ST_BR2(1:ST_NB)=ST_NR2(1:ST_NB); ST_BDV(1:ST_NB)=ST_NDV(1:ST_NB); ST_BRB(1:ST_NB)=ST_NRB(1:ST_NB)
END IF
END SUBROUTINE st_bodies_end


! stress (Pa, compression positive, beyond lithostatic) of the last step's bodies at point s_p (m); bodies within
! s_rx of the point are left out (s_rx = 0: none left out). (2026-12-25) Near-field guard: with s_rx > 0 (the
! extent radius of the body at s_p) a body counts only if the two do not overlap, distance >= s_rx + max(its extent,
! its R2): the point source is only valid well away from a source, and next to a flat sill it overstated the stress
! (neighbors gave up to 220 MPa). Earlier rule: distance >= max(s_rx, its R2), with s_rx = R2 of the body.
SUBROUTINE st_body_field(s_p,s_rx,s_s)
USE run
IMPLICIT NONE
DOUBLE PRECISION,INTENT(IN)::s_p(3),s_rx
DOUBLE PRECISION,INTENT(OUT)::s_s(3,3)
INTEGER::s_b,s_i,s_j
DOUBLE PRECISION::s_d(3),s_r,s_m,s_rr
DOUBLE PRECISION,PARAMETER::s_pi=3.14159265358979D0
s_s=0.0D0
DO s_b=1,ST_NB
 IF (ST_BDV(s_b)==0.0D0) CYCLE
 s_d=s_p-ST_BC(:,s_b)
 s_r=SQRT(DOT_PRODUCT(s_d,s_d))   ! (the run module has a variable SUM)
 IF (s_rx>0.0D0 .AND. s_r<s_rx+MAX(ST_BRB(s_b),ST_BR2(s_b))) CYCLE
 s_m=CH_SHEAR*ST_BDV(s_b)/s_pi
 IF (s_r>=ST_BR2(s_b)) THEN
  s_rr=s_m/s_r**3
  s_d=s_d/s_r
  DO s_j=1,3
   DO s_i=1,3
    s_s(s_i,s_j)=s_s(s_i,s_j)+s_rr*(1.5D0*s_d(s_i)*s_d(s_j)-MERGE(0.5D0,0.0D0,s_i==s_j))
   END DO
  END DO
 ELSE                                              ! inside the relaxed shell (isotropic) or the body
  s_rr=s_m/MAX(s_r,ST_BR1(s_b))**3
  ! (2026-12-26, SHELL_STRESS 1) uniform inside R2: s_m is then G dV_out/pi, so a relaxed shell carries the cavity
  ! pressure throughout (PyLith V2); the original used the cavity dV_c and grew toward R1, up to (1+alpha) dP
  IF (ST_SHELL==1) s_rr=s_m/ST_BR2(s_b)**3
  DO s_i=1,3
   s_s(s_i,s_i)=s_s(s_i,s_i)+s_rr
  END DO
 END IF
END DO
END SUBROUTINE st_body_field


! wall tension of a body (S2): center s_c (m), radii s_r1, s_r2 (m), overpressure s_dp (Pa), tectonic s_xx s_sx (Pa,
! compression positive). Returns the body part s_tb = dP/2, the remote part s_tr (largest over the wall), their sum
! s_t and the wall direction s_nv where it is largest (Pa, tension positive). (s_r1: for the failure point, S3.)
! (2026-12-26) s_dvs (m3): the shell's relaxed volume dV_s; s_alp: its alpha (chamber.f90). With SHELL_STRESS 1 and a
! shell (alpha > 0) the tension is the larger of the hoop stress at R1 and just outside R2 (PyLith V2, DESIGN_stress.md
! 3.2), with beta_c V = pi R1^3/G and the relaxed fraction f = dV_s/(alpha beta_c V dP) (0..1):
!   at R1: dP/2 - (3/2) dV_s/(alpha beta_c V) + (1 - f) T_remote
!   at R2: (1/2)(R1/R2)^3 (dP + dV_s (1+nu)/(3(1-nu))/(beta_c V)) + f T_remote
! The remote term moves from the cavity wall to the shell edge as the shell relaxes (the split by f is an
! interpolation, not checked against PyLith); s_tb and s_tr are then the body and remote parts at the chosen place.
SUBROUTINE st_wall(s_c,s_r1,s_r2,s_rb,s_dp,s_sx,s_dvs,s_alp,s_tb,s_tr,s_t,s_nv)
USE run
IMPLICIT NONE
DOUBLE PRECISION,INTENT(IN)::s_c(3),s_r1,s_r2,s_rb,s_dp,s_sx,s_dvs,s_alp
DOUBLE PRECISION,INTENT(OUT)::s_tb,s_tr,s_t,s_nv(3)
INTEGER::s_k,s_i
DOUBLE PRECISION::s_s(3,3),s_g(3,3),s_pm(3,3),s_w(3,3),s_n(3),s_trg,s_nsn,s_a,s_b,s_cc,s_tw,s_tw2,s_l
DOUBLE PRECISION::s_tr0
s_tb=0.5D0*s_dp
CALL st_body_field(s_c,MAX(s_rb,s_r1),s_s)         ! other bodies (compression positive), near-field guard
s_s(1,1)=s_s(1,1)+s_sx; s_s(3,3)=s_s(3,3)+ST_NU*s_sx
s_g=-s_s                                           ! remote stress, tension positive
s_a=(15.0D0*ST_NU-3.0D0)/(2.0D0*(7.0D0-5.0D0*ST_NU))
s_b=15.0D0*(1.0D0-ST_NU)/(7.0D0-5.0D0*ST_NU)
s_cc=-15.0D0*ST_NU/(7.0D0-5.0D0*ST_NU)
s_trg=s_g(1,1)+s_g(2,2)+s_g(3,3)
s_tr=-1.0D30; s_nv=(/0.0D0,1.0D0,0.0D0/)
DO s_k=1,406
 s_n=ST_SPT(:,s_k)
 s_pm=-SPREAD(s_n,2,3)*SPREAD(s_n,1,3)
 DO s_i=1,3
  s_pm(s_i,s_i)=s_pm(s_i,s_i)+1.0D0
 END DO
 s_nsn=DOT_PRODUCT(s_n,MATMUL(s_g,s_n))
 s_w=s_a*s_trg*s_pm+s_b*MATMUL(s_pm,MATMUL(s_g,s_pm))+s_cc*s_nsn*s_pm
 s_tw=s_w(1,1)+s_w(2,2)+s_w(3,3)                   ! eigenvalues 0 (along n), l1, l2
 s_tw2=DOT_PRODUCT(RESHAPE(s_w,(/9/)),RESHAPE(s_w,(/9/)))
 s_l=0.5D0*(s_tw+SQRT(MAX(0.0D0,2.0D0*s_tw2-s_tw**2)))
 IF (s_l>s_tr) THEN
  s_tr=s_l; s_nv=s_n
 END IF
END DO
s_tr0=s_tr
CALL st_shell_t(s_r1,s_r2,s_dp,s_dvs,s_alp,s_tr0,s_tb,s_tr)   ! (2026-12-26) relaxing shell: R1 or R2
s_t=s_tb+s_tr
END SUBROUTINE st_wall


! (2026-12-26) body and remote parts of the wall tension with a relaxing Maxwell shell (SHELL_STRESS 1; formulas in the
! st_wall header): radii s_r1, s_r2 (m), overpressure s_dp (Pa), shell volume s_dvs (m3) and alpha s_alp, remote
! tension at the cavity wall s_tr0 (Pa, largest over the wall). Without a shell, or with SHELL_STRESS 0: dP/2 and s_tr0.
SUBROUTINE st_shell_t(s_r1,s_r2,s_dp,s_dvs,s_alp,s_tr0,s_tb,s_tr)
USE run
IMPLICIT NONE
DOUBLE PRECISION,INTENT(IN)::s_r1,s_r2,s_dp,s_dvs,s_alp,s_tr0
DOUBLE PRECISION,INTENT(OUT)::s_tb,s_tr
DOUBLE PRECISION::s_bcv,s_fr,s_t1,s_t2
s_tb=0.5D0*s_dp; s_tr=s_tr0
IF (ST_SHELL/=1 .OR. s_alp<=0.0D0 .OR. s_r2<=s_r1) RETURN
s_bcv=3.14159265358979D0*s_r1**3/CH_SHEAR          ! beta_c V of the elastic cavity
IF (s_dp>0.0D0) THEN
 s_fr=MAX(0.0D0,MIN(1.0D0,s_dvs/(s_alp*s_bcv*s_dp)))
ELSE
 s_fr=MERGE(1.0D0,0.0D0,s_dvs>0.0D0)
END IF
s_t1=0.5D0*s_dp-1.5D0*s_dvs/(s_alp*s_bcv)
s_t2=0.5D0*(s_r1/s_r2)**3*(s_dp+s_dvs*(1.0D0+CH_NU)/(3.0D0*(1.0D0-CH_NU))/s_bcv)
IF (s_t1+(1.0D0-s_fr)*s_tr0>=s_t2+s_fr*s_tr0) THEN
 s_tb=s_t1; s_tr=(1.0D0-s_fr)*s_tr0
ELSE
 s_tb=s_t2; s_tr=s_fr*s_tr0
END IF
END SUBROUTINE st_shell_t


! (2026-12-25, S3) eigenvalues s_w (ascending) and unit eigenvectors s_v(:,n) of a symmetric 3x3 matrix (Jacobi)
SUBROUTINE st_eig3(s_a,s_w,s_v)
IMPLICIT NONE
DOUBLE PRECISION,INTENT(IN)::s_a(3,3)
DOUBLE PRECISION,INTENT(OUT)::s_w(3),s_v(3,3)
DOUBLE PRECISION::s_m(3,3),s_r(3,3),s_th,s_t,s_c,s_s,s_off,s_sc,s_x(3)
INTEGER::s_it,s_p,s_q,s_i,s_j
s_m=s_a; s_v=0.0D0
DO s_i=1,3
 s_v(s_i,s_i)=1.0D0
END DO
s_sc=MAXVAL(ABS(s_a))
DO s_it=1,50
 s_off=ABS(s_m(1,2))+ABS(s_m(1,3))+ABS(s_m(2,3))
 IF (s_off<=1.0D-14*s_sc .OR. s_off==0.0D0) EXIT
 DO s_p=1,2
  DO s_q=s_p+1,3
   IF (ABS(s_m(s_p,s_q))<=1.0D-300) CYCLE
   s_th=(s_m(s_q,s_q)-s_m(s_p,s_p))/(2.0D0*s_m(s_p,s_q))
   s_t=SIGN(1.0D0,s_th)/(ABS(s_th)+SQRT(s_th**2+1.0D0))
   s_c=1.0D0/SQRT(s_t**2+1.0D0); s_s=s_t*s_c
   s_r=0.0D0
   DO s_i=1,3
    s_r(s_i,s_i)=1.0D0
   END DO
   s_r(s_p,s_p)=s_c; s_r(s_q,s_q)=s_c; s_r(s_p,s_q)=s_s; s_r(s_q,s_p)=-s_s
   s_m=MATMUL(TRANSPOSE(s_r),MATMUL(s_m,s_r))
   s_v=MATMUL(s_v,s_r)
  END DO
 END DO
END DO
DO s_i=1,3
 s_w(s_i)=s_m(s_i,s_i)
END DO
DO s_i=1,2                                          ! sort ascending
 DO s_j=s_i+1,3
  IF (s_w(s_j)<s_w(s_i)) THEN
   s_t=s_w(s_i); s_w(s_i)=s_w(s_j); s_w(s_j)=s_t
   s_x=s_v(:,s_i); s_v(:,s_i)=s_v(:,s_j); s_v(:,s_j)=s_x
  END IF
 END DO
END DO
END SUBROUTINE st_eig3


! (2026-12-25, S3) stress beyond lithostatic (Pa, compression positive) at point s_p (m) in cell (s_i,s_j,s_k): the
! tectonic stress of the cell (s_xx = SIGT, s_zz = nu s_xx, s_yy = 0) plus the bodies of the last chamber step
SUBROUTINE st_stress_at(s_p,s_i,s_j,s_k,s_s)
USE run
IMPLICIT NONE
DOUBLE PRECISION,INTENT(IN)::s_p(3)
INTEGER,INTENT(IN)::s_i,s_j,s_k
DOUBLE PRECISION,INTENT(OUT)::s_s(3,3)
s_s=0.0D0
IF (CHAMBER_MODE==1) CALL st_body_field(s_p,0.0D0,s_s)
s_s(1,1)=s_s(1,1)+SIGT(s_i,s_j,s_k)
s_s(3,3)=s_s(3,3)+ST_NU*SIGT(s_i,s_j,s_k)
END SUBROUTINE st_stress_at


! (2026-12-25, S3) dike path from the Moho (DIKE_PATH 1; DESIGN_stress.md 1.4b). The dike starts at the center of
! cell (s_i0,s_j0,s_k0) and steps (a quarter cell at a time) along the direction in its own plane (perpendicular to
! sigma3, the least compressive principal stress of st_stress_at) closest to upward, d = (y - (y.n3) n3)/|.|
! (Dahm 2000; Maccaferri et al. 2011). The dike keeps a plane (normal n_d, x at the start: striking along z, as the
! feeder dike assumes): where sigma3 = sigma2 (within ST_PISO; e.g. around a spherical body, where both tangential
! stresses are equal) n3 is the direction of that plane closest to n_d, and n_d follows n3 wherever it is defined.
! Near-isotropic stress (spread of the principal values below ST_PISO) leaves n_d and the dike rises in its own plane
! (vertical for a vertical dike). Without the memory the tie around a sphere let every dike go straight up past an
! inflated body; with it a dike whose plane faces the body turns toward it (2-D result of Maccaferri et al. 2011).
! s_pi(j), s_pk(j)
! return the dike column of every row j the path passes (its last cell in that row); s_je the sill top row (as the
! row after the straight dike loop of intrude_dikes_sills).
! Endings (s_end): 0 the drawn depth (SILL_DEPTH_MODE 0: s_mode 1, depth below the local ground <= s_rl; s_mode 2,
!   row >= s_rl, the mush box row); 1 the shallowest allowed sill row (INJECT_HEIGHT below the local ground);
!   2 captured, a cell with melt above CAPTURE_F (CRITICAL_MELT by default) at least 15 rows above the start (the existing rule: sill top
!   one row above it); with SILL_DEPTH_MODE 1 also
!   3 stalled, dP_tip = P_source - rho_m g (y - y0) - sigma3 < 0, P_source = LITHO_P(start) + SOURCE_DP, rho_m the
!     MELTS melt density of the sill material at the source (Gudmundsson's dike arrest; the sill forms there);
!   4 rotated: sigma3 within SILL_ROTATION of vertical in ST_PK rows in a row (Kavanagh et al. 2006; Menand 2011).
!   With SILL_DEPTH_MODE 0 the dike does not stall and goes straight up where sigma3 is within 45 degrees of vertical.
! s_dpt: dP_tip at the end (Pa); s_n3: sigma3 direction at the end (0 if isotropic); s_len: path length (m).
SUBROUTINE st_dike_path(s_i0,s_j0,s_k0,s_mode,s_rl,s_pi,s_pk,s_je,s_end,s_dpt,s_n3,s_len)
USE run
USE melt_curve, ONLY: mc_rho
IMPLICIT NONE
INTEGER,INTENT(IN)::s_i0,s_j0,s_k0,s_mode,s_rl
INTEGER,INTENT(OUT)::s_pi(BASE_Y),s_pk(BASE_Y),s_je,s_end
DOUBLE PRECISION,INTENT(OUT)::s_dpt,s_n3(3),s_len
DOUBLE PRECISION,PARAMETER::ST_PISO=1.0D6   ! Pa: below this spread of the principal stresses the dike goes up
INTEGER,PARAMETER::ST_PK=2                  ! rows of sigma3 near vertical that turn a dike into a sill
DOUBLE PRECISION::s_p(3),s_s(3,3),s_w(3),s_v(3,3),s_d(3),s_n(3),s_y(3),s_h,s_rho,s_psrc,s_c,s_cr,s_fm,s_nn,s_nd(3)
INTEGER::s_i,s_j,s_k,s_jn,s_in,s_kn,s_nrot,s_rlmin,s_it,s_mat
LOGICAL::s_rot
s_y=(/0.0D0,1.0D0,0.0D0/)
s_nd=(/1.0D0,0.0D0,0.0D0/)   ! the dike's plane normal
s_pi=0; s_pk=0
s_i=s_i0; s_j=s_j0; s_k=s_k0
s_p=(/(REAL(s_i,8)-0.5D0)*deltaX,(REAL(s_j,8)-0.5D0)*deltaY,(REAL(s_k,8)-0.5D0)*deltaZ/)
s_pi(s_j)=s_i; s_pk(s_j)=s_k
s_h=0.25D0*MIN(deltaX,deltaY,deltaZ)
s_rho=mc_rho(2,LITHO_P(s_i,s_j,s_k)/1.0e8,1.0D0,rho_melt_basalt)
s_psrc=LITHO_P(s_i,s_j,s_k)+ST_SOURCE_DP
s_cr=COS(ST_SILL_ROT*3.14159265358979D0/180.0D0)
! (2026-12-25) with SILL_DEPTH_MODE 0 (the depth is drawn) a dike never leans more than 45 degrees from vertical: where
! sigma3 is within 45 degrees of vertical it goes straight up. Otherwise, with sigma3 near vertical but just outside
! SILL_ROTATION (e.g. early compression, s_zz close to s_yy), dikes climbed at ~70 degrees and crossed the domain
! (up to 22 km of path) before reaching their drawn row.
IF (SILL_DEPTH_MODE==0) s_cr=COS(45.0D0*3.14159265358979D0/180.0D0)
s_rlmin=CEILING(INJECT_HEIGHT/deltaY-1.0d-6)+1
s_nrot=0; s_len=0.0D0; s_n3=0.0D0; s_dpt=0.0D0; s_end=1; s_je=MIN(BASE_Y,JSRF(s_i,s_k))
DO s_it=1,100*BASE_Y
 ! the current row: endings
 IF (JSRF(s_i,s_k)+1-s_j<=s_rlmin .OR. s_j>=JSRF(s_i,s_k)) THEN
  s_end=1; s_je=MIN(s_j,JSRF(s_i,s_k)); EXIT
 END IF
 IF (SILL_DEPTH_MODE==0) THEN
  IF ((s_mode==1 .AND. JSRF(s_i,s_k)+1-s_j<=s_rl) .OR. (s_mode==2 .AND. s_j>=s_rl)) THEN
   s_end=0; s_je=MIN(s_j,JSRF(s_i,s_k)); EXIT
  END IF
 END IF
 IF (s_j>=s_j0+15) THEN
  s_mat=MaterialSwitch(s_i,s_j,s_k)
  s_fm=MAX(MeltFracCrockN1(s_i,s_j,s_k),MeltFracDikeN1(s_i,s_j,s_k))
  IF (CAP_DMAX>0.0D0) THEN   ! (2026-12-28) CAPTURE_DEPTH: melt deeper than this is crossed
   IF ((REAL(JSRF(s_i,s_k)-s_j,8)+0.5D0)*deltaY>CAP_DMAX) s_fm=0.0D0
  END IF
  IF (s_mat/=AIR_MAT .AND. s_fm>CAPTURE_F) THEN   ! (2026-12-25) CRITICAL_MELT unless CAPTURE_MELT is set
   s_end=2; s_je=s_j+1
   s_pi(s_je)=s_i; s_pk(s_je)=s_k
   EXIT
  END IF
 END IF
 CALL st_stress_at(s_p,s_i,s_j,s_k,s_s)
 CALL st_eig3(s_s,s_w,s_v)
 s_dpt=s_psrc-s_rho*9.81D0*REAL(s_j-s_j0,8)*deltaY-(LITHO_P(s_i,s_j,s_k)+s_w(1))   ! cell centers, as LITHO_P
 s_rot=.FALSE.; s_n=0.0D0
 IF (s_w(3)-s_w(1)>=ST_PISO) THEN
  IF (s_w(2)-s_w(1)<ST_PISO) THEN    ! sigma3 = sigma2: the direction of that plane closest to the dike's normal
   s_n=DOT_PRODUCT(s_nd,s_v(:,1))*s_v(:,1)+DOT_PRODUCT(s_nd,s_v(:,2))*s_v(:,2)
   s_nn=SQRT(DOT_PRODUCT(s_n,s_n))
   IF (s_nn>1.0D-6) THEN
    s_n=s_n/s_nn
   ELSE                              ! the normal is along sigma1: the direction of the plane perpendicular to y
    s_n=DOT_PRODUCT(s_y,s_v(:,2))*s_v(:,1)-DOT_PRODUCT(s_y,s_v(:,1))*s_v(:,2)
    s_nn=SQRT(DOT_PRODUCT(s_n,s_n))
    IF (s_nn>1.0D-6) THEN
     s_n=s_n/s_nn
    ELSE
     s_n=s_v(:,1)
    END IF
   END IF
  ELSE
   s_n=s_v(:,1)
  END IF
  s_c=ABS(DOT_PRODUCT(s_n,s_y))
  s_rot=(s_c>=s_cr)
  IF (DOT_PRODUCT(s_n,s_nd)<0.0D0) s_n=-s_n   ! same sense as the dike's normal
  IF (.NOT. s_rot) s_nd=s_n                    ! the dike's plane follows sigma3 (not into a sill plane)
 END IF
 s_n3=s_n
 IF (SILL_DEPTH_MODE==1) THEN
  IF (s_dpt<0.0D0) THEN
   s_end=3; s_je=s_j; EXIT
  END IF
  IF (s_rot) THEN
   s_nrot=s_nrot+1
  ELSE
   s_nrot=0
  END IF
  IF (s_nrot>=ST_PK) THEN
   s_end=4; s_je=s_j; EXIT
  END IF
 END IF
 IF (s_rot .OR. ABS(DOT_PRODUCT(s_nd,s_y))>=s_cr) THEN
  s_d=s_y
 ELSE                                          ! up along the dike's plane
  s_d=s_y-DOT_PRODUCT(s_y,s_nd)*s_nd
  s_d=s_d/SQRT(DOT_PRODUCT(s_d,s_d))
 END IF
 ! step until the row changes (sideways moves update the column of this row)
 DO
  s_p=s_p+s_h*s_d; s_len=s_len+s_h
  s_p(1)=MAX(0.5D0*deltaX,MIN((REAL(BASE_X,8)-0.5D0)*deltaX,s_p(1)))
  s_p(3)=MAX(0.5D0*deltaZ,MIN((REAL(BASE_Z,8)-0.5D0)*deltaZ,s_p(3)))
  s_in=MAX(1,MIN(BASE_X,INT(s_p(1)/deltaX)+1))
  s_kn=MAX(1,MIN(BASE_Z,INT(s_p(3)/deltaZ)+1))
  s_jn=MAX(1,MIN(BASE_Y,INT(s_p(2)/deltaY)+1))
  s_i=s_in; s_k=s_kn
  IF (s_jn/=s_j) THEN
   s_j=s_jn
   s_pi(s_j)=s_i; s_pk(s_j)=s_k
   EXIT
  END IF
  s_pi(s_j)=s_i; s_pk(s_j)=s_k
 END DO
 IF (s_j>=BASE_Y) THEN
  s_end=1; s_je=MIN(s_j,JSRF(s_i,s_k)); EXIT
 END IF
END DO
s_je=MAX(s_j0,MIN(BASE_Y,s_je))
IF (s_pi(s_je)==0) THEN
 s_pi(s_je)=s_i; s_pk(s_je)=s_k
END IF
END SUBROUTINE st_dike_path
