!----------------------------------------------------------------------------!
! chamber.f90 (added 2026-12-21; design step 10, DESIGN_surface_and_boundaries.md section 3.5): eruptions from a
! chamber overpressure budget with water exsolution. CHAMBER_MODE=1 replaces the melt-volume trigger of eruption.f90
! (TOTAL_MELT_LC > MIN_ERUPT_VOLUME over the whole zone) with:
!
!  Bodies. Every step, the mobile cells (rock with melt fraction above CRITICAL_MELT; MeltFracDikeN1 for material 2,
!   MeltFracCrockN1 otherwise; not the grid edges) are labeled into connected bodies (6 face neighbors). Each body
!   has volume V, eruptible melt V_av = sum (f - f_res) dV over its cells (f_res = CRITICAL_MELT - 0.1, as in
!   eruption.f90), roof depth H below the ground, footprint area S and perimeter L (its columns), wall temperature
!   T_w (mean temperature of the non-mobile rock within CH_SHELL cells of the body along x, y and z).
!
!  Overpressure dP (Pa) is the cell field PEX; it moves with the rock (shift.f90). A body's previous dP is the
!   volume-weighted mean of PEX over its cells that were mobile at the last check (merging bodies average); a body
!   with no such cells is new and starts at 0. Then, over the step dt,
!       dP = dP_old exp(-dt/tau) + (dV_in + g dV_rho) / (beta V),   g = (1 - exp(-dt/tau)) / (dt/tau)
!   (g: the gradual dV_rho relaxes while it builds; without it hot-walled bodies kept a whole step of pressure)
!   2026-12-22, nonlinear: that is now the first guess only. The body stores the volume E(dP) (Rules: the volume it
!   gives back as dP falls to 0, with the gas dissolving or exsolving), so with p_r = dP_old exp(-dt/tau)
!       E(dP) = E(p_r) + CH_RFRAC dV_in + g dV_rho
!   is solved for dP (ch_solve: secant, bisection if needed; -LITHO_P/2 <= dP <= 5 GPa). Volume put in can all come
!   out, which the linear form did not allow once dV_in is comparable to the gas volume. CH_RFRAC (default 1): the
!   share of a sill that pressurizes the body it joins; the rest counts as room made by moving rock (SILL_ROOM).
!   - dV_in: recharge, the cells of sills (and feeders) placed this step that belong to the body (CHNEW), counted in
!     full in the step they are placed; only into an existing body (a sill in solid rock makes its own room and
!     starts a new body at 0);
!   - dV_rho: the body's own volume change since the last check, sum dV (rho_old/rho_new - 1) over its earlier cells,
!     with rho the mixture density of crystals + melt (MELTS, mc_rho) + exsolved H2O and CO2;
!   - beta = beta_m + beta_c: beta_c = 3/(4 G) (sphere), beta_m the magma's compressibility at equilibrium (volume
!     mean; see Volatiles: it includes the gas that exsolves as pressure falls);
!   - tau = beta eta_w, eta_w = CH_VISC_A exp(CH_VISC_E / (R T_w)) (Degruyter & Huber 2014 values as tabulated by
!     Rucker et al. 2022); the decay is exact, so tau far below dt (hot walls) is stable.
!   That is CH_RELAX 0: the whole wall relaxes and dP decays to 0. With hot (mush) walls tau is minutes to hours, so a
!   large body keeps no pressure from step to step (2026-12-22 runs: T_w ~1000 C, eta_w ~2e13 Pa s).
!  2026-12-22, CH_RELAX 1 (default): Maxwell shell in elastic crust (Dragoni & Magnanensi 1989; Segall 2016 eqs. 11-13
!   and A6, elastic constants the same in the shell and outside). The body is a sphere of radius R1 = (3V/4pi)^(1/3);
!   the shell is the rock connected to it (6 neighbors, through other bodies too) at or above CH_TVE, not mobile, up
!   to R2 = (3(V + V_shell)/4pi)^(1/3) <= roof depth + R1 (the full-space solution needs R2 below the depth). In the
!   [2026-12-23: the edge is now by default the temperature where the wall law's Maxwell time eta(T)/G equals CH_TMVE
!   (0: the step), T = E/(R ln(G t/A)) (380 C for 25 yr), the rock that relaxes within that time; CH_TVE > 0 still
!   sets it. Hot rock is split among the bodies: a flood from all bodies at once gives each hot cell to the body that
!   reaches it first (nearest through hot rock), so the shells do not overlap and their volumes add up to the hot
!   region; a body stops taking cells at its cap (R2 <= roof depth + R1 and, if CH_R21MAX > 0, R2 <= CH_R21MAX R1),
!   and the cells it leaves go to its neighbors. The flood no longer passes through other bodies.]
!   In the
!   Laplace domain the wall displacement is dp R1/(4G) (s + (1+alpha)/t_R)/(s + 1/t_R), that is the cavity volume is
!   beta_c V dP + dV_s with t_R d(dV_s)/dt + dV_s = alpha beta_c V dP:
!       alpha = 3(1-nu)/(1+nu) ((R2/R1)^3 - 1),   t_R = 3 eta_s (1-nu)/(G (1+nu)) (R2/R1)^3,
!   eta_s the wall law at the shell's mean 1/T. Once relaxed the wall compliance is beta_c (1 + alpha), not infinite,
!   so a closed body keeps dP/(1 + eps alpha) of a step dP (eps = beta_c/beta) and loses the rest over
!   t_R/(1 + eps alpha) (Segall eq. 17; written as tau_yr). Over a step (dP taken at its new value: exact for a step
!   change, stable for any dt/t_R), with x = dt/t_R,
!       dV_s(new) = dV_s exp(-x) + alpha beta_c V dP (1 - exp(-x)),
!       E(dP) + alpha beta_c V (1 - exp(-x)) dP = E(dP_old) + CH_RFRAC dV_in + dV_rho + dV_s (1 - exp(-x)),
!   no g factor (the shell term already relaxes dV_rho). dV_s per body volume is the cell field CHSV (moves with the
!   rock); a body's old dV_s is sum CHSV dV over its earlier cells (merging bodies add), new cells bring none. An
!   eruption or a stalled dike changes dP at once and leaves dV_s, which then relaxes (the shell squeezes back in).
!   No hot shell (R2 = R1): alpha = 0, the wall is elastic.
!
!  Volatiles (design option B; H2O and CO2 since 2026-12-21). Cells of a sill (and feeder) take the bulk water CH_W0
!   and CO2 CH_C0 (mass fractions of magma: CHW, CHC); other rock has none (dry crustal melt). ch_eq gives the gas
!   (H2O x_w and CO2 x_c, mass fractions of magma) and the dissolved contents of the melt at pressure P:
!   - CH_SOLUB 1 (default): MagmaSat (Ghiorso & Gualda 2015: the MELTS 1.2 liquid with the Duan & Zhang 2006 H2O-CO2
!     fluid), from the table VOLATILE_TABLE_2 (SURFACE_DEV/chamber/volatiles/make_volatile_table.py, ThermoEngine
!     2.0): H2O and CO2 dissolved in the MELTS liquid of composition 2 at melt fraction f and P (at the MELTS table
!     temperature of that f and P) in equilibrium with a fluid of water mole fraction X, and the fluid's molar
!     volume. X is found by bisection so that the gas left over, w - f H(X) and c - f C(X), has the composition X;
!     if those are negative the melt is undersaturated and holds everything.
!   - CH_SOLUB 0: Liu, Zhang & Behrens (2005) eq. 2a, water only (CH_C0 must be 0; high-silica rhyolite fit, T clamped
!     to 700-1200 C), ideal gas (the Duan & Zhang fluid is ~3% larger for water, ~60% for CO2 at 200 MPa, 1000 C).
!   v = x_g v_g + (1 - x_g)/rho_c exp(-CH_BETA_MELT dP) (2026-12-22: exp, positive at GPa), rho = 1/v, phi_g = x_g v_g / v (x_g = x_w + x_c; P = LITHO_P
!   + PEX; rho_c from MELTS at LITHO_P); beta_m = -(1/v) dv/dP by a 0.5 MPa difference, at equilibrium.
!
!  Rules, for a body with dP >= CH_DP_CRIT and V_av > 0 (LIT_caldera_and_eruption_rules.md section 5). With
!   (2026-12-21, exsolution during the eruption) E(p) = sum dV (rho(dP)/rho(p) - 1) + beta_c V (dP - p), the volume
!   the body expels as its overpressure falls from dP to p, with the gas exsolving on the way (ch_exp), and
!   V_b(p) = sum dV (f - f_res)(1 - phi_g + phi_g/f), its eruptible melt with the gas that melt carries:
!   caldera  if P_u = 1/2 mu K rho_r g H^2 L/S <= dP_max = (rho_r - rho_conduit) g H and E(-P_u) <= V_b(-P_u):
!            all of V_b erupts, the roof drops as a block (collapse_block, COLLAPSE_MODE 1), dP = 0;
!   eruption else, if E(0) > V_d = CH_DIKE_W CH_DIKE_L H (enough magma to fill a dike to the surface): erupts
!            dV_e = E(0) - V_d and dP = 0, or if that is more than V_b(0), dV_e = V_b(p) and dP = p > 0 with
!            E(p) - V_d = V_b(p) (bisection); only the elastic part beta_c V (dP - p) is closed as cells (per column,
!            a broad sag), the rest is the magma expanding;
!   arrest   else: the dike stalls in the crust (not placed as cells: at most V_d), dP = 0.
!   (2026-12-22) The rules apply only in a check step (CH_CHECK_MODE: 0 every step; 1 every CH_CHECK_DT years; 2 with
!   probability dt/CH_CHECK_DT, one draw per step from the chamber's own generator so the sill sequence is unchanged)
!   and to bodies holding at least CH_VMIN of melt (sum f dV, as the old MIN_ERUPT_VOLUME but per body). Otherwise a
!   trigger stalls like an arrest (outcome 4: dP = 0, the magma stays).
!   Melt is taken from every eligible cell of the body in proportion to its f - f_res (share dV_e / V_b), with the
!   same share of the cell's gas; the cell keeps its residue at the temperature of its new melt fraction (mc_temp).
!   The erupted melt leaves the domain (explosive) with its dissolved H2O and CO2 and its gas. The gas that exsolved
!   during the eruption in the magma that stays then escapes from the reservoir: CHRHO keeps it, so the next step
!   sees the escape as a contraction (dV_rho < 0).
!
!  Outputs: CHAMBER_INFO (every body of at least CH_VOUT each step), CHAMBER_EVENTS (each trigger), CHAMBER_STEP (one
!   line per step), CHAMBER_DP (PEX in MPa, big-endian like the other fields, at each write-out).
!   2026-12-22: CHAMBER_INFO adds R2/R1, alpha, t_R (yr), dV_s/V and the melt volume; CHAMBER_STEP adds n_stalled
!   (outcome 4) and whether this step was a check.
!----------------------------------------------------------------------------!
SUBROUTINE init_chamber
USE run
IMPLICIT NONE
INTEGER::cio,cip,cjf,ckx
DOUBLE PRECISION::ct1,ct2,ct3,ct4
CHARACTER(LEN=400)::cline
IF (CHAMBER_MODE/=1) RETURN
IF (MELT_LINEAR/=0) THEN
 WRITE(*,*) 'init_chamber: CHAMBER_MODE 1 needs the table melting curves (MELT_LINEAR 0)'
 STOP 1
END IF
ALLOCATE(PEX(BASE_X,BASE_Y,BASE_Z),CHW(BASE_X,BASE_Y,BASE_Z),CHC(BASE_X,BASE_Y,BASE_Z),CHRHO(BASE_X,BASE_Y,BASE_Z))
ALLOCATE(CHPREV(BASE_X,BASE_Y,BASE_Z),CHNEW(BASE_X,BASE_Y,BASE_Z))
ALLOCATE(CH_LAB(BASE_X,BASE_Y,BASE_Z),CH_SHB(BASE_X,BASE_Y,BASE_Z),CH_FPB(BASE_X,BASE_Z))
ALLOCATE(CHSV(BASE_X,BASE_Y,BASE_Z),CH_HOT(BASE_X,BASE_Y,BASE_Z))
CHSV=0.0; CH_HOT=0
PEX=0.0; CHW=0.0; CHC=0.0; CHRHO=0.0; CHPREV=.FALSE.; CHNEW=.FALSE.; CH_LAB=0; CH_SHB=0; CH_FPB=0; CH_STAMP=0
IF (CH_SOLUB==1) THEN    ! MagmaSat table (see the header)
 OPEN(987695,FILE='VOLATILE_TABLE_2',STATUS='OLD',IOSTAT=cio)
 IF (cio/=0) THEN
  WRITE(*,*) 'init_chamber: SOLUBILITY 1 needs VOLATILE_TABLE_2 (SURFACE_DEV/chamber/volatiles)'
  STOP 1
 END IF
 DO
  READ(987695,'(A)') cline
  IF (cline(1:1)/='#') EXIT
 END DO
 READ(cline,*) VT_NP,VT_NF,VT_NX,VT_P1,VT_DP
 ALLOCATE(VT_H(VT_NX,VT_NF,VT_NP),VT_C(VT_NX,VT_NF,VT_NP),VT_V(VT_NX,VT_NF,VT_NP))
 DO cip=1,VT_NP
  DO cjf=1,VT_NF
   DO ckx=1,VT_NX
    READ(987695,*) ct1,ct2,ct3,ct4,VT_H(ckx,cjf,cip),VT_C(ckx,cjf,cip),VT_V(ckx,cjf,cip)
    IF (ABS(ct1-VT_P1-(cip-1)*VT_DP)>1.0D-3 .OR. ABS(ct2-0.05D0*cjf)>1.0D-3 .OR. &
        ABS(ct3-REAL(ckx-1,8)/REAL(VT_NX-1,8))>1.0D-3) THEN
     WRITE(*,*) 'init_chamber: VOLATILE_TABLE_2 grid not as expected at',cip,cjf,ckx
     STOP 1
    END IF
   END DO
  END DO
 END DO
 CLOSE(987695)
 VT_H=VT_H/100.0D0; VT_C=VT_C/100.0D0; VT_V=VT_V*1.0D-6     ! mass fractions of melt; m3/mol
END IF
OPEN(987691,FILE='CHAMBER_INFO')
WRITE(987691,'(A)') '# step time_yr body ncell V_km3 Vold_km3 Vin_km3 dVrho_km3 Vav_km3 H_m S_km2 L_km Tw_C beta_1/Pa '// &
  'phig w_bulk tau_yr dP0_MPa dP_MPa outcome(0 none 1 eruption 2 arrest 3 caldera) dVe_km3 icen kcen jtop c_bulk '// &
  'dP_linear_MPa R2/R1 alpha tR_yr dVs/V Vmelt_km3 (tau_yr: t_R/(1+eps alpha) with RELAX 1; S, L: roof outline of CALDERA_OUTLINE)'
OPEN(987804,FILE='ERUPTIONS')   ! (2026-12-31) one line per eruption, caldera or external trigger
WRITE(987804,'(A)') '# step time_yr body outcome(1 eruption 3 caldera 5 external trigger) dVe_km3 Vmelt_erupted_km3 '// &
  'V_body_km3 SiO2_melt_wt% H2O_melt_wt% H2O_bulk_wt% T_C f depth_m H2O_out_kg CO2_out_kg (melt-volume weighted '// &
  'over the erupted cells; H2O_melt dissolved at the pre-eruption pressure; depth below the local ground)'
OPEN(987692,FILE='CHAMBER_EVENTS')
WRITE(987692,'(A)') '# step time_yr body outcome(1 eruption 2 arrest 3 caldera) dP_MPa V_km3 Vav_km3 H_m beta_1/Pa '// &
  'Vd_km3 Pu_MPa dPmax_MPa dVe_km3 close_frac dP_after_MPa Tw_C icen kcen E0_km3 Vb_km3 H2O_out_kg CO2_out_kg '// &
  'H2O_escaped_kg CO2_escaped_kg (E0: expelled from dP to 0; out: with the erupted magma; escaped: gas left behind; '// &
  'outcome 4: stalled, not a check step or melt below VMIN; outcome 5: external trigger, ERUPT_RULE 2)'
OPEN(987693,FILE='CHAMBER_STEP')
WRITE(987693,'(A)') '# step time_yr nbody Vmobile_km3 Vmax_km3 dPmax_MPa (largest body: dP_MPa Tw_C tau_yr phig) '// &
  'erupted_km3 n_eruption n_arrest n_caldera H2O_lost_kg CO2_lost_kg n_stalled check(1 yes) n_trigger'
OPEN(987690,FILE='CHAMBER_DP',form='unformatted')
OPEN(987694,FILE='CHAMBER_SETTINGS')
WRITE(987694,'(A)') '# CHAMBER_MODE 1 (chamber.f90, 2026-12-21)'
WRITE(987694,'(A,ES12.4)') 'DP_CRIT (Pa)        ',CH_DP_CRIT
WRITE(987694,'(A,I3)') 'RECHARGE_CAP        ',CH_RCAP   ! (2026-12-25)
IF (CH_RCAP==1) THEN
 OPEN(987715,FILE='CHAMBER_RCAP')
 WRITE(987715,'(A)') '# recharge cap (2026-12-25): step time_yr body dP_uncapped_MPa cap_MPa dP_MPa share_of_sill_pressurizing '// &
    'sill_km3 room_made_km3'
END IF
WRITE(987694,'(A,ES12.4)') 'W0 (mass fraction)  ',CH_W0
WRITE(987694,'(A,ES12.4)') 'BETA_MELT (1/Pa)    ',CH_BETA_MELT
WRITE(987694,'(A,ES12.4)') 'SHEAR (Pa)          ',CH_SHEAR
WRITE(987694,'(A,ES12.4)') 'VISC_A (Pa s)       ',CH_VISC_A
WRITE(987694,'(A,ES12.4)') 'VISC_E (J/mol)      ',CH_VISC_E
WRITE(987694,'(A,I6)')     'SHELL (cells)       ',CH_SHELL
WRITE(987694,'(A,2ES12.4)') 'MU K                ',CH_MU,CH_KSHAPE
WRITE(987694,'(A,I9)') 'CALDERA_OUTLINE     ',CH_OUTLINE   ! (2026-12-28) 0 cell faces, 1 circle, 2 convex hull
WRITE(987694,'(A,I3,ES12.4,I12)') 'ERUPT_RULE TRIG_DT SEED',CH_ERULE,CH_TRIG_DT,CH_TSTATE   ! (2026-12-29)
IF (CH_ERULE==2) THEN   ! (2026-12-29) each fired trigger: the body tapped (0: no body) and what it lost
 OPEN(987723,FILE='CHAMBER_TRIGGERS')
 WRITE(987723,'(A)') '# step time_yr body ncell Vb_km3 (ERUPT_RULE 2: external Poisson trigger; body 0: none to tap)'
END IF
WRITE(987694,'(A,2ES12.4)') 'RHO_ROOF RHO_COND   ',CH_RHO_ROOF,CH_RHO_COND
WRITE(987694,'(A,2ES12.4)') 'DIKE_W DIKE_L (m)   ',CH_DIKE_W,CH_DIKE_L
WRITE(987694,'(A,ES12.4)') 'VOUT (m3)           ',CH_VOUT
WRITE(987694,'(A,ES12.4)') 'C0 (mass fraction)  ',CH_C0
WRITE(987694,'(A,I6)')     'SOLUBILITY          ',CH_SOLUB
WRITE(987694,'(A,ES12.4)') 'RECHARGE_FRAC       ',CH_RFRAC
WRITE(987694,'(A,I6,4ES12.4)') 'RELAX T_VE NU TM R21',CH_RELAX,CH_TVE,CH_NU,CH_TMVE,CH_R21MAX
WRITE(987694,'(A,ES12.4,I6,ES12.4)') 'CHECK_DT MODE VMIN  ',CH_CHECK_DT,CH_CHECK_MODE,CH_VMIN
CLOSE(987694)
END SUBROUTINE init_chamber


!----------------------------------------------------------------------------!
! ch_eq (2026-12-21): gas and dissolved volatiles of one cell at equilibrium (see Volatiles in the header).
!   in: melt fraction, bulk H2O and CO2 (mass fractions of magma), pressure (Pa), temperature (C, CH_SOLUB 0 only)
!   out: gas H2O and CO2 (mass fractions of magma), H2O and CO2 dissolved in the melt (mass fractions of melt),
!        specific volume of the gas (m3/kg)
!----------------------------------------------------------------------------!
SUBROUTINE ch_eq(qe_f,qe_w,qe_c,qe_p,qe_t,qe_gw,qe_gc,qe_hw,qe_hc,qe_vg)
USE run
IMPLICIT NONE
DOUBLE PRECISION,INTENT(IN)::qe_f,qe_w,qe_c,qe_p,qe_t
DOUBLE PRECISION,INTENT(OUT)::qe_gw,qe_gc,qe_hw,qe_hc,qe_vg
DOUBLE PRECISION::qe_pm,qe_tk,qe_s,qe_fe,qe_pk,qe_lo,qe_hi,qe_x,qe_h,qe_cc,qe_v,qe_r
INTEGER::qe_it
DOUBLE PRECISION,PARAMETER::qe_mw=0.0180152D0,qe_mc=0.0440098D0
qe_gw=0.0; qe_gc=0.0; qe_hw=0.0; qe_hc=0.0; qe_vg=1.0
IF (qe_w<=0.0 .AND. qe_c<=0.0) RETURN
qe_fe=MAX(1.0D-6,MIN(1.0D0,qe_f))
IF (CH_SOLUB==0) THEN
 qe_pm=MAX(0.1D0,qe_p/1.0D6)                        ! MPa
 qe_tk=MIN(1473.15D0,MAX(973.15D0,qe_t+273.15D0))   ! Liu et al. 2005 range
 qe_s=((354.94D0*SQRT(qe_pm)+9.623D0*qe_pm-1.5223D0*qe_pm**1.5)/qe_tk+0.0012439D0*qe_pm**1.5)/100.0D0
 qe_gw=MAX(0.0D0,qe_w-qe_fe*qe_s); qe_hw=MIN(qe_s,qe_w/qe_fe)
 qe_vg=8.314D0*(qe_t+273.15D0)/(MAX(1.0D5,qe_p)*qe_mw)
 RETURN
END IF
qe_pk=qe_p/1.0D8                                    ! kbar
IF (qe_c<=0.0) THEN
 qe_x=1.0D0
 CALL ch_tab(qe_pk,qe_fe,qe_x,qe_h,qe_cc,qe_v)
ELSE IF (qe_w<=0.0) THEN
 qe_x=0.0D0
 CALL ch_tab(qe_pk,qe_fe,qe_x,qe_h,qe_cc,qe_v)
ELSE
 qe_lo=0.0D0; qe_hi=1.0D0                           ! R(0) = -w/18 < 0, R(1) = c/44 > 0
 DO qe_it=1,40
  qe_x=0.5D0*(qe_lo+qe_hi)
  CALL ch_tab(qe_pk,qe_fe,qe_x,qe_h,qe_cc,qe_v)
  qe_r=qe_x*(qe_c-qe_fe*qe_cc)/qe_mc-(1.0D0-qe_x)*(qe_w-qe_fe*qe_h)/qe_mw
  IF (qe_r>0.0) THEN
   qe_hi=qe_x
  ELSE
   qe_lo=qe_x
  END IF
 END DO
END IF
qe_gw=qe_w-qe_fe*qe_h; qe_gc=qe_c-qe_fe*qe_cc
IF (qe_gw>0.0 .OR. qe_gc>0.0) THEN                  ! saturated (at the root both have the same sign)
 qe_gw=MAX(0.0D0,qe_gw); qe_gc=MAX(0.0D0,qe_gc)
 qe_hw=qe_h; qe_hc=qe_cc
ELSE                                              ! undersaturated: the melt holds everything
 qe_gw=0.0; qe_gc=0.0
 qe_hw=qe_w/qe_fe; qe_hc=qe_c/qe_fe
END IF
qe_vg=qe_v/(qe_x*qe_mw+(1.0D0-qe_x)*qe_mc)
END SUBROUTINE ch_eq

!----------------------------------------------------------------------------!
! ch_tab (2026-12-21): VOLATILE_TABLE_2 at pressure t_pk (kbar), melt fraction t_f, fluid X t_x: dissolved H2O and CO2
!   (mass fractions of melt) and fluid molar volume (m3/mol); linear in each of the three, clamped to the table
!----------------------------------------------------------------------------!
SUBROUTINE ch_tab(t_pk,t_f,t_x,t_h,t_c,t_v)
USE run
IMPLICIT NONE
DOUBLE PRECISION,INTENT(IN)::t_pk,t_f,t_x
DOUBLE PRECISION,INTENT(OUT)::t_h,t_c,t_v
DOUBLE PRECISION::t_a,t_b,t_d,t_wa,t_wb,t_wd,t_w
INTEGER::t_i,t_j,t_k,t_di,t_dj,t_dk
t_a=MIN(MAX((t_pk-VT_P1)/VT_DP+1.0D0,1.0D0),REAL(VT_NP,8)); t_i=MIN(INT(t_a),VT_NP-1); t_wa=t_a-t_i
t_b=MIN(MAX(t_f/0.05D0,1.0D0),REAL(VT_NF,8)); t_j=MIN(INT(t_b),VT_NF-1); t_wb=t_b-t_j
t_d=MIN(MAX(t_x*(VT_NX-1)+1.0D0,1.0D0),REAL(VT_NX,8)); t_k=MIN(INT(t_d),VT_NX-1); t_wd=t_d-t_k
t_h=0.0; t_c=0.0; t_v=0.0
DO t_di=0,1
 DO t_dj=0,1
  DO t_dk=0,1
   t_w=MERGE(t_wa,1.0D0-t_wa,t_di==1)*MERGE(t_wb,1.0D0-t_wb,t_dj==1)*MERGE(t_wd,1.0D0-t_wd,t_dk==1)
   t_h=t_h+t_w*VT_H(t_k+t_dk,t_j+t_dj,t_i+t_di)
   t_c=t_c+t_w*VT_C(t_k+t_dk,t_j+t_dj,t_i+t_di)
   t_v=t_v+t_w*VT_V(t_k+t_dk,t_j+t_dj,t_i+t_di)
  END DO
 END DO
END DO
END SUBROUTINE ch_tab

!----------------------------------------------------------------------------!
! ch_mix (2026-12-21): mixture density (kg/m3), gas volume fraction and magma compressibility of one cell at pressure
!   m_p (Pa); m_pr: pressure of the MELTS crystal + melt density (LITHO_P), compressed by CH_BETA_MELT above it
!----------------------------------------------------------------------------!
SUBROUTINE ch_mix(m_mat,m_f,m_w,m_c,m_p,m_pr,m_t,m_rho,m_phi,m_beta)
USE run
USE melt_curve, ONLY: mc_rho
IMPLICIT NONE
INTEGER,INTENT(IN)::m_mat
DOUBLE PRECISION,INTENT(IN)::m_f,m_w,m_c,m_p,m_pr,m_t
DOUBLE PRECISION,INTENT(OUT)::m_rho,m_phi,m_beta
DOUBLE PRECISION::m_rc,m_gw,m_gc,m_hw,m_hc,m_vg,m_v,m_v2,m_xg
DOUBLE PRECISION,PARAMETER::m_dp=0.5D6
m_rc=mc_rho(m_mat,MAX(0.0D0,m_pr)/1.0D8,m_f,2700.0D0)
CALL ch_eq(m_f,m_w,m_c,m_p,m_t,m_gw,m_gc,m_hw,m_hc,m_vg)
m_xg=m_gw+m_gc
m_v=m_xg*m_vg+(1.0D0-m_xg)/m_rc*EXP(-CH_BETA_MELT*(m_p-m_pr))
m_rho=1.0D0/m_v
m_phi=m_xg*m_vg/m_v
CALL ch_eq(m_f,m_w,m_c,m_p+m_dp,m_t,m_gw,m_gc,m_hw,m_hc,m_vg)
m_xg=m_gw+m_gc
m_v2=m_xg*m_vg+(1.0D0-m_xg)/m_rc*EXP(-CH_BETA_MELT*(m_p+m_dp-m_pr))
m_beta=MAX(0.0D0,-(m_v2-m_v)/(m_dp*m_v))
END SUBROUTINE ch_mix

!----------------------------------------------------------------------------!
! ch_exp (2026-12-21): a body (e_n cells, e_list) whose overpressure falls from e_hi to e_lo (Pa): volume expelled
!   e_E = sum dV (rho(e_hi)/rho(e_lo) - 1) + beta_c V (e_hi - e_lo) (m3), with the gas exsolving on the way, and
!   e_Vb = sum dV (f - f_res)(1 - phi_g + phi_g/f) at e_lo, the eruptible melt and the gas it carries (m3)
!----------------------------------------------------------------------------!
SUBROUTINE ch_exp(e_n,e_list,e_hi,e_lo,e_E,e_Vb)
USE run
IMPLICIT NONE
INTEGER,INTENT(IN)::e_n,e_list(e_n)
DOUBLE PRECISION,INTENT(IN)::e_hi,e_lo
DOUBLE PRECISION,INTENT(OUT)::e_E,e_Vb
INTEGER::e_m,e_i,e_j,e_k,e_mat
DOUBLE PRECISION::e_dv,e_f,e_fres,e_rh,e_rl,e_ph,e_pl,e_b
DOUBLE PRECISION,ALLOCATABLE::e_af(:),e_arh(:),e_arl(:),e_apl(:)
e_dv=deltaX*deltaY*deltaZ
e_fres=CRITICAL_MELT-0.1D0
e_E=0.0; e_Vb=0.0
! (2026-12-27) OpenMP: the cells' densities and gas fractions (ch_mix, the costly part) in parallel for a large body,
! then the sums in the original cell order with the original expressions, so the results are unchanged
IF (e_n>=256) THEN
 ALLOCATE(e_af(e_n),e_arh(e_n),e_arl(e_n),e_apl(e_n))
!$OMP PARALLEL DO PRIVATE(e_m,e_i,e_j,e_k,e_mat,e_ph,e_b) SCHEDULE(STATIC)
 DO e_m=1,e_n
  e_k=(e_list(e_m)-1)/(BASE_X*BASE_Y)+1; e_j=MOD((e_list(e_m)-1)/BASE_X,BASE_Y)+1; e_i=MOD(e_list(e_m)-1,BASE_X)+1
  e_mat=MaterialSwitch(e_i,e_j,e_k)
  IF (e_mat==2) THEN
   e_af(e_m)=MeltFracDikeN1(e_i,e_j,e_k)
  ELSE
   e_af(e_m)=MeltFracCrockN1(e_i,e_j,e_k)
  END IF
  CALL ch_mix(e_mat,e_af(e_m),CHW(e_i,e_j,e_k),CHC(e_i,e_j,e_k),LITHO_P(e_i,e_j,e_k)+e_hi,LITHO_P(e_i,e_j,e_k), &
    newA(e_i,e_j,e_k),e_arh(e_m),e_ph,e_b)
  CALL ch_mix(e_mat,e_af(e_m),CHW(e_i,e_j,e_k),CHC(e_i,e_j,e_k),LITHO_P(e_i,e_j,e_k)+e_lo,LITHO_P(e_i,e_j,e_k), &
    newA(e_i,e_j,e_k),e_arl(e_m),e_apl(e_m),e_b)
 END DO
!$OMP END PARALLEL DO
 DO e_m=1,e_n
  e_f=e_af(e_m); e_rh=e_arh(e_m); e_rl=e_arl(e_m); e_pl=e_apl(e_m)
  e_E=e_E+e_dv*(e_rh/e_rl-1.0D0)
  IF (e_f>CRITICAL_MELT) e_Vb=e_Vb+e_dv*(e_f-e_fres)*(1.0D0-e_pl+e_pl/e_f)
 END DO
 DEALLOCATE(e_af,e_arh,e_arl,e_apl)
 e_E=e_E+REAL(e_n,8)*e_dv*3.0D0/(4.0D0*CH_SHEAR)*(e_hi-e_lo)
 RETURN
END IF
DO e_m=1,e_n
 e_k=(e_list(e_m)-1)/(BASE_X*BASE_Y)+1; e_j=MOD((e_list(e_m)-1)/BASE_X,BASE_Y)+1; e_i=MOD(e_list(e_m)-1,BASE_X)+1
 e_mat=MaterialSwitch(e_i,e_j,e_k)
 IF (e_mat==2) THEN
  e_f=MeltFracDikeN1(e_i,e_j,e_k)
 ELSE
  e_f=MeltFracCrockN1(e_i,e_j,e_k)
 END IF
 CALL ch_mix(e_mat,e_f,CHW(e_i,e_j,e_k),CHC(e_i,e_j,e_k),LITHO_P(e_i,e_j,e_k)+e_hi,LITHO_P(e_i,e_j,e_k), &
   newA(e_i,e_j,e_k),e_rh,e_ph,e_b)
 CALL ch_mix(e_mat,e_f,CHW(e_i,e_j,e_k),CHC(e_i,e_j,e_k),LITHO_P(e_i,e_j,e_k)+e_lo,LITHO_P(e_i,e_j,e_k), &
   newA(e_i,e_j,e_k),e_rl,e_pl,e_b)
 e_E=e_E+e_dv*(e_rh/e_rl-1.0D0)
 IF (e_f>CRITICAL_MELT) e_Vb=e_Vb+e_dv*(e_f-e_fres)*(1.0D0-e_pl+e_pl/e_f)
END DO
e_E=e_E+REAL(e_n,8)*e_dv*3.0D0/(4.0D0*CH_SHEAR)*(e_hi-e_lo)
END SUBROUTINE ch_exp

!----------------------------------------------------------------------------!
! ch_solve (2026-12-22): overpressure s_p (Pa; in: first guess) of a body (s_n cells, s_list) that stores
!   E(s_p) = E(s_pr) + s_add (m3): E from ch_exp (to 0), increasing in s_p; s_bv = beta V (m3/Pa) for the first steps.
!   Secant on E, kept inside a bracket; bisection when a step leaves it. Bounds -LITHO_P/2 (shallowest cell) and 5 GPa.
!   (2026-12-22) s_lin (m3/Pa): the relaxing shell's share, solved is E(s_p) + s_lin s_p = E(s_pr) + s_add.
!----------------------------------------------------------------------------!
SUBROUTINE ch_solve(s_n,s_list,s_pr,s_add,s_bv,s_lin,s_p)
USE run
IMPLICIT NONE
INTEGER,INTENT(IN)::s_n,s_list(s_n)
DOUBLE PRECISION,INTENT(IN)::s_pr,s_add,s_bv,s_lin
DOUBLE PRECISION,INTENT(INOUT)::s_p
DOUBLE PRECISION::s_tgt,s_e,s_vb,s_lo,s_hi,s_elo,s_ehi,s_pn,s_tol,s_x
INTEGER::s_it,s_m,s_i,s_j,s_k
s_lo=1.0D30
DO s_m=1,s_n
 s_k=(s_list(s_m)-1)/(BASE_X*BASE_Y)+1; s_j=MOD((s_list(s_m)-1)/BASE_X,BASE_Y)+1; s_i=MOD(s_list(s_m)-1,BASE_X)+1
 s_lo=MIN(s_lo,LITHO_P(s_i,s_j,s_k))
END DO
s_lo=-0.5D0*s_lo; s_hi=5.0D9
CALL ch_exp(s_n,s_list,s_pr,0.0D0,s_e,s_vb)
s_tgt=s_e+s_add
s_tol=1.0D-6*REAL(s_n,8)*deltaX*deltaY*deltaZ                  ! 1e-6 of the body volume
CALL ch_exp(s_n,s_list,s_lo,0.0D0,s_elo,s_vb)
CALL ch_exp(s_n,s_list,s_hi,0.0D0,s_ehi,s_vb)
s_elo=s_elo+s_lin*s_lo; s_ehi=s_ehi+s_lin*s_hi
IF (s_tgt<=s_elo) THEN
 s_p=s_lo; RETURN
ELSE IF (s_tgt>=s_ehi) THEN
 s_p=s_hi; RETURN
END IF
s_p=MIN(MAX(s_p,s_lo),s_hi)
CALL ch_exp(s_n,s_list,s_p,0.0D0,s_e,s_vb)
s_e=s_e+s_lin*s_p
DO s_it=1,60
 IF (ABS(s_e-s_tgt)<=s_tol) EXIT
 IF (s_e<s_tgt) THEN
  s_lo=s_p; s_elo=s_e
 ELSE
  s_hi=s_p; s_ehi=s_e
 END IF
 s_x=s_ehi-s_elo
 IF (s_x>0.0) THEN
  s_pn=s_lo+(s_tgt-s_elo)/s_x*(s_hi-s_lo)                    ! secant (regula falsi) in the bracket
 ELSE
  s_pn=s_p+(s_tgt-s_e)/MAX(s_bv+s_lin,1.0D-30)
 END IF
 IF (MOD(s_it,4)==0 .OR. s_pn<=s_lo .OR. s_pn>=s_hi) s_pn=0.5D0*(s_lo+s_hi)   ! bisection now and then
 s_p=s_pn
 CALL ch_exp(s_n,s_list,s_p,0.0D0,s_e,s_vb)
 s_e=s_e+s_lin*s_p
END DO
END SUBROUTINE ch_solve


!----------------------------------------------------------------------------!
! chamber_step (2026-12-21): bodies, overpressure budget and the eruption rules; called by eruption every step.
!   ch_any: some body erupted (cells to close); ch_cal: some eruption was caldera-forming (block collapse)
!----------------------------------------------------------------------------!
SUBROUTINE chamber_step(ch_any,ch_cal)
USE run
USE melt_curve, ONLY: mc_temp,mc_rho,mc_cp,mc_dlat,mc_lavg
IMPLICIT NONE
LOGICAL,INTENT(OUT)::ch_any,ch_cal
INTEGER::ci,cj,ck,cn,cb,cm,cnb,cs,ctop,cd,cdir,cni,cnj,cnk,cq,cmat,cout,cic,ckc,ncol,c_ic,cnn
INTEGER,ALLOCATABLE::c_stack(:),c_cnt(:),c_off(:),c_list(:),c_cols(:)
INTEGER,ALLOCATABLE::c_pn(:),c_po(:),c_mob(:)   ! (2026-12-27) mobile cells per K plane, plane offsets, list
DOUBLE PRECISION::cdv,cdt,cf,cfres,crho,cphi,cbeta,cpk,cfn,ctn,cdf,cq_e,cyr
DOUBLE PRECISION::cV,cVold,c_psum,cVin,cdVr,cVav,cH,c_area,c_perim,cTw,cbm,cphis,cws,cnsh,cbet,ctau,c_dp0,c_dp,ceta,cfrac
DOUBLE PRECISION::c_pu,c_dpmax,cVd,cdVe,cclose,c_dpa,cicen,ckcen,cerupted,cVmob,cVmax,c_dpall
DOUBLE PRECISION::cbig(4)
DOUBLE PRECISION::ccs,cE0,cEu,cVb,cVbu,cVbx,cEp,cVbp,c_dplo,c_lo,c_hi,cgw1,cgc1,chw1,chc1,cgw2,cgc2,chw2,chc2,cvg
DOUBLE PRECISION::c_dplin,cmass,csh,cw_out,cc_out,cw_esc,cc_esc,cwpre,ccpre,cwo,cco,cwe,cce,cwl,ccl
DOUBLE PRECISION::ce_w,ce_si,ce_hw,ce_hb,ce_t,ce_f,ce_z   ! (2026-12-31) ERUPTIONS: sums weighted by erupted melt volume
DOUBLE PRECISION,EXTERNAL::melt_ox
INTEGER::cnerupt,cnarrest,cncal,cit
LOGICAL::ctrig
INTEGER::c_tb,cntrig   ! (2026-12-29) ERUPT_RULE 2: body tapped by an external trigger this step (0 none)
! (2026-12-25) stress S2: body center (cell index of y), tectonic s_xx of the wall shell, wall tension
DOUBLE PRECISION::cjcen,cSx,cnSx,cst_c(3),cst_r1,cst_r2,cst_tb,cst_tr,cst_t,cst_n(3),cst_rb
DOUBLE PRECISION::cst_tr0,cst_dv,cst_lo,cst_hi,cst_dpm,cst_sv   ! (2026-12-26) SHELL_STRESS
! (2026-12-25) recharge cap
DOUBLE PRECISION::c_capdp,c_flo,c_fhi,cfr,cdpt,c_dphi,c_dpunc
! (2026-12-22) Maxwell shell, check steps
INTEGER::cndef,chs,cnh,chh
INTEGER,ALLOCATABLE::chstk(:),c_nh(:)
DOUBLE PRECISION,ALLOCATABLE::c_iT(:),c_cap(:)
LOGICAL::c_chk
DOUBLE PRECISION::cVm,cSVo,cSVn,cr3,calp,ctR,ceps,cex,cslin,cinvT,cVcap,cR1,cyrs
INTEGER,PARAMETER::cdi(6)=(/1,-1,0,0,0,0/),cdj(6)=(/0,0,1,-1,0,0/),cdk(6)=(/0,0,0,0,1,-1/)
DOUBLE PRECISION,PARAMETER::cg=9.81D0,cR=8.314D0

ch_any=.FALSE.; ch_cal=.FALSE.
cdv=deltaX*deltaY*deltaZ
cdt=deltaTime
cyr=REAL(ZZ)*deltaTime/(86400.0D0*365.0D0)
cfres=CRITICAL_MELT-0.1D0
cerupted=0.0; cnerupt=0; cnarrest=0; cncal=0; cwl=0.0; ccl=0.0
cndef=0
cyrs=86400.0D0*365.0D0
! (2026-12-22) is this a check step (rules applied)?
c_chk=.TRUE.
IF (CH_CHECK_MODE==1) c_chk=(MOD(ZZ,MAX(1,NINT(CH_CHECK_DT*cyrs/cdt)))==0)
IF (CH_CHECK_MODE==2) THEN
 CH_RSTATE=MOD(16807_8*CH_RSTATE,2147483647_8)            ! Park-Miller, its own state (ran2 left alone)
 c_chk=(REAL(CH_RSTATE,8)/2147483647.0D0<cdt/(CH_CHECK_DT*cyrs))
END IF
IF (CH_RELAX==1) THEN
 ALLOCATE(chstk(BASE_X*BASE_Y*BASE_Z))
 ! (2026-12-23) shell edge temperature: CH_TVE, or where eta(T)/G = CH_TMVE years (0: the step)
 IF (CH_TVE>0.0) THEN
  CH_TVE_USE=CH_TVE
 ELSE
  cex=CH_SHEAR*MERGE(CH_TMVE*cyrs,cdt,CH_TMVE>0.0)/CH_VISC_A
  CH_TVE_USE=CH_VISC_E/(cR*LOG(MAX(cex,1.0001D0)))-273.15D0
 END IF
END IF

!---- 1. mobile cells and their labels
! (2026-12-27) OpenMP: the cells are marked in parallel (one K plane per thread at a time), counted per plane and
! listed in grid order (c_mob, K, J, I with I fastest, as the loops ran); the flood fill and the cell lists (2) then
! go through c_mob instead of the whole grid, in the same order, so labels and lists are unchanged.
! Original serial loops kept below, commented out.
ALLOCATE(c_pn(BASE_Z),c_po(BASE_Z))
c_pn=0
!$OMP PARALLEL DO PRIVATE(ci,cj,ck,cmat,cf) SCHEDULE(STATIC)
DO ck=1,BASE_Z
 DO cj=1,BASE_Y
  DO ci=1,BASE_X
   CH_LAB(ci,cj,ck)=0
   IF (ck<2 .OR. ck>BASE_Z-1 .OR. cj<2 .OR. cj>BASE_Y-1 .OR. ci<2 .OR. ci>BASE_X-1) CYCLE
   cmat=MaterialSwitch(ci,cj,ck)
   IF (cmat==AIR_MAT .OR. cmat==MANTLE_MAT) CYCLE
   IF (cmat==2) THEN
    cf=MeltFracDikeN1(ci,cj,ck)
   ELSE
    cf=MeltFracCrockN1(ci,cj,ck)
   END IF
   IF (cf>CRITICAL_MELT) THEN
    CH_LAB(ci,cj,ck)=-1
    c_pn(ck)=c_pn(ck)+1
   END IF
  END DO
 END DO
END DO
!$OMP END PARALLEL DO
cn=0
DO ck=1,BASE_Z
 c_po(ck)=cn
 cn=cn+c_pn(ck)
END DO
ALLOCATE(c_mob(MAX(1,cn)))
!$OMP PARALLEL DO PRIVATE(ci,cj,ck,cm) SCHEDULE(STATIC)
DO ck=2,BASE_Z-1
 IF (c_pn(ck)==0) CYCLE
 cm=c_po(ck)
 DO cj=2,BASE_Y-1
  DO ci=2,BASE_X-1
   IF (CH_LAB(ci,cj,ck)==-1) THEN
    cm=cm+1
    c_mob(cm)=ci+BASE_X*(cj-1)+BASE_X*BASE_Y*(ck-1)
   END IF
  END DO
 END DO
END DO
!$OMP END PARALLEL DO
DEALLOCATE(c_pn,c_po)
!CH_LAB=0
!cn=0
!DO ck=2,BASE_Z-1
! DO cj=2,BASE_Y-1
!  DO ci=2,BASE_X-1
!   cmat=MaterialSwitch(ci,cj,ck)
!   IF (cmat==AIR_MAT .OR. cmat==MANTLE_MAT) CYCLE
!   IF (cmat==2) THEN
!    cf=MeltFracDikeN1(ci,cj,ck)
!   ELSE
!    cf=MeltFracCrockN1(ci,cj,ck)
!   END IF
!   IF (cf>CRITICAL_MELT) THEN
!    CH_LAB(ci,cj,ck)=-1
!    cn=cn+1
!   END IF
!  END DO
! END DO
!END DO
cnb=0
IF (cn>0) THEN
 ALLOCATE(c_stack(cn))
 DO cm=1,cn                                  ! (2026-12-27) was DO ck / DO cj / DO ci over the interior
    cq=c_mob(cm)
    ck=(cq-1)/(BASE_X*BASE_Y)+1; cj=MOD((cq-1)/BASE_X,BASE_Y)+1; ci=MOD(cq-1,BASE_X)+1
    IF (CH_LAB(ci,cj,ck)/=-1) CYCLE
    cnb=cnb+1
    CH_LAB(ci,cj,ck)=cnb
    cs=1
    c_stack(1)=ci+BASE_X*(cj-1)+BASE_X*BASE_Y*(ck-1)
    DO WHILE (cs>0)
     cq=c_stack(cs); cs=cs-1
     cnk=(cq-1)/(BASE_X*BASE_Y)+1
     cnj=MOD((cq-1)/BASE_X,BASE_Y)+1
     cni=MOD(cq-1,BASE_X)+1
     DO cdir=1,6
      IF (CH_LAB(cni+cdi(cdir),cnj+cdj(cdir),cnk+cdk(cdir))==-1) THEN
       CH_LAB(cni+cdi(cdir),cnj+cdj(cdir),cnk+cdk(cdir))=cnb
       cs=cs+1
       c_stack(cs)=(cni+cdi(cdir))+BASE_X*(cnj+cdj(cdir)-1)+BASE_X*BASE_Y*(cnk+cdk(cdir)-1)
      END IF
     END DO
    END DO
 END DO
 DEALLOCATE(c_stack)
END IF

!---- 2. cell lists of the bodies (counting sort)
ALLOCATE(c_cnt(MAX(1,cnb)),c_off(MAX(1,cnb)+1),c_list(MAX(1,cn)),c_cols(MAX(1,cn)))
c_cnt=0
DO cm=1,cn                                   ! (2026-12-27) through c_mob (grid order) instead of the whole grid
 cq=c_mob(cm)
 ck=(cq-1)/(BASE_X*BASE_Y)+1; cj=MOD((cq-1)/BASE_X,BASE_Y)+1; ci=MOD(cq-1,BASE_X)+1
 IF (CH_LAB(ci,cj,ck)>0) c_cnt(CH_LAB(ci,cj,ck))=c_cnt(CH_LAB(ci,cj,ck))+1
END DO
c_off(1)=0
DO cb=1,cnb
 c_off(cb+1)=c_off(cb)+c_cnt(cb)
END DO
c_cnt=0
DO cm=1,cn                                   ! (2026-12-27) through c_mob, as above
 cq=c_mob(cm)
 ck=(cq-1)/(BASE_X*BASE_Y)+1; cj=MOD((cq-1)/BASE_X,BASE_Y)+1; ci=MOD(cq-1,BASE_X)+1
 cb=CH_LAB(ci,cj,ck)
 IF (cb>0) THEN
  c_cnt(cb)=c_cnt(cb)+1
  c_list(c_off(cb)+c_cnt(cb))=cq
 END IF
END DO
DEALLOCATE(c_mob)

!---- 2b. (2026-12-23) shells: hot rock split among the bodies by a flood from all of them at once (CH_HOT = owner)
IF (CH_RELAX==1) THEN
 ALLOCATE(c_nh(MAX(1,cnb)),c_iT(MAX(1,cnb)),c_cap(MAX(1,cnb)))
 c_nh=0; c_iT=0.0
 !$OMP PARALLEL DO PRIVATE(ck) SCHEDULE(STATIC)
 DO ck=1,BASE_Z                              ! (2026-12-27) was CH_HOT=0 (serial)
  CH_HOT(:,:,ck)=0
 END DO
 !$OMP END PARALLEL DO
 chs=0
 DO cb=1,cnb                                 ! cap of each body's shell (cells)
  cH=1.0D30
  DO cm=c_off(cb)+1,c_off(cb+1)
   cq=c_list(cm)
   ck=(cq-1)/(BASE_X*BASE_Y)+1; cj=MOD((cq-1)/BASE_X,BASE_Y)+1; ci=MOD(cq-1,BASE_X)+1
   cH=MIN(cH,REAL(JSRF(ci,ck)-cj)*deltaY)
   CH_HOT(ci,cj,ck)=cb
   chs=chs+1; chstk(chs)=cq
  END DO
  cV=REAL(c_cnt(cb),8)*cdv
  cR1=(3.0D0*cV/(4.0D0*3.14159265358979D0))**(1.0D0/3.0D0)
  cVcap=(MAX(cH,0.0D0)+cR1)**3
  IF (CH_R21MAX>0.0) cVcap=MIN(cVcap,(CH_R21MAX*cR1)**3)
  c_cap(cb)=(4.0D0/3.0D0*3.14159265358979D0*cVcap-cV)/cdv
 END DO
 chh=1                                       ! breadth first: nearest body through hot rock takes the cell
 DO WHILE (chh<=chs)
  cq=chstk(chh); chh=chh+1
  cnk=(cq-1)/(BASE_X*BASE_Y)+1; cnj=MOD((cq-1)/BASE_X,BASE_Y)+1; cni=MOD(cq-1,BASE_X)+1
  cb=CH_HOT(cni,cnj,cnk)
  IF (REAL(c_nh(cb),8)>=c_cap(cb)) CYCLE
  DO cdir=1,6
   ci=cni+cdi(cdir); cj=cnj+cdj(cdir); ck=cnk+cdk(cdir)
   IF (ci<2 .OR. ci>BASE_X-1 .OR. cj<2 .OR. cj>BASE_Y-1 .OR. ck<2 .OR. ck>BASE_Z-1) CYCLE
   IF (CH_HOT(ci,cj,ck)/=0 .OR. CH_LAB(ci,cj,ck)/=0) CYCLE
   cmat=MaterialSwitch(ci,cj,ck)
   IF (cmat==AIR_MAT .OR. cmat==MANTLE_MAT .OR. newA(ci,cj,ck)<CH_TVE_USE) CYCLE
   IF (REAL(c_nh(cb),8)>=c_cap(cb)) EXIT
   CH_HOT(ci,cj,ck)=cb
   c_nh(cb)=c_nh(cb)+1; c_iT(cb)=c_iT(cb)+1.0D0/(newA(ci,cj,ck)+273.15D0)
   chs=chs+1; chstk(chs)=ci+BASE_X*(cj-1)+BASE_X*BASE_Y*(ck-1)
  END DO
 END DO
END IF

cVmob=0.0; cVmax=0.0; c_dpall=-1.0D30; cbig=0.0
! (2026-12-29) ERUPT_RULE 2: one Poisson draw per step (its own generator); a fired trigger taps the body with the
! most cells
c_tb=0; cntrig=0
IF (CH_ERULE==2) THEN
 CH_TSTATE=MOD(16807_8*CH_TSTATE,2147483647_8)
 IF (REAL(CH_TSTATE,8)/2147483647.0D0<cdt/(CH_TRIG_DT*cyrs)) THEN
  cntrig=1; CH_NTRIG=CH_NTRIG+1
  cnn=0
  DO cb=1,cnb
   IF (c_off(cb+1)-c_off(cb)>cnn) THEN
    cnn=c_off(cb+1)-c_off(cb); c_tb=cb
   END IF
  END DO
  IF (c_tb==0) WRITE(987723,'(I8,F12.1,I6,I8,ES12.4)') ZZ,cyr,0,0,0.0D0
 END IF
END IF
!---- 3. each body: budget and rules
IF (STRESS_MODE==1) CALL st_bodies_begin(cnb)   ! (2026-12-25) this step's bodies as stress sources
DO cb=1,cnb
 cV=0.0; cVold=0.0; c_psum=0.0; cVin=0.0; cdVr=0.0; cVav=0.0; cH=1.0D30; cbm=0.0; cphis=0.0; cws=0.0; ccs=0.0
 cVm=0.0; cSVo=0.0
 cicen=0.0; ckcen=0.0; ctop=0
 cjcen=0.0; cSx=0.0; cnSx=0.0   ! (2026-12-25) stress S2
 CH_STAMP=CH_STAMP+1
 ncol=0; cTw=0.0; cnsh=0.0
 DO cm=c_off(cb)+1,c_off(cb+1)
  cq=c_list(cm)
  ck=(cq-1)/(BASE_X*BASE_Y)+1; cj=MOD((cq-1)/BASE_X,BASE_Y)+1; ci=MOD(cq-1,BASE_X)+1
  cmat=MaterialSwitch(ci,cj,ck)
  IF (cmat==2) THEN
   cf=MeltFracDikeN1(ci,cj,ck)
  ELSE
   cf=MeltFracCrockN1(ci,cj,ck)
  END IF
  cV=cV+cdv
  cicen=cicen+REAL(ci); ckcen=ckcen+REAL(ck)
  cjcen=cjcen+REAL(cj)
  IF (cj>ctop) ctop=cj
  cH=MIN(cH,REAL(JSRF(ci,ck)-cj)*deltaY)
  CALL ch_mix(cmat,cf,CHW(ci,cj,ck),CHC(ci,cj,ck),LITHO_P(ci,cj,ck)+PEX(ci,cj,ck),LITHO_P(ci,cj,ck),newA(ci,cj,ck), &
    crho,cphi,cbeta)
  cbm=cbm+cbeta*cdv; cphis=cphis+cphi*cdv; cws=cws+CHW(ci,cj,ck)*cdv; ccs=ccs+CHC(ci,cj,ck)*cdv
  IF (CHPREV(ci,cj,ck) .AND. .NOT. CHNEW(ci,cj,ck)) THEN
   cVold=cVold+cdv
   c_psum=c_psum+PEX(ci,cj,ck)*cdv
   IF (CH_RELAX==1) cSVo=cSVo+CHSV(ci,cj,ck)*cdv
   IF (CHRHO(ci,cj,ck)>0.0) cdVr=cdVr+cdv*(CHRHO(ci,cj,ck)/crho-1.0D0)
  END IF
  IF (CHNEW(ci,cj,ck)) cVin=cVin+cdv
  IF (cf>CRITICAL_MELT) cVav=cVav+(cf-cfres)*cdv
  cVm=cVm+cf*cdv
  IF (CH_FPB(ci,ck)/=CH_STAMP) THEN          ! footprint column
   CH_FPB(ci,ck)=CH_STAMP
   ncol=ncol+1
   c_cols(ncol)=ci+BASE_X*(ck-1)
  END IF
  DO cdir=1,6                                ! wall shell
   DO cd=1,CH_SHELL
    cni=ci+cd*cdi(cdir); cnj=cj+cd*cdj(cdir); cnk=ck+cd*cdk(cdir)
    IF (cni<1 .OR. cni>BASE_X .OR. cnj<1 .OR. cnj>BASE_Y .OR. cnk<1 .OR. cnk>BASE_Z) EXIT
    IF (CH_LAB(cni,cnj,cnk)/=0) CYCLE
    IF (MaterialSwitch(cni,cnj,cnk)==AIR_MAT) EXIT
    IF (CH_SHB(cni,cnj,cnk)==CH_STAMP) CYCLE
    CH_SHB(cni,cnj,cnk)=CH_STAMP
    cTw=cTw+newA(cni,cnj,cnk); cnsh=cnsh+1.0
    IF (STRESS_MODE==1) THEN   ! (2026-12-25) tectonic stress of the wall rock
     cSx=cSx+SIGT(cni,cnj,cnk); cnSx=cnSx+1.0D0
    END IF
   END DO
  END DO
 END DO
 cicen=cicen/REAL(c_cnt(cb)); ckcen=ckcen/REAL(c_cnt(cb))
 cjcen=cjcen/REAL(c_cnt(cb))
 IF (cnSx>0.0D0) cSx=cSx/cnSx
 c_area=REAL(ncol)*deltaX*deltaZ
 c_perim=0.0
 DO c_ic=1,ncol
  ci=MOD(c_cols(c_ic)-1,BASE_X)+1; ck=(c_cols(c_ic)-1)/BASE_X+1
  cnn=0
  IF (CH_FPB(MAX(1,ci-1),ck)/=CH_STAMP .OR. ci==1) c_perim=c_perim+deltaZ
  IF (CH_FPB(MIN(BASE_X,ci+1),ck)/=CH_STAMP .OR. ci==BASE_X) c_perim=c_perim+deltaZ
  IF (CH_FPB(ci,MAX(1,ck-1))/=CH_STAMP .OR. ck==1) c_perim=c_perim+deltaX
  IF (CH_FPB(ci,MIN(BASE_Z,ck+1))/=CH_STAMP .OR. ck==BASE_Z) c_perim=c_perim+deltaX
 END DO
 ! (2026-12-28) CALDERA_OUTLINE: the ring fault follows a smooth outline, not the cell faces of the footprint
 IF (CH_OUTLINE==1) THEN
  c_perim=2.0D0*SQRT(3.14159265358979D0*c_area)
 ELSE IF (CH_OUTLINE==2) THEN
  CALL ch_hull(ncol,c_cols,c_area,c_perim)
 END IF
 IF (cnsh>0.0) THEN
  cTw=cTw/cnsh
 ELSE
  cTw=0.0
  DO cm=c_off(cb)+1,c_off(cb+1)
   cq=c_list(cm)
   ck=(cq-1)/(BASE_X*BASE_Y)+1; cj=MOD((cq-1)/BASE_X,BASE_Y)+1; ci=MOD(cq-1,BASE_X)+1
   cTw=cTw+newA(ci,cj,ck)
  END DO
  cTw=cTw/REAL(c_cnt(cb))
 END IF
 cbet=cbm/cV+3.0D0/(4.0D0*CH_SHEAR)
 ceta=CH_VISC_A*EXP(MIN(600.0D0,CH_VISC_E/(cR*(cTw+273.15D0))))
 ctau=cbet*ceta
 IF (cVold>0.0) THEN
  c_dp0=c_psum/cVold
 ELSE
  c_dp0=0.0
  cVin=0.0          ! a new body: a sill in solid rock made its own room
 END IF
 ! dP/dt = S/(beta V) - dP/tau over the step: the body's own volume change comes gradually, so it relaxes as it builds,
 ! (1-exp(-x))/x of it is left (x = dt/tau; 1 for cold walls, tau/dt for hot ones); a sill arrives at once, in full
 cr3=1.0D0; calp=0.0; ctR=0.0; cSVn=0.0
 IF (CH_RELAX==0) THEN
 cfrac=cdt/ctau
 IF (cfrac>1.0D-6) THEN
  cfrac=(1.0D0-EXP(-cfrac))/cfrac
 ELSE
  cfrac=1.0D0
 END IF
 c_dplin=c_dp0*EXP(-cdt/ctau)+(CH_RFRAC*cVin+cfrac*cdVr)/(cbet*cV)      ! linear: first guess, written out
 c_dp=c_dplin
 IF (cVold>0.0 .AND. (c_dp0/=0.0 .OR. cVin>0.0 .OR. cdVr/=0.0)) &
   CALL ch_solve(c_cnt(cb),c_list(c_off(cb)+1:c_off(cb+1)),c_dp0*EXP(-cdt/ctau),CH_RFRAC*cVin+cfrac*cdVr,cbet*cV,0.0D0,c_dp)
 ELSE
 ! (2026-12-22) Maxwell shell (header); 2026-12-23: this body's share of the hot rock from the flood (2b)
 cnh=c_nh(cb); cinvT=c_iT(cb)
 cr3=1.0D0+REAL(cnh,8)*cdv/cV
 ceps=3.0D0/(4.0D0*CH_SHEAR)/cbet
 IF (cnh>0) THEN
  calp=3.0D0*(1.0D0-CH_NU)/(1.0D0+CH_NU)*(cr3-1.0D0)
  ceta=CH_VISC_A*EXP(MIN(600.0D0,CH_VISC_E/cR*cinvT/REAL(cnh,8)))
  ctR=3.0D0*ceta*(1.0D0-CH_NU)/(CH_SHEAR*(1.0D0+CH_NU))*cr3
  cex=EXP(-cdt/ctR)
  ctau=ctR/(1.0D0+ceps*calp)
 ELSE
  cex=1.0D0; ctau=1.0D30
 END IF
 IF (cVold<=0.0) cSVo=0.0
 cslin=calp*3.0D0/(4.0D0*CH_SHEAR)*cV*(1.0D0-cex)
 c_dplin=(cbet*cV*c_dp0+CH_RFRAC*cVin+cdVr+cSVo*(1.0D0-cex))/(cbet*cV+cslin)   ! linear: first guess, written out
 c_dp=c_dplin
 IF (cVold>0.0 .AND. (c_dp0/=0.0 .OR. cVin>0.0 .OR. cdVr/=0.0 .OR. cSVo/=0.0)) &
   CALL ch_solve(c_cnt(cb),c_list(c_off(cb)+1:c_off(cb+1)),c_dp0,CH_RFRAC*cVin+cdVr+cSVo*(1.0D0-cex),cbet*cV,cslin,c_dp)
 IF (cVold<=0.0) c_dp=0.0
 cSVn=cSVo*cex+calp*3.0D0/(4.0D0*CH_SHEAR)*cV*(1.0D0-cex)*c_dp
 END IF

 !---- (2026-12-25) recharge cap: a sill raises dP at most to the failure overpressure. In nature the wall fails
 ! while the sill is still arriving, so the rest of the sill opens its own room (as a sill in solid rock does) instead
 ! of pressurizing the body; without the cap a large sill joining a small body gave 100-1700 MPa, which the shell then
 ! stored (dV_s) and squeezed back for several steps. The share of the sill that pressurizes is found by bisection
 ! (dP rises with it); dP ends at or just above the cap, so the body triggers this step.
 IF (CH_RCAP==1 .AND. cVin>0.0 .AND. cVold>0.0) THEN
  c_capdp=CH_DP_CRIT
  IF (TRIGGER_MODE==1) THEN   ! the dP at which dP/2 + remote wall tension = TENSILE_STRENGTH
   cst_c=(/(cicen-0.5D0)*deltaX,(cjcen-0.5D0)*deltaY,(ckcen-0.5D0)*deltaZ/)
   cst_r1=(3.0D0*cV/(4.0D0*3.14159265358979D0))**(1.0D0/3.0D0)
   cst_r2=cst_r1*cr3**(1.0D0/3.0D0)
   cst_rb=0.0D0
   DO cm=c_off(cb)+1,c_off(cb+1)
    cq=c_list(cm)
    ck=(cq-1)/(BASE_X*BASE_Y)+1; cj=MOD((cq-1)/BASE_X,BASE_Y)+1; ci=MOD(cq-1,BASE_X)+1
    cst_rb=MAX(cst_rb,((REAL(ci,8)-cicen)*deltaX)**2+((REAL(cj,8)-cjcen)*deltaY)**2+((REAL(ck,8)-ckcen)*deltaZ)**2)
   END DO
   cst_rb=SQRT(cst_rb)+0.5D0*MAX(deltaX,deltaY,deltaZ)
   CALL st_wall(cst_c,cst_r1,cst_r2,cst_rb,0.0D0,cSx,0.0D0,0.0D0,cst_tb,cst_tr,cst_t,cst_n)
   c_capdp=MAX(0.0D0,2.0D0*(ST_TS-cst_tr))
   ! (2026-12-26) SHELL_STRESS 1 with a shell: the wall tension at R1 or R2 (st_shell_t) with this step's shell
   ! volume at that dP, dV_s = SV_old e + alpha beta_c V (1 - e) dP; the lowest dP that reaches TENSILE_STRENGTH,
   ! by bisection (dP up to 1 GPa); tension and dP need not rise together, so the cap is the first crossing found
   IF (ST_SHELL==1 .AND. calp>0.0D0) THEN
    cst_tr0=cst_tr
    cst_lo=0.0D0; cst_hi=1.0D9
    cst_sv=cSVo*cex+calp*3.0D0/(4.0D0*CH_SHEAR)*cV*(1.0D0-cex)*cst_hi
    CALL st_shell_t(cst_r1,cst_r2,cst_hi,cst_sv,calp,cst_tr0,cst_tb,cst_tr)
    IF (cst_tb+cst_tr<ST_TS) THEN
     c_capdp=1.0D30
    ELSE
     DO cit=1,40
      cst_dpm=0.5D0*(cst_lo+cst_hi)
      cst_sv=cSVo*cex+calp*3.0D0/(4.0D0*CH_SHEAR)*cV*(1.0D0-cex)*cst_dpm
      CALL st_shell_t(cst_r1,cst_r2,cst_dpm,cst_sv,calp,cst_tr0,cst_tb,cst_tr)
      IF (cst_tb+cst_tr>=ST_TS) THEN
       cst_hi=cst_dpm
      ELSE
       cst_lo=cst_dpm
      END IF
     END DO
     c_capdp=cst_hi
    END IF
   END IF
  END IF
  IF (c_dp>c_capdp) THEN
   c_dpunc=c_dp; c_dphi=c_dp; c_flo=0.0D0; c_fhi=1.0D0
   DO cit=0,30
    IF (cit==0) THEN
     cfr=0.0D0
    ELSE
     cfr=0.5D0*(c_flo+c_fhi)
    END IF
    IF (CH_RELAX==0) THEN
     cdpt=c_dp0*EXP(-cdt/ctau)+(CH_RFRAC*cfr*cVin+cfrac*cdVr)/(cbet*cV)
     CALL ch_solve(c_cnt(cb),c_list(c_off(cb)+1:c_off(cb+1)),c_dp0*EXP(-cdt/ctau),CH_RFRAC*cfr*cVin+cfrac*cdVr, &
       cbet*cV,0.0D0,cdpt)
    ELSE
     cdpt=(cbet*cV*c_dp0+CH_RFRAC*cfr*cVin+cdVr+cSVo*(1.0D0-cex))/(cbet*cV+cslin)
     CALL ch_solve(c_cnt(cb),c_list(c_off(cb)+1:c_off(cb+1)),c_dp0,CH_RFRAC*cfr*cVin+cdVr+cSVo*(1.0D0-cex), &
       cbet*cV,cslin,cdpt)
    END IF
    IF (cit==0) THEN
     IF (cdpt>=c_capdp) THEN   ! already above the cap without the sill: not the sill's doing, keep none of it
      c_fhi=0.0D0; c_dphi=cdpt
      EXIT
     END IF
     CYCLE
    END IF
    IF (cdpt>=c_capdp) THEN
     c_fhi=cfr; c_dphi=cdpt
    ELSE
     c_flo=cfr
    END IF
   END DO
   c_dp=c_dphi
   IF (CH_RELAX==1) cSVn=cSVo*cex+calp*3.0D0/(4.0D0*CH_SHEAR)*cV*(1.0D0-cex)*c_dp
   WRITE(987715,'(I8,F12.1,I6,3F12.4,F9.5,2ES12.4)') ZZ,cyr,cb,c_dpunc/1.0D6,c_capdp/1.0D6,c_dp/1.0D6,c_fhi, &
     cVin/1.0D9,(1.0D0-c_fhi)*cVin/1.0D9
  END IF
 END IF

 !---- rules (2026-12-21: E and V_b with exsolution during the eruption, ch_exp; see the header)
 cout=0; cdVe=0.0; cVd=CH_DIKE_W*CH_DIKE_L*MAX(0.0D0,cH); cclose=0.0; c_pu=0.0; c_dpmax=0.0; c_dpa=c_dp
 cE0=0.0; cVb=0.0; cVbx=0.0; c_dplo=0.0; cwo=0.0; cco=0.0; cwe=0.0; cce=0.0
 ctrig=(c_dp>=CH_DP_CRIT .AND. cVav>0.0)
 IF (STRESS_MODE==1) THEN   ! (2026-12-25) S2: wall tension from the body's dP, the tectonic stress and the other bodies
  cst_c=(/(cicen-0.5D0)*deltaX,(cjcen-0.5D0)*deltaY,(ckcen-0.5D0)*deltaZ/)
  cst_r1=(3.0D0*cV/(4.0D0*3.14159265358979D0))**(1.0D0/3.0D0)
  cst_r2=cst_r1*cr3**(1.0D0/3.0D0)
  cst_rb=0.0D0                                    ! extent radius: farthest cell center + half a cell (guard)
  DO cm=c_off(cb)+1,c_off(cb+1)
   cq=c_list(cm)
   ck=(cq-1)/(BASE_X*BASE_Y)+1; cj=MOD((cq-1)/BASE_X,BASE_Y)+1; ci=MOD(cq-1,BASE_X)+1
   cst_rb=MAX(cst_rb,((REAL(ci,8)-cicen)*deltaX)**2+((REAL(cj,8)-cjcen)*deltaY)**2+((REAL(ck,8)-ckcen)*deltaZ)**2)
  END DO
  cst_rb=SQRT(cst_rb)+0.5D0*MAX(deltaX,deltaY,deltaZ)
  CALL st_wall(cst_c,cst_r1,cst_r2,cst_rb,c_dp,cSx,cSVn,calp,cst_tb,cst_tr,cst_t,cst_n)   ! (2026-12-26) + shell
  ! (2026-12-25) the magma must also push: a wall failed by remote stress alone (dP <= 0) opens no dike
  IF (TRIGGER_MODE==1) ctrig=(cst_t>=ST_TS .AND. c_dp>0.0 .AND. cVav>0.0)
 END IF
 IF (ctrig .AND. (.NOT. c_chk .OR. cVm<CH_VMIN)) THEN   ! (2026-12-22) not a check step, or too little melt: stalls
  cout=4; c_dpa=0.0
 ELSE IF (ctrig .AND. CH_ERULE/=1) THEN   ! (2026-12-29) ERUPT_RULE 0 / 2: no magma out by overpressure, the dike arrests
  cout=2; cdVe=0.0; c_dpa=0.0
 ELSE IF (ctrig) THEN
  c_pu=0.5D0*CH_MU*CH_KSHAPE*CH_RHO_ROOF*cg*cH**2*c_perim/MAX(c_area,1.0D0)
  c_dpmax=(CH_RHO_ROOF-CH_RHO_COND)*cg*cH
  CALL ch_exp(c_cnt(cb),c_list(c_off(cb)+1:c_off(cb+1)),c_dp,0.0D0,cE0,cVb)
  cEu=1.0D30; cVbu=0.0
  IF (c_pu<=c_dpmax) CALL ch_exp(c_cnt(cb),c_list(c_off(cb)+1:c_off(cb+1)),c_dp,-c_pu,cEu,cVbu)
  IF (c_pu<=c_dpmax .AND. cEu<=cVbu) THEN
   cout=3; cVbx=cVbu; cdVe=cVbu; c_dplo=-c_pu; cclose=1.0D0; c_dpa=0.0
  ELSE IF (cE0>cVd) THEN
   cout=1; c_dplo=0.0; cVbx=cVb
   IF (cE0-cVd<=cVb) THEN
    cdVe=cE0-cVd
   ELSE                                      ! too little eruptible magma to relieve all of dP: stop at c_dplo
    c_lo=0.0D0; c_hi=c_dp
    DO cit=1,30
     c_dplo=0.5D0*(c_lo+c_hi)
     CALL ch_exp(c_cnt(cb),c_list(c_off(cb)+1:c_off(cb+1)),c_dp,c_dplo,cEp,cVbp)
     IF (cEp-cVd>cVbp) THEN
      c_lo=c_dplo
     ELSE
      c_hi=c_dplo
     END IF
    END DO
    c_dplo=c_hi
    CALL ch_exp(c_cnt(cb),c_list(c_off(cb)+1:c_off(cb+1)),c_dp,c_dplo,cEp,cVbx)
    cdVe=cVbx
   END IF
   c_dpa=c_dplo
   ! cells closed: the chamber's elastic shrinkage over the melt taken (dV_e/V_b of V_av)
   cclose=MIN(1.0D0,cV*3.0D0/(4.0D0*CH_SHEAR)*(c_dp-c_dplo)/MAX(1.0D0,cdVe/MAX(cVbx,1.0D0)*cVav))
  ELSE
   cout=2; cdVe=0.0; c_dpa=0.0
  END IF
 END IF
 ! (2026-12-29) ERUPT_RULE 2: the tapped body loses all its eruptible melt (V_b with dP going to 0), whatever its
 ! overpressure and whatever its own failure did above; the space closes column by column (ERUPT_COLLAPSE), dP = 0
 IF (cb==c_tb) THEN
  CALL ch_exp(c_cnt(cb),c_list(c_off(cb)+1:c_off(cb+1)),c_dp,0.0D0,cE0,cVb)
  WRITE(987723,'(I8,F12.1,I6,I8,ES12.4)') ZZ,cyr,cb,c_cnt(cb),cVb/1.0D9
  IF (cVb>0.0) THEN
   cout=5; cVbx=cVb; cdVe=cVb; c_dplo=0.0; c_dpa=0.0; cclose=1.0D0
  END IF
 END IF
 IF (cout==2) cnarrest=cnarrest+1
 IF (cout==4) cndef=cndef+1
 IF (cout==1 .OR. cout==3 .OR. cout==5) THEN
  IF (cout==1) cnerupt=cnerupt+1
  IF (cout==3) THEN
   cncal=cncal+1
   ch_cal=.TRUE.
  END IF
  ch_any=.TRUE.
  cerupted=cerupted+cdVe
  cq_e=MIN(1.0D0,cdVe/MAX(cVbx,1.0D0))      ! share of each cell's eruptible melt (and of its gas)
  ce_w=0.0; ce_si=0.0; ce_hw=0.0; ce_hb=0.0; ce_t=0.0; ce_f=0.0; ce_z=0.0
  DO cm=c_off(cb)+1,c_off(cb+1)
   cq=c_list(cm)
   ck=(cq-1)/(BASE_X*BASE_Y)+1; cj=MOD((cq-1)/BASE_X,BASE_Y)+1; ci=MOD(cq-1,BASE_X)+1
   cmat=MaterialSwitch(ci,cj,ck)
   IF (cmat==2) THEN
    cf=MeltFracDikeN1(ci,cj,ck)
   ELSE
    cf=MeltFracCrockN1(ci,cj,ck)
   END IF
   IF (cf<=CRITICAL_MELT) CYCLE
   cdf=cq_e*(cf-cfres)
   cfn=cf-cdf
   ! volatiles (2026-12-21): the erupted melt takes its dissolved H2O and CO2 and its share of the gas at the final
   ! pressure; the gas exsolved during the eruption in the magma that stays escapes afterwards
   CALL ch_eq(cf,CHW(ci,cj,ck),CHC(ci,cj,ck),LITHO_P(ci,cj,ck)+c_dp,newA(ci,cj,ck),cgw1,cgc1,chw1,chc1,cvg)
   CALL ch_eq(cf,CHW(ci,cj,ck),CHC(ci,cj,ck),LITHO_P(ci,cj,ck)+c_dplo,newA(ci,cj,ck),cgw2,cgc2,chw2,chc2,cvg)
   ! (2026-12-31) ERUPTIONS: the erupted melt (before this cell is changed below), weighted by its volume cdf*cdv:
   ! melt SiO2 from the MELTS tables, dissolved H2O at the pre-eruption pressure, bulk H2O, T, f and depth
   ce_w=ce_w+cdf*cdv
   ce_si=ce_si+cdf*cdv*melt_ox(cmat,1,LITHO_P(ci,cj,ck)/1.0D8,cf)
   ce_hw=ce_hw+cdf*cdv*chw1
   ce_hb=ce_hb+cdf*cdv*CHW(ci,cj,ck)
   ce_t=ce_t+cdf*cdv*newA(ci,cj,ck)
   ce_f=ce_f+cdf*cdv*cf
   ce_z=ce_z+cdf*cdv*(DBLE(JSRF(ci,ck)-cj)+0.5D0)*deltaY
   csh=cdf/cf
   cw_out=cdf*chw2+csh*cgw2; cc_out=cdf*chc2+csh*cgc2
   cw_esc=(1.0D0-csh)*MAX(0.0D0,cgw2-cgw1); cc_esc=(1.0D0-csh)*MAX(0.0D0,cgc2-cgc1)
   cwpre=MAX(0.0D0,CHW(ci,cj,ck)-cw_out); ccpre=MAX(0.0D0,CHC(ci,cj,ck)-cc_out)
   cmass=density(ci,cj,ck)*cdv
   cwo=cwo+cmass*(CHW(ci,cj,ck)-cwpre); cco=cco+cmass*(CHC(ci,cj,ck)-ccpre)
   cwe=cwe+cmass*MIN(cwpre,cw_esc); cce=cce+cmass*MIN(ccpre,cc_esc)
   cpk=LITHO_P(ci,cj,ck)/1.0D8
   ctn=mc_temp(cmat,cpk,cfn)
   ERUPT_CELLS=ERUPT_CELLS+1.0
   ERUPT_REMOVED_MELT=ERUPT_REMOVED_MELT+cdf*cdv
   IF (cmat==2) THEN
    ERUPT_REMOVED_HEAT=ERUPT_REMOVED_HEAT+density(ci,cj,ck)*cdv*(cp(ci,cj,ck)*(newA(ci,cj,ck)-ctn) &
       +mc_dlat(cmat,cpk,cf,cfn,Latentdike))
    ERUPT_MELT_ENTHALPY=ERUPT_MELT_ENTHALPY+mc_rho(cmat,cpk,1.0D0,rho_melt_basalt)*cdf*cdv*(mc_cp(cmat,cpk,1.0D0, &
       newA(ci,cj,ck),cp_melt_basalt)*newA(ci,cj,ck)+mc_lavg(cmat,cpk,cf,cfn,Latentdike))
    MeltFracDikeN1(ci,cj,ck)=cfn; MeltFracDikeN2(ci,cj,ck)=cfn; MeltFracDikeN3(ci,cj,ck)=cfn
   ELSE
    ERUPT_REMOVED_HEAT=ERUPT_REMOVED_HEAT+density(ci,cj,ck)*cdv*(cp(ci,cj,ck)*(newA(ci,cj,ck)-ctn) &
       +mc_dlat(cmat,cpk,cf,cfn,LatentCrock))
    ERUPT_MELT_ENTHALPY=ERUPT_MELT_ENTHALPY+mc_rho(cmat,cpk,1.0D0,rho_melt_basalt)*cdf*cdv*(mc_cp(cmat,cpk,1.0D0, &
       newA(ci,cj,ck),cp_melt_basalt)*newA(ci,cj,ck)+mc_lavg(cmat,cpk,cf,cfn,LatentCrock))
    MeltFracCrockN1(ci,cj,ck)=cfn; MeltFracCrockN2(ci,cj,ck)=cfn; MeltFracCrockN3(ci,cj,ck)=cfn
   END IF
   newA(ci,cj,ck)=ctn; oldA(ci,cj,ck)=ctn; Temp(ci,cj,ck)=ctn
   CALL ch_mix(cmat,cfn,cwpre,ccpre,LITHO_P(ci,cj,ck)+c_dpa,LITHO_P(ci,cj,ck),ctn,crho,cphi,cbeta)
   CHRHO(ci,cj,ck)=crho                      ! with the gas that then escapes: next step's dV_rho sees it go
   CHW(ci,cj,ck)=MAX(0.0D0,cwpre-cw_esc); CHC(ci,cj,ck)=MAX(0.0D0,ccpre-cc_esc)
   IF (ERUPT_CLOSE .AND. cclose>0.0) THEN
    ERUPT_MARK(ci,cj,ck)=.TRUE.
    ERUPT_COLLAPSE(ci,ck)=ERUPT_COLLAPSE(ci,ck)+cclose*cdf*deltaY
   END IF
  END DO
 END IF
 IF ((cout==1 .OR. cout==3 .OR. cout==5) .AND. ce_w>0.0) THEN   ! (2026-12-31) one line per eruption
  WRITE(987804,'(I8,F12.1,I6,I3,3ES12.4,2F8.3,F8.3,F8.1,F7.3,F9.1,2ES12.4)') ZZ,cyr,cb,cout,cdVe/1.0D9,ce_w/1.0D9, &
    cV/1.0D9,ce_si/ce_w,100.0D0*ce_hw/ce_w,100.0D0*ce_hb/ce_w,ce_t/ce_w,ce_f/ce_w,ce_z/ce_w,cwo,cco
 END IF
 cwl=cwl+cwo+cwe; ccl=ccl+cco+cce
 IF (ctrig .OR. cout==5) WRITE(987692,'(I8,F12.1,I6,I3,3ES12.4,F9.1,ES11.3,4ES12.4,F7.3,ES12.4,F8.1,2F7.1,6ES12.4)') ZZ,cyr,cb,cout, &
   c_dp/1.0D6,cV/1.0D9,cVav/1.0D9,cH,cbet,cVd/1.0D9,c_pu/1.0D6,c_dpmax/1.0D6,cdVe/1.0D9,cclose,c_dpa/1.0D6,cTw,cicen, &
   ckcen,cE0/1.0D9,cVbx/1.0D9,cwo,cco,cwe,cce

 IF (STRESS_MODE==1) THEN   ! (2026-12-25) S2: the body as a stress source after this step's rules
  ! (2026-12-26) SHELL_STRESS 1: the source outside R2 is the volume change at R2 (the shell's compression left out,
  ! PyLith V2); 0: the cavity volume change dV_c as before
  cst_dv=3.0D0/(4.0D0*CH_SHEAR)*cV*c_dpa+cSVn
  IF (ST_SHELL==1) cst_dv=3.0D0/(4.0D0*CH_SHEAR)*cV*c_dpa+cSVn*(1.0D0+CH_NU)/(3.0D0*(1.0D0-CH_NU))
  CALL st_body_set(cb,cst_c,cst_r1,cst_r2,cst_rb,cst_dv)
  ! (2026-12-25) a wall failure (any trigger) releases the tectonic stress of the wall rock: the dike (erupted, arrested
  ! or stalled) opens across the rock and takes up its strain, as diking accommodates extension. Same wall cells as
  ! T_w and the wall s_xx (CH_SHELL cells along the 6 axes from each body cell). Without it, stiff walls under
  ! tectonic stress failed again every step.
  IF (ctrig) THEN
   DO cm=c_off(cb)+1,c_off(cb+1)
    cq=c_list(cm)
    ck=(cq-1)/(BASE_X*BASE_Y)+1; cj=MOD((cq-1)/BASE_X,BASE_Y)+1; ci=MOD(cq-1,BASE_X)+1
    DO cdir=1,6
     DO cd=1,CH_SHELL
      cni=ci+cd*cdi(cdir); cnj=cj+cd*cdj(cdir); cnk=ck+cd*cdk(cdir)
      IF (cni<1 .OR. cni>BASE_X .OR. cnj<1 .OR. cnj>BASE_Y .OR. cnk<1 .OR. cnk>BASE_Z) EXIT
      IF (CH_LAB(cni,cnj,cnk)/=0) CYCLE
      IF (MaterialSwitch(cni,cnj,cnk)==AIR_MAT) EXIT
      SIGT(cni,cnj,cnk)=0.0D0
     END DO
    END DO
   END DO
  END IF
  IF ((cV>=CH_VOUT .OR. ctrig) .AND. OUT_TIER==0) WRITE(987714,'(I8,F12.1,I6,3F9.3,2F9.1,F10.4,ES12.4,4F10.4,3F7.3,2I3)') ZZ,cyr,cb, &
    cst_c/1.0D3,cst_r1,cst_r2,c_dp/1.0D6,cst_dv,cSx/1.0D6,cst_tb/1.0D6,cst_tr/1.0D6, &
    cst_t/1.0D6,cst_n,MERGE(1,0,ctrig),cout
 END IF
 !---- write back: the body's dP, and the mixture density of its cells for the next check
 DO cm=c_off(cb)+1,c_off(cb+1)
  cq=c_list(cm)
  ck=(cq-1)/(BASE_X*BASE_Y)+1; cj=MOD((cq-1)/BASE_X,BASE_Y)+1; ci=MOD(cq-1,BASE_X)+1
  PEX(ci,cj,ck)=c_dpa
  IF (CH_RELAX==1) CHSV(ci,cj,ck)=cSVn/cV
  IF (cout==1 .OR. cout==3) CYCLE           ! CHRHO set in the eruption loop
  cmat=MaterialSwitch(ci,cj,ck)
  IF (cmat==2) THEN
   cf=MeltFracDikeN1(ci,cj,ck)
  ELSE
   cf=MeltFracCrockN1(ci,cj,ck)
  END IF
  CALL ch_mix(cmat,cf,CHW(ci,cj,ck),CHC(ci,cj,ck),LITHO_P(ci,cj,ck)+c_dpa,LITHO_P(ci,cj,ck),newA(ci,cj,ck), &
    crho,cphi,cbeta)
  CHRHO(ci,cj,ck)=crho
 END DO

 IF ((cV>=CH_VOUT .OR. cout>0) .AND. OUT_TIER==0) WRITE(987691,'(I8,F12.1,I6,I8,5ES12.4,F9.1,2ES11.3,F8.1,ES11.3,2F8.4,3ES12.4,I3,ES12.4,2F7.1,I5,2ES12.4,F8.3,4ES12.4)') &
   ZZ,cyr,cb,c_cnt(cb),cV/1.0D9,cVold/1.0D9,cVin/1.0D9,cdVr/1.0D9,cVav/1.0D9,cH,c_area/1.0D6,c_perim/1.0D3,cTw,cbet,cphis/cV, &
   cws/cV,MIN(ctau,1.0D30)/(86400.0D0*365.0D0),c_dp0/1.0D6,c_dp/1.0D6,cout,cdVe/1.0D9,cicen,ckcen,ctop,ccs/cV,c_dplin/1.0D6, &
   cr3**(1.0D0/3.0D0),calp,ctR/cyrs,cSVn/cV,cVm/1.0D9
 cVmob=cVmob+cV
 c_dpall=MAX(c_dpall,c_dp)
 IF (cV>cVmax) THEN
  cVmax=cV
  cbig=(/c_dp/1.0D6,cTw,ctau/(86400.0D0*365.0D0),cphis/cV/)
 END IF
END DO

!---- 4. cells that are no longer mobile lose their overpressure; this step's marks are done
! (2026-12-27) OpenMP, and CHPREV and CHNEW set in the same pass (were CHPREV=(CH_LAB>0); CHNEW=.FALSE. after it)
!$OMP PARALLEL DO PRIVATE(ci,cj,ck) SCHEDULE(STATIC)
DO ck=1,BASE_Z
 DO cj=1,BASE_Y
  DO ci=1,BASE_X
   IF (CH_LAB(ci,cj,ck)<=0) THEN
    PEX(ci,cj,ck)=0.0
    CHRHO(ci,cj,ck)=0.0
    IF (CH_RELAX==1) CHSV(ci,cj,ck)=0.0
   END IF
   CHPREV(ci,cj,ck)=(CH_LAB(ci,cj,ck)>0)
   CHNEW(ci,cj,ck)=.FALSE.
  END DO
 END DO
END DO
!$OMP END PARALLEL DO
IF (STRESS_MODE==1) THEN   ! (2026-12-25) S2: this step's bodies become the stress sources for the next
 CALL st_bodies_end
 CALL FLUSH(987714)
END IF
IF (cnb==0) c_dpall=0.0
WRITE(987693,'(I8,F12.1,I6,3ES12.4,ES12.4,F8.1,ES11.3,F8.4,ES12.4,3I5,2ES12.4,I5,I3,I3)') ZZ,cyr,cnb,cVmob/1.0D9,cVmax/1.0D9, &
  c_dpall/1.0D6,cbig(1),cbig(2),cbig(3),cbig(4),cerupted/1.0D9,cnerupt,cnarrest,cncal,cwl,ccl,cndef,MERGE(1,0,c_chk),cntrig
DEALLOCATE(c_cnt,c_off,c_list,c_cols)
IF (ALLOCATED(chstk)) DEALLOCATE(chstk)
IF (ALLOCATED(c_nh)) DEALLOCATE(c_nh,c_iT,c_cap)
END SUBROUTINE chamber_step
!----------------------------------------------------------------------------!
! ch_hull (2026-12-28, CALDERA_OUTLINE 2): area (m2) and perimeter (m) of the convex hull of a footprint, the n
!   columns cols (i + BASE_X (k - 1)) taken as deltaX x deltaZ squares. At each x node (cell edge) the lowest and
!   highest z of the columns on either side; Andrew's monotone chain over those (lower chain left to right, upper
!   right to left); gaps between columns are bridged.
!----------------------------------------------------------------------------!
SUBROUTINE ch_hull(n,cols,area,perim)
USE run, ONLY: BASE_X,deltaX,deltaZ   ! ONLY: run has n, m, i, j, k
IMPLICIT NONE
INTEGER,INTENT(IN)::n,cols(n)
DOUBLE PRECISION,INTENT(OUT)::area,perim
INTEGER::kmin(BASE_X),kmax(BASE_X),zlo(0:BASE_X),zhi(0:BASE_X),m,i,k,j,nh,nl
DOUBLE PRECISION::hx(2*BASE_X+4),hz(2*BASE_X+4),cr
kmin=HUGE(1); kmax=0
DO m=1,n
 i=MOD(cols(m)-1,BASE_X)+1; k=(cols(m)-1)/BASE_X+1
 kmin(i)=MIN(kmin(i),k); kmax(i)=MAX(kmax(i),k)
END DO
zlo=HUGE(1); zhi=-1                          ! in cell edges: column i spans x nodes i-1..i, z nodes kmin-1..kmax
DO i=1,BASE_X
 IF (kmax(i)==0) CYCLE
 DO j=i-1,i
  zlo(j)=MIN(zlo(j),kmin(i)-1); zhi(j)=MAX(zhi(j),kmax(i))
 END DO
END DO
nh=0
DO j=0,BASE_X                                ! lower chain
 IF (zhi(j)<0) CYCLE
 DO WHILE (nh>=2)
  cr=(hx(nh)-hx(nh-1))*(zlo(j)*deltaZ-hz(nh-1))-(hz(nh)-hz(nh-1))*(j*deltaX-hx(nh-1))
  IF (cr>0.0D0) EXIT
  nh=nh-1
 END DO
 nh=nh+1; hx(nh)=j*deltaX; hz(nh)=zlo(j)*deltaZ
END DO
nl=nh
DO j=BASE_X,0,-1                             ! upper chain
 IF (zhi(j)<0) CYCLE
 DO WHILE (nh>=nl+2)
  cr=(hx(nh)-hx(nh-1))*(zhi(j)*deltaZ-hz(nh-1))-(hz(nh)-hz(nh-1))*(j*deltaX-hx(nh-1))
  IF (cr>0.0D0) EXIT
  nh=nh-1
 END DO
 nh=nh+1; hx(nh)=j*deltaX; hz(nh)=zhi(j)*deltaZ
END DO
area=0.0D0; perim=0.0D0
DO m=1,nh
 j=MOD(m,nh)+1
 area=area+hx(m)*hz(j)-hx(j)*hz(m)
 perim=perim+SQRT((hx(j)-hx(m))**2+(hz(j)-hz(m))**2)
END DO
area=0.5D0*ABS(area)
END SUBROUTINE ch_hull
