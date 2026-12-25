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
