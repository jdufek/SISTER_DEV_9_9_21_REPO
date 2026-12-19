! test_mc.f90 -- unit test of melt_curve.f90 (2026-12-19). Run in a folder with the repo tables linked.
!  Arguments (optional): SOLIDUS_MIN SOLIDUS_DT_MAX.
!  1. MC_GRID: f and slope for every material at P = 0..16 kbar (0.25) and T = 500..1600 C (1 C), for
!     check_mc.py to compare with its own build of the curves from the tables.
!  2. MC_ENERGY: one cell cooled at a constant rate q (W/m3) through the melting range with the solver's
!     linearization (mc_source, then mc_update, iterated to convergence each step); the heat lost,
!     rho*c*(T0-T)+rho*L*(f0-f), must equal q*t at every step, across the liquidus and the solidus.
PROGRAM test_mc
USE run
USE melt_curve
IMPLICIT NONE
CHARACTER(LEN=32)::tm_arg
INTEGER::tm_i,tm_m,tm_n,tm_it,tm_k,tm_dir
INTEGER,DIMENSION(8)::tm_mats=(/1,2,3,4,5,6,11,7/)
DOUBLE PRECISION::tm_p,tm_t,tm_f,tm_s,tm_rho,tm_c,tm_l,tm_dt,tm_q,tm_t0,tm_f0,tm_f1,tm_f2,tm_su,tm_sp
DOUBLE PRECISION,DIMENSION(12)::tm_plist=(/0.5D0,2.5D0,3.0D0,6.3D0,9.0D0,12.7D0,0.5D0,2.5D0,3.0D0,6.3D0,9.0D0,12.7D0/), &
   tm_ylist=(/50.0D0,50.0D0,50.0D0,50.0D0,50.0D0,50.0D0,2000.0D0,2000.0D0,2000.0D0,2000.0D0,2000.0D0,2000.0D0/)
DOUBLE PRECISION::tm_told,tm_tn,tm_err,tm_maxerr
CALL read_thermo_tables
! optional arguments: SOLIDUS_MIN SOLIDUS_DT_MAX (C), to test other limits
IF (COMMAND_ARGUMENT_COUNT()>=2) THEN
 CALL GET_COMMAND_ARGUMENT(1,tm_arg)
 READ(tm_arg,*) SOLIDUS_MIN
 CALL GET_COMMAND_ARGUMENT(2,tm_arg)
 READ(tm_arg,*) SOLIDUS_DT_MAX
END IF
CALL init_melt_curves
OPEN(31,FILE='MC_GRID')
DO tm_i=1,8
 DO tm_k=0,64
  tm_p=0.25*tm_k
  DO tm_n=500,1600
   tm_t=REAL(tm_n)
   CALL mc_eval(tm_mats(tm_i),tm_p,tm_t,tm_f,tm_s)
   WRITE(31,'(I3,F7.2,F8.1,2ES16.8)') tm_mats(tm_i),tm_p,tm_t,tm_f,tm_s
  END DO
 END DO
END DO
CLOSE(31)
! single-cell cooling
tm_rho=2700.0
tm_c=1100.0
tm_l=4.0e5
tm_dt=3.15e7*50.0
OPEN(32,FILE='MC_ENERGY')
WRITE(32,'(A)') '# mat P_kbar dt_yr(<0 heating) steps max|energy error|/(rho*L) T_end f_end max_iterations unconverged_steps'
DO tm_dir=1,2
DO tm_i=1,8
 tm_m=tm_mats(tm_i)
 DO tm_k=1,12
  tm_p=tm_plist(tm_k)
  tm_dt=3.15D7*tm_ylist(tm_k)
  tm_t0=mc_temp(tm_m,tm_p,1.0D0)+50.0
  tm_tn=mc_temp(tm_m,tm_p,0.0D0)-50.0
  tm_n=200
  IF (tm_k>6) tm_n=20
  tm_q=tm_rho*(tm_c*(tm_t0-tm_tn)+tm_l)/(tm_n*tm_dt)
  IF (tm_dir==2) THEN   ! heating from 50 C below the solidus
   tm_f=tm_t0
   tm_t0=tm_tn
   tm_tn=tm_f
   tm_q=-tm_q
  END IF
  tm_t=tm_t0
  tm_f0=mc_frac(tm_m,tm_p,tm_t0)
  tm_f1=tm_f0
  tm_maxerr=0.0
  tm_it=0
  tm_s=0.0   ! unconverged steps
  tm_err=0.0 ! largest iteration count
  DO tm_n=1,NINT(1.2*tm_n)
   tm_told=tm_t
   tm_f2=tm_f1
   DO tm_it=1,500
    CALL mc_source(tm_m,tm_p,tm_t,tm_f1,tm_f2,tm_rho*tm_l/tm_dt,tm_su,tm_sp)
    tm_t=(tm_rho*tm_c/tm_dt*tm_told-tm_q+tm_su)/(tm_rho*tm_c/tm_dt-tm_sp)
    tm_f=mc_update(tm_m,tm_p,tm_t,tm_f2,1.0D0)
    IF (ABS(tm_f-tm_f2)<1.0D-12) EXIT
    tm_f2=tm_f
   END DO
   IF (tm_it>500) tm_s=tm_s+1.0
   tm_err=MAX(tm_err,REAL(MIN(tm_it,500),8))
   tm_f1=tm_f
   tm_maxerr=MAX(tm_maxerr,ABS(tm_rho*tm_c*(tm_t0-tm_t)+tm_rho*tm_l*(tm_f0-tm_f1)-tm_q*tm_n*tm_dt)/(tm_rho*tm_l))
  END DO
  WRITE(32,'(I4,F6.1,F8.0,I5,ES12.3,F9.2,F8.4,I6,I5)') tm_m,tm_p,(3-2*tm_dir)*tm_dt/3.15D7,tm_n-1,tm_maxerr,tm_t,tm_f1,NINT(tm_err),NINT(tm_s)
 END DO
END DO
END DO
CLOSE(32)
END PROGRAM test_mc
