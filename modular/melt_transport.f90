!----------------------------------------------------------------------------!
! melt_transport: extraction of melt from the lower crust and re-intrusion
! higher in the crust.
! Rewritten 2026-12-12 (the version moved from Sisters_BIN_2.f90 lines
! 2794-3109 is in tag sisters-modular-v1). Changes:
!  - switched on and off by FLAG_EXTRACT (INPUT line 100); minimum volume
!    and the re-intrusion region come from INPUT lines 101-114;
!  - melt volume is conserved: the volume drained from the lower crust is
!    re-intruded as fully molten cells; less than one column's worth is
!    carried to the next extraction (EXTRACT_BALANCE);
!  - the re-intruded sill pushes the column beneath it down (as regular
!    sills do) instead of overwriting the cells, so no host melt is lost.
!----------------------------------------------------------------------------!
SUBROUTINE melt_transport
USE run
USE utilities
IMPLICIT NONE
DOUBLE PRECISION::cellvol,pushed_out
INTEGER::mt_jlo,mt_jhi,mt_ncol,mt_nside,mt_nrow,mt_placed,mt_ic,mt_kc,mt_jtop,mt_i0,mt_k0
INTEGER::mt_i,mt_j,mt_k,mt_a,mt_b,mt_sw

IF (FLAG_EXTRACT/=1) RETURN
IF (mod(ZZ,INT(EXTRACT_FREQUENCY))/=0) RETURN
write(777777,*) ZZ

cellvol=deltaX*deltaY*deltaZ
mt_sw=SILL_WIDTH
!collection region: lowest 10 km of the crust (as before); x and z set in setup_intrusion_schedule
mt_jlo=BASE_Y-INT(BASE_CRUST/deltaY)
mt_jhi=mt_jlo+INT(10000.0/deltaY)

!pass 1: melt that can be drained: basalt cells (material 2) above the residual melt fraction
EXTRACT_AVAILABLE=0.0d0
DO mt_k=COLLECT_K1,COLLECT_K2
 DO mt_j=mt_jlo,mt_jhi
  DO mt_i=COLLECT_I1,COLLECT_I2
   IF (MaterialSwitch(mt_i,mt_j,mt_k)==2 .and. MeltFracDikeN1(mt_i,mt_j,mt_k)>EXTRACT_RESIDUAL_MF) THEN
    EXTRACT_AVAILABLE=EXTRACT_AVAILABLE+(MeltFracDikeN1(mt_i,mt_j,mt_k)-EXTRACT_RESIDUAL_MF)*cellvol
   END IF
  END DO
 END DO
END DO
IF (EXTRACT_AVAILABLE<=EXTRACT_LIMIT) RETURN

!pass 2: drain those cells to the residual melt fraction and temperature
DO mt_k=COLLECT_K1,COLLECT_K2
 DO mt_j=mt_jlo,mt_jhi
  DO mt_i=COLLECT_I1,COLLECT_I2
   IF (MaterialSwitch(mt_i,mt_j,mt_k)==2 .and. MeltFracDikeN1(mt_i,mt_j,mt_k)>EXTRACT_RESIDUAL_MF) THEN
    newA(mt_i,mt_j,mt_k)=EXTRACT_RESIDUAL_T
    oldA(mt_i,mt_j,mt_k)=EXTRACT_RESIDUAL_T
    Temp(mt_i,mt_j,mt_k)=EXTRACT_RESIDUAL_T
    MeltFracDikeN1(mt_i,mt_j,mt_k)=EXTRACT_RESIDUAL_MF
    MeltFracDikeN2(mt_i,mt_j,mt_k)=EXTRACT_RESIDUAL_MF
   END IF
  END DO
 END DO
END DO
write(899970,200) ZZ
write(899971,300) EXTRACT_AVAILABLE

!re-intrusion: whole columns of SILL_WIDTH fully molten cells
EXTRACT_BALANCE=EXTRACT_BALANCE+EXTRACT_AVAILABLE
mt_ncol=INT(EXTRACT_BALANCE/(REAL(mt_sw)*cellvol))
EXTRACT_PLACED=0.0d0
pushed_out=0.0d0
mt_ic=0
mt_kc=0
mt_jtop=0
IF (mt_ncol>=1) THEN
 !center and depth: random within the INPUT region
 rand1=rand1-1
 random_input=rand1
 mt_ic=REINTRUDE_I1+INT(ran2(random_input)*REAL(REINTRUDE_I2-REINTRUDE_I1+1))
 IF (mt_ic>REINTRUDE_I2) mt_ic=REINTRUDE_I2
 rand7=rand7-1
 random_input=rand7
 mt_kc=REINTRUDE_K1+INT(ran2(random_input)*REAL(REINTRUDE_K2-REINTRUDE_K1+1))
 IF (mt_kc>REINTRUDE_K2) mt_kc=REINTRUDE_K2
 rand4=rand4-1
 random_input=rand4
 mt_jtop=REINTRUDE_J1+INT(ran2(random_input)*REAL(REINTRUDE_J2-REINTRUDE_J1+1))
 IF (mt_jtop>REINTRUDE_J2) mt_jtop=REINTRUDE_J2
 !footprint: near-square block of mt_ncol columns centered on (mt_ic,mt_kc), kept inside the domain
 mt_nside=CEILING(SQRT(REAL(mt_ncol))-1.0e-6)
 mt_nrow=(mt_ncol+mt_nside-1)/mt_nside
 mt_i0=mt_ic-mt_nside/2+1
 mt_k0=mt_kc-mt_nrow/2+1
 mt_i0=MAX(2,MIN(BASE_X-mt_nside,mt_i0))
 mt_k0=MAX(2,MIN(BASE_Z-mt_nrow,mt_k0))
 mt_placed=0
 DO mt_b=0,mt_nrow-1
  DO mt_a=0,mt_nside-1
   IF (mt_placed>=mt_ncol) EXIT
   mt_i=mt_i0+mt_a
   mt_k=mt_k0+mt_b
   !melt in the bottom cells that leave the domain when the column is pushed down
   DO mt_j=1,mt_sw
    IF (MaterialSwitch(mt_i,mt_j,mt_k)==2) THEN
     pushed_out=pushed_out+MeltFracDikeN1(mt_i,mt_j,mt_k)*cellvol
    ELSE
     pushed_out=pushed_out+MeltFracCrockN1(mt_i,mt_j,mt_k)*cellvol
    END IF
   END DO
   !push the column beneath the sill down by mt_sw cells
   DO mt_j=1,mt_jtop-mt_sw
    MaterialSwitch(mt_i,mt_j,mt_k)=MaterialSwitch(mt_i,mt_j+mt_sw,mt_k)
    MaterialSwitch_B(mt_i,mt_j,mt_k)=MaterialSwitch_B(mt_i,mt_j+mt_sw,mt_k)
    oldA(mt_i,mt_j,mt_k)=oldA(mt_i,mt_j+mt_sw,mt_k)
    newA(mt_i,mt_j,mt_k)=newA(mt_i,mt_j+mt_sw,mt_k)
    Temp(mt_i,mt_j,mt_k)=Temp(mt_i,mt_j+mt_sw,mt_k)
    MAXTEMP(mt_i,mt_j,mt_k)=MAXTEMP(mt_i,mt_j+mt_sw,mt_k)
    MeltFracDikeN1(mt_i,mt_j,mt_k)=MeltFracDikeN1(mt_i,mt_j+mt_sw,mt_k)
    MeltFracDikeN2(mt_i,mt_j,mt_k)=MeltFracDikeN2(mt_i,mt_j+mt_sw,mt_k)
    MeltFracDikeN3(mt_i,mt_j,mt_k)=MeltFracDikeN3(mt_i,mt_j+mt_sw,mt_k)
    MeltFracCrockN1(mt_i,mt_j,mt_k)=MeltFracCrockN1(mt_i,mt_j+mt_sw,mt_k)
    MeltFracCrockN2(mt_i,mt_j,mt_k)=MeltFracCrockN2(mt_i,mt_j+mt_sw,mt_k)
    MeltFracCrockN3(mt_i,mt_j,mt_k)=MeltFracCrockN3(mt_i,mt_j+mt_sw,mt_k)
   END DO
   !fill the sill cells: composition 11, fully molten (as for sills in mush mode)
   DO mt_j=mt_jtop-mt_sw+1,mt_jtop
    MaterialSwitch(mt_i,mt_j,mt_k)=11
    MaterialSwitch_B(mt_i,mt_j,mt_k)=11
    oldA(mt_i,mt_j,mt_k)=MeltCrock11
    newA(mt_i,mt_j,mt_k)=MeltCrock11
    Temp(mt_i,mt_j,mt_k)=MeltCrock11
    MAXTEMP(mt_i,mt_j,mt_k)=MeltCrock11
    MeltFracDikeN1(mt_i,mt_j,mt_k)=1.0
    MeltFracDikeN2(mt_i,mt_j,mt_k)=1.0
    MeltFracDikeN3(mt_i,mt_j,mt_k)=1.0
    MeltFracCrockN1(mt_i,mt_j,mt_k)=1.0
    MeltFracCrockN2(mt_i,mt_j,mt_k)=1.0
    MeltFracCrockN3(mt_i,mt_j,mt_k)=1.0
   END DO
   mt_placed=mt_placed+1
  END DO
 END DO
 EXTRACT_PLACED=REAL(mt_placed*mt_sw)*cellvol
 EXTRACT_BALANCE=EXTRACT_BALANCE-EXTRACT_PLACED
 S_VOLUME=S_VOLUME+EXTRACT_PLACED
END IF
!step, extracted, re-intruded, carried to next extraction, melt pushed out at the base (m^3),
!columns, center I, center K, top cell J
write(899972,'(I8,4ES20.10,4I8)') ZZ,EXTRACT_AVAILABLE,EXTRACT_PLACED,EXTRACT_BALANCE,pushed_out, &
     mt_ncol,mt_ic,mt_kc,mt_jtop

! formats used in this routine
200 FORMAT(I8)
300 FORMAT(1F40.15)
END SUBROUTINE melt_transport
