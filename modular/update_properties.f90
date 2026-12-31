!----------------------------------------------------------------------------!
! update_properties: Update k, cp, density; roll melt fractions to the next step
! Moved verbatim from Sisters_BIN_2.f90 lines 5604-5752 (commit 3a8d90d).
!----------------------------------------------------------------------------!
SUBROUTINE update_properties
USE run
USE melt_curve, ONLY: mc_cp,mc_rho   ! MELTS heat capacity and density (2026-12-19)
IMPLICIT NONE






!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!(2026-12-15) loop order K, J, I (first index fastest) and OpenMP; each cell is independent.
!$OMP PARALLEL DO PRIVATE(I,J,K)
DO K=1,BASE_Z
 DO J=1,BASE_Y
  DO I=1,BASE_X
  IF (MaterialSwitch(I,J,K)/=2 .AND. MaterialSwitch(I,J,K)/=MANTLE_MAT) THEN            
      kcond(I,J,K)=rock_conductivity(MaterialSwitch(I,J,K),MeltFracCrockN1(I,J,K),newA(I,J,K))   ! one conductivity rule (2026-12-19)
     cp(I,J,K)=MeltFracCrockN1(I,J,K)*cp_melt_crock+(1.0-MeltFracCrockN1(I,J,K))*cp_solid_crock; cp(I,J,K)=mc_cp(MaterialSwitch(I,J,K),LITHO_P(I,J,K)/1.0e8,MeltFracCrockN1(I,J,K),newA(I,J,K),cp(I,J,K))   ! MELTS cp (2026-12-19)

     density(I,J,K)=MeltFracCrockN1(I,J,K)*rho_melt_crock+(1.0-MeltFracCrockN1(I,J,K))*rho_solid_crock; density(I,J,K)=mc_rho(MaterialSwitch(I,J,K),LITHO_P(I,J,K)/1.0e8,MeltFracCrockN1(I,J,K),density(I,J,K))   ! MELTS density (2026-12-19)
  ELSE IF (MaterialSwitch(I,J,K)==2 .OR. MaterialSwitch(I,J,K)==MANTLE_MAT) THEN
  kcond(I,J,K)=rock_conductivity(MaterialSwitch(I,J,K),MeltFracDikeN1(I,J,K),newA(I,J,K))   ! one conductivity rule (2026-12-19)
     cp(I,J,K)=MeltFracCrockN1(I,J,K)*cp_melt_basalt+(1.0-MeltFracCrockN1(I,J,K))*cp_solid_basalt; cp(I,J,K)=mc_cp(MaterialSwitch(I,J,K),LITHO_P(I,J,K)/1.0e8,MeltFracDikeN1(I,J,K),newA(I,J,K),cp(I,J,K))   ! MELTS cp (2026-12-19)

     density(I,J,K)=MeltFracDikeN1(I,J,K)*rho_melt_basalt+(1.0-MeltFracDikeN1(I,J,K))*rho_solid_basalt; density(I,J,K)=mc_rho(MaterialSwitch(I,J,K),LITHO_P(I,J,K)/1.0e8,MeltFracDikeN1(I,J,K),density(I,J,K))   ! MELTS density (2026-12-19)

 END IF

 END DO
END DO
END DO
!$OMP END PARALLEL DO


!(2026-12-15) loop order K, J, I (first index fastest) and OpenMP; each cell is independent.
!$OMP PARALLEL DO PRIVATE(I,J,K)
DO K=2,BASE_Z-1
DO J=2, BASE_Y-1
DO I=2,BASE_X-1
oldA(I,J,K)=newA(I,J,K)
TEMP(I,J,K)=newA(I,J,K)

IF (MeltFracDikeN2(I,J,K)<0.0) THEN
   MeltFracDikeN2(I,J,K)=0.0
  ELSE IF (MeltFracDikeN2(I,J,K)>1.0) THEN
   MeltFracDikeN2(I,J,K)=1.0
  END IF


  MeltFracDikeN1(I,J,K)=MeltFracDikeN2(I,J,K)
  MeltFracCrockN1(I,J,K)=MeltFracCrockN2(I,J,K)
 END DO
END DO

END DO
!$OMP END PARALLEL DO


summelt=0.0
summeltmafic=0.0

DO K=1,BASE_Z   !order K, J, I (2026-12-15); summelt is reset just below
 DO J=1,BASE_Y
  DO I=1,BASE_X
  summelt= MeltFracCrockN2(I,J,K)+summelt
  summeltmafic=MeltFracDikeN2(I,J,K)+summeltmafic
 END DO
END DO
END DO




summelt=0.0
summeltmafic=0.0
sum=0.0
!Volume change protocol

!DO I=1,BASE_X
! DO J=1,BASE_Y
!  DO K=1,BASE_Z
!   VOLUMECHANGE(I,J,K)=(DENSITYOLD(I,J,K)*((1./DENSITYOLD(I,J,K))-(1./DENSITY(I,J,K))))/DeltaTime
!Change in volume / volume time
!DENSITYOLD(I,J,K)=DENSITY(I,J,K)

! END DO
!END DO
!END DO



!write(501,*) ConvergeCheck !summeltmafic
write(502,*) FLUX

!(2026-12-15) loop order K, J, I (first index fastest) and OpenMP; each cell is independent.
!$OMP PARALLEL DO PRIVATE(I,J,K)
DO K=1,BASE_Z
 DO J=1,BASE_Y
  DO I=1,BASE_X

  IF (MAXTEMP(I,J,K)<newA(I,J,K)) THEN
    MAXTEMP(I,J,K)=newA(I,J,K)
  END IF
 END DO
END DO
END DO
!$OMP END PARALLEL DO



IF(ZZ==TIMESTEPS/2 .and. WRITE_ALL_OUTPUT) THEN   !text dump of the 3-D field (WRITE_ALL_OUTPUT, 2026-12-15)
WRITE(1001,300) MAXTEMP
END IF

write(1144,200)ZZ

!if (int(ZZ)==71) then
!write(113,200)MaterialSwitch_B
!end if

!if (int(ZZ)==72) then
!write(114,200)MaterialSwitch_B
!end if

!if (ZZ==73) then
!write(115,200)MaterialSwitch_B
!end if


!Update boundaries
!(2026-12-15) rows J in parallel; within a row the sum runs in the original order, so W and E are
!unchanged; the W(J) record is written after the loop, in order.
TOTAL_TEMP=0.0
COUNTER=0.0
!$OMP PARALLEL DO PRIVATE(I,J,K,TOTAL_TEMP,COUNTER)
DO J=1,BASE_Y
TOTAL_TEMP=0.0
COUNTER=0.0
 
 
 DO I=1,BASE_X
  DO K=1,BASE_Z 
   !Compute average
   TOTAL_TEMP=TEMP(I,J,K)+TOTAL_TEMP
   COUNTER=COUNTER+1.0
  END DO
 END DO

W(J)=TOTAL_TEMP/COUNTER
E(J)=TOTAL_TEMP/COUNTER

COUNTER=0.0
TOTAL_TEMP=0.0
END DO
!$OMP END PARALLEL DO
TOTAL_TEMP=0.0
COUNTER=0.0
IF (OUT_TIER==0) THEN   ! (2026-12-31) GEOTHERM_SIDE not in OUTPUT_TIER 1
DO J=1,BASE_Y
write(999909,*) W(J)
END DO
END IF












! formats used in this routine
200 FORMAT(I8)
300 FORMAT(1F40.15)
END SUBROUTINE update_properties
