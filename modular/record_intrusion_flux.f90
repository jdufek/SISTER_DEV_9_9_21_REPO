!----------------------------------------------------------------------------!
! record_intrusion_flux: Record basalt flux / volume; reset k, cp and density
! Moved verbatim from Sisters_BIN_2.f90 lines 3489-3552 (commit 3a8d90d).
!----------------------------------------------------------------------------!
SUBROUTINE record_intrusion_flux
USE run
USE melt_curve, ONLY: mc_cp,mc_rho   ! MELTS heat capacity and density (2026-12-19)
IMPLICIT NONE










!write(112,200) MaterialSwitch_B

!INTRUSION
!END IF !20000
!Shift

!write(1144,*)ZZ

!if (int(ZZ)==51) then
!write(113,*)MaterialSwitch_B
!end if

!if (int(ZZ)==52) then
!write(114,*)MaterialSwitch_B
!end if

!-----record the flux of basalt into 2D domain as a result of this dike event
!This might need changed for 3D

FLUX=FLUX+((length*((2*dikewidth)-1.0)))*deltax*deltaY
! Yukariya volume=0 yap loopun ustune
Volume=Volume+REAL((PDIKE*DIKE_LENGTH)*deltaX*deltaY)*1e-6+REAL((SILL_WIDTH*(randomX*2))*deltaX*deltaY)*1e-6
 !write(1101,300) Volume, (PDIKE*DIKE_LENGTH)*deltaX*deltaY,(SILL_WIDTH*randomX)*deltaX*deltaY
! write(1101,300) FLUX
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

!set up k,cp and density
!(2026-12-15) loop order K, J, I (first index fastest) and OpenMP; each cell is independent.
!$OMP PARALLEL DO PRIVATE(I,J,K)
DO K=1,BASE_Z
 DO J=1,BASE_Y
  DO I=1,BASE_X
  IF (MaterialSwitch(I,J,K)/=2 .AND. MaterialSwitch(I,J,K)/=MANTLE_MAT) THEN
!   k(I,J)=kCrock
!   cp(I,J)=cpCrock
   kcond(I,J,K)=rock_conductivity(MaterialSwitch(I,J,K),MeltFracCrockN1(I,J,K),newA(I,J,K))   ! one conductivity rule (2026-12-19)
   cp(I,J,K)=MeltFracCrockN1(I,J,K)*cp_melt_crock+(1.0-MeltFracCrockN1(I,J,K))*cp_solid_crock; cp(I,J,K)=mc_cp(MaterialSwitch(I,J,K),LITHO_P(I,J,K)/1.0e8,MeltFracCrockN1(I,J,K),newA(I,J,K),cp(I,J,K))   ! MELTS cp (2026-12-19)
   density(I,J,K)=MeltFracCrockN1(I,J,K)*rho_melt_crock+(1.0-MeltFracCrockN1(I,J,K))*rho_solid_crock; density(I,J,K)=mc_rho(MaterialSwitch(I,J,K),LITHO_P(I,J,K)/1.0e8,MeltFracCrockN1(I,J,K),density(I,J,K))   ! MELTS density (2026-12-19)
   ELSE IF (MaterialSwitch(I,J,K)==2 .OR. MaterialSwitch(I,J,K)==MANTLE_MAT) THEN

  kcond(I,J,K)=rock_conductivity(MaterialSwitch(I,J,K),MeltFracDikeN1(I,J,K),newA(I,J,K))   ! one conductivity rule (2026-12-19)
   cp(I,J,K)=MeltFracCrockN1(I,J,K)*cp_melt_basalt+(1.0-MeltFracCrockN1(I,J,K))*cp_solid_basalt; cp(I,J,K)=mc_cp(MaterialSwitch(I,J,K),LITHO_P(I,J,K)/1.0e8,MeltFracDikeN1(I,J,K),newA(I,J,K),cp(I,J,K))   ! MELTS cp (2026-12-19)

   density(I,J,K)= MeltFracDikeN1(I,J,K)*rho_melt_basalt+(1.0-MeltFracDikeN1(I,J,K))*rho_solid_basalt; density(I,J,K)=mc_rho(MaterialSwitch(I,J,K),LITHO_P(I,J,K)/1.0e8,MeltFracDikeN1(I,J,K),density(I,J,K))   ! MELTS density (2026-12-19)
  END IF
!  density(I,J)=(2.0-MaterialSwitch(I,J))*(MeltFracCrockN1(I,J)*rho_melt_crock+(1.0-MeltFracCrockN1(I,J))*rho_solid_crock) &
!     +(1.0-(2.0-MaterialSwitch(I,J)))*(MeltFracDikeN1(I,J)*rho_melt_basalt+(1.0-MeltFracDikeN1(I,J))*rho_solid_basalt)
 END DO
END DO
END DO
!$OMP END PARALLEL DO
!L=L+1   CHECKPOINT 11_17
!END DO  ! END OF RANDOM DIKING------------------------------------------------------!
!-----------------------------------------------------------------------------------!



END SUBROUTINE record_intrusion_flux
