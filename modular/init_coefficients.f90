!----------------------------------------------------------------------------!
! init_coefficients: k and cp for the initial melt; finite-volume coefficients alpha, beta, ap0, Sp
! Moved verbatim from Sisters_BIN_2.f90 lines 2116-2171 (commit 3a8d90d).
!----------------------------------------------------------------------------!
SUBROUTINE init_coefficients
USE run
USE melt_curve, ONLY: mc_cp,mc_rho   ! MELTS heat capacity and density (2026-12-19)
IMPLICIT NONE
!Readjust density to account for melt fraction inializations------------------------------------------!
!-----------------------------------------------------------------------------------------------------!


DO I=1,BASE_X   
 DO J=1,BASE_Y
   DO K=1,BASE_Z
    IF (MaterialSwitch(I,J,K)==1) THEN
      kcond(I,J,K)=rock_conductivity(MaterialSwitch(I,J,K),MeltFracCrockN1(I,J,K),newA(I,J,K))   ! one conductivity rule (2026-12-19)
      cp(I,J,K)=MeltFracCrockN1(I,J,K)*cp_melt_crock+(1.0-MeltFracCrockN1(I,J,K))*cp_solid_crock
  
 !   density(I,J,K)=MeltFracCrockN1(I,J,K)*rho_melt_crock+(1.0-MeltFracCrockN1(I,J,K))*rho_solid_crock
    ELSE IF (MaterialSwitch(I,J,K)==3) THEN

 kcond(I,J,K)=rock_conductivity(MaterialSwitch(I,J,K),MeltFracCrockN1(I,J,K),newA(I,J,K))   ! one conductivity rule (2026-12-19)
      cp(I,J,K)=MeltFracCrockN1(I,J,K)*cp_melt_crock2+(1.0-MeltFracCrockN1(I,J,K))*cp_solid_crock2

 !     density(I,J,K)=MeltFracCrockN1(I,J,K)*rho_melt_crock2+(1.0-MeltFracCrockN1(I,J,K))*rho_solid_crock2
    ELSE IF (MaterialSwitch(I,J,K)==2 .OR. MaterialSwitch(I,J,K)==MANTLE_MAT .OR. MaterialSwitch(I,J,K)==5) THEN
  kcond(I,J,K)=rock_conductivity(MaterialSwitch(I,J,K),MeltFracDikeN1(I,J,K),newA(I,J,K))   ! one conductivity rule (2026-12-19)
      cp(I,J,K)=MeltFracCrockN1(I,J,K)*cp_melt_basalt+(1.0-MeltFracCrockN1(I,J,K))*cp_solid_basalt

  !    density(I,J,K)=MeltFracDikeN1(I,J,K)*rho_melt_basalt+(1.0-MeltFracDikeN1(I,J,K))*rho_solid_basalt
    END IF

 END DO
END DO
END DO


! (2026-12-19) MELTS heat capacity (MELTS_THERMO=1) and density (MELTS_DENSITY=1) of every cell with tables, at its melt fraction and pressure
! (the loop above sets cp of materials 1, 2, 3, 5 and the mantle only)
DO K=1,BASE_Z
 DO J=1,BASE_Y
  DO I=1,BASE_X
   IF (MaterialSwitch(I,J,K)==2) THEN
    cp(I,J,K)=mc_cp(MaterialSwitch(I,J,K),LITHO_P(I,J,K)/1.0e8,MeltFracDikeN1(I,J,K),newA(I,J,K),cp(I,J,K))
    density(I,J,K)=mc_rho(MaterialSwitch(I,J,K),LITHO_P(I,J,K)/1.0e8,MeltFracDikeN1(I,J,K),density(I,J,K))
   ELSE
    cp(I,J,K)=mc_cp(MaterialSwitch(I,J,K),LITHO_P(I,J,K)/1.0e8,MeltFracCrockN1(I,J,K),newA(I,J,K),cp(I,J,K))
    density(I,J,K)=mc_rho(MaterialSwitch(I,J,K),LITHO_P(I,J,K)/1.0e8,MeltFracCrockN1(I,J,K),density(I,J,K))
   END IF
  END DO
 END DO
END DO

!set alpha and betas
!alpha and beta are the surrounding diffusion coefficients
!ap0 is the time step coefficient

DO K=1,BASE_Z
DO J=1,BASE_Y
  DO I=1,BASE_X
   alpha(I,J,K)=(kcond(I,J,K)*area1)/(deltaY)
   alphaX(I,J,K)=(kcond(I,J,K)*area2)/(deltaX)
   alphaZ(I,J,K)=(kcond(I,J,K)*area3)/(deltaZ)  

   beta(I,J,K)=(kcond(I,J,K)*area1)/(deltaY)
   betaX(I,J,K)=(kcond(I,J,K)*area2)/(deltaX)  
   betaZ(I,J,K)=(kcond(I,J,K)*area3)/(deltaZ)

  ap0(I,J,K)=(density(I,J,K)*cp(I,J,K)*(deltaY*deltaX*deltaZ))/(deltaTime)
 
  !set up d (Patankar terminology) terms...initialize source terms to zero for start

  Sp(I,J,K)=0.

 END DO  !I loop!
END DO  !J loop!
END DO !K loop


END SUBROUTINE init_coefficients
