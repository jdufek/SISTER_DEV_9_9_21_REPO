!----------------------------------------------------------------------------!
! validation: conduction-only test mode, switched on by a file named VALIDATION
! in the run folder (added 2026-12-13, branch conduction-validation).
!
! With no VALIDATION file nothing here runs and the model is unchanged.
! With one, after the normal set-up this routine
!   - makes conductivity, density and heat capacity uniform and constant,
!   - sets both latent heats to zero (no melting source terms),
!   - replaces the starting temperature field and the boundary temperatures
!     with those of an analytic test case,
! and main.f90 / update_properties.f90 then skip intrusion, extraction,
! eruption, tectonic adjustment, the property update and the side-boundary
! averaging, so the time loop is pure 3-D conduction.
!
! Grid: cell (I,J,K) has its center at x=(I-0.5)dx, y=(J-0.5)dy (J=1 bottom),
! z=(K-0.5)dz. The first and last cell in each direction are boundary cells
! held at the boundary temperature.
!
! Cases (VALIDATION file line 2):
!   1  3-D sine mode: T = T0 + A sin(pi*X) sin(pi*Y) sin(pi*Z), X=(x-x_1)/(x_N-x_1)
!      etc., all boundaries at T0. Exact: amplitude decays as
!      exp(-kappa*pi^2*(1/Lx^2+1/Ly^2+1/Lz^2)*t), L = distance between boundary cells.
!   2  hot cube: T = T0 + A in the cells whose centers lie inside a cube of the
!      given width, centered in x and z at the given depth; elsewhere T0.
!      Exact (infinite medium): product of erf terms, see validation_compare.py.
!   3  steady linear profile: T linear in depth from Tbot (bottom cell) to Ttop
!      (top cell), sides held at the same profile. Exact: unchanged.
!----------------------------------------------------------------------------!
SUBROUTINE init_validation
USE run
IMPLICIT NONE
LOGICAL::there
CHARACTER(LEN=200)::label
INTEGER::ios
DOUBLE PRECISION::vxc,vyc,vzc,vx,vy,vz,vlx,vly,vlz,vxi,vyi,vzi,vpi,vhalf,vytop

INQUIRE(FILE='VALIDATION',EXIST=there)
VALIDATION=there
IF (.NOT. there) RETURN

OPEN(UNIT=987654,FILE='VALIDATION',STATUS='OLD',ACTION='READ')
READ(987654,'(A)') label; READ(987654,*,IOSTAT=ios) VAL_CASE
READ(987654,'(A)') label; READ(987654,*,IOSTAT=ios) VAL_K
READ(987654,'(A)') label; READ(987654,*,IOSTAT=ios) VAL_RHO
READ(987654,'(A)') label; READ(987654,*,IOSTAT=ios) VAL_CP
READ(987654,'(A)') label; READ(987654,*,IOSTAT=ios) VAL_T0
READ(987654,'(A)') label; READ(987654,*,IOSTAT=ios) VAL_AMP
READ(987654,'(A)') label; READ(987654,*,IOSTAT=ios) VAL_CUBE
READ(987654,'(A)') label; READ(987654,*,IOSTAT=ios) VAL_DEPTH
READ(987654,'(A)') label; READ(987654,*,IOSTAT=ios) VAL_TBOT
READ(987654,'(A)') label; READ(987654,*,IOSTAT=ios) VAL_TTOP
CLOSE(987654)
IF (ios/=0 .or. VAL_CASE<1 .or. VAL_CASE>3) THEN
  WRITE(*,*) 'ERROR: VALIDATION file incomplete or unknown case'
  STOP 1
END IF

! no latent heat; uniform, constant properties
LatentDike=0.0d0
LatentCrock=0.0d0
MaterialSwitch=1
MaterialSwitch_B=1
MaterialSwitchReal=1.0
MeltFracCrockN1=0.0; MeltFracCrockN2=0.0
MeltFracDikeN1=0.0;  MeltFracDikeN2=0.0
kcond=VAL_K
density=VAL_RHO
cp=VAL_CP
alpha=(kcond*area1)/(deltaY)
alphaX=(kcond*area2)/(deltaX)
alphaZ=(kcond*area3)/(deltaZ)
beta=(kcond*area1)/(deltaY)
betaX=(kcond*area2)/(deltaX)
betaZ=(kcond*area3)/(deltaZ)
ap0=(density*cp*(deltaY*deltaX*deltaZ))/(deltaTime)
Sp=0.0

vpi=4.0d0*ATAN(1.0d0)
vlx=(BASE_X-1)*deltaX; vly=(BASE_Y-1)*deltaY; vlz=(BASE_Z-1)*deltaZ
vytop=(BASE_Y-0.5d0)*deltaY
vxc=0.5d0*Width; vzc=0.5d0*WidthZ; vyc=Height-VAL_DEPTH
vhalf=0.5d0*VAL_CUBE

! boundary temperatures: bottom and top (y sweep), sides by depth (x and z sweeps)
SELECT CASE (VAL_CASE)
CASE (1,2)
  T_BOT_BC=VAL_T0; T_TOP_BC=VAL_T0
  E=VAL_T0; W=VAL_T0
CASE (3)
  T_BOT_BC=VAL_TBOT; T_TOP_BC=VAL_TTOP
  DO J=1,BASE_Y
    E(J)=VAL_TBOT+(VAL_TTOP-VAL_TBOT)*(J-1)/DBLE(BASE_Y-1)
    W(J)=E(J)
  END DO
END SELECT

! starting field
DO K=1,BASE_Z
 DO J=1,BASE_Y
  DO I=1,BASE_X
   vx=(I-0.5d0)*deltaX; vy=(J-0.5d0)*deltaY; vz=(K-0.5d0)*deltaZ
   SELECT CASE (VAL_CASE)
   CASE (1)
     vxi=(vx-0.5d0*deltaX)/vlx; vyi=(vy-0.5d0*deltaY)/vly; vzi=(vz-0.5d0*deltaZ)/vlz
     newA(I,J,K)=VAL_T0+VAL_AMP*SIN(vpi*vxi)*SIN(vpi*vyi)*SIN(vpi*vzi)
   CASE (2)
     IF (ABS(vx-vxc)<vhalf .and. ABS(vy-vyc)<vhalf .and. ABS(vz-vzc)<vhalf) THEN
       newA(I,J,K)=VAL_T0+VAL_AMP
     ELSE
       newA(I,J,K)=VAL_T0
     END IF
   CASE (3)
     newA(I,J,K)=E(J)
   END SELECT
   IF (I==1 .or. I==BASE_X .or. J==1 .or. J==BASE_Y .or. K==1 .or. K==BASE_Z) THEN
     IF (VAL_CASE==3) THEN
       newA(I,J,K)=E(J)
     ELSE
       newA(I,J,K)=VAL_T0
     END IF
   END IF
  END DO
 END DO
END DO
oldA=newA
Temp=newA
MAXTEMP=newA

OPEN(UNIT=987655,FILE='VALIDATION_LOG',STATUS='REPLACE')
WRITE(987655,'(A,I2)') 'case ',VAL_CASE
WRITE(987655,'(A,3I6)') 'cells ',BASE_X,BASE_Y,BASE_Z
WRITE(987655,'(A,3ES16.8)') 'cell size (m) ',deltaX,deltaY,deltaZ
WRITE(987655,'(A,ES16.8)') 'time step (s) ',deltaTime
WRITE(987655,'(A,I8,A,I8)') 'steps ',TIMESTEPS,' output every ',FREQ_WRITEOUT
WRITE(987655,'(A,ES16.8)') 'diffusivity (m^2/s) ',VAL_K/(VAL_RHO*VAL_CP)
WRITE(987655,'(A,4ES16.8)') 'T0, amplitude, Tbot, Ttop ',VAL_T0,VAL_AMP,VAL_TBOT,VAL_TTOP
WRITE(987655,'(A,2ES16.8)') 'cube width, center depth (m) ',VAL_CUBE,VAL_DEPTH
WRITE(987655,'(A)') 'TEMP record 1 is the normal starting geotherm (written before this'
WRITE(987655,'(A)') 'routine runs); record n+1 is the field after n*output-interval steps.'
CLOSE(987655)
END SUBROUTINE init_validation


!----------------------------------------------------------------------------!
! Called each step before prepare_heat_solve in validation mode:
! record_intrusion_flux and write_output (at output steps) reset kcond, cp
! and density from melt fraction and composition; put the constants back.
!----------------------------------------------------------------------------!
SUBROUTINE hold_validation_properties
USE run
IMPLICIT NONE
kcond=VAL_K
density=VAL_RHO
cp=VAL_CP
LatentDike=0.0d0
LatentCrock=0.0d0
END SUBROUTINE hold_validation_properties
