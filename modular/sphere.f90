!----------------------------------------------------------------------------!
! sphere: cooling of a sphere of melt, switched on by a file named SPHERE in
! the run folder (added 2026-12-18, branch sphere-cooling).
!
! With no SPHERE file nothing here runs and the model is unchanged.
! With one, after the normal set-up init_sphere turns every cell whose center
! lies within the given radius of the sphere center into sill magma exactly as
! intrude_dikes_sills does for a new sill cell: material 2, temperature
! DikeTemp (the material-2 liquidus), melt fraction 1. main.f90 then skips
! tectonic adjustment, intrusion and eruption, so the sphere cools by
! conduction with the model's own properties, melting curves and latent heat
! (the host can melt too). Everything else in the time step is unchanged.
!
! Grid: cell (I,J,K) has its center at x=(I-0.5)dx, y=(J-0.5)dy (J=1 bottom),
! z=(K-0.5)dz; depth = HEIGHT-y. The sphere center is the cell
! (BASE_X/2, J nearest the given depth, BASE_Z/2).
!
! SPHERE file (a label line before each value):
!   radius (m)
!   depth of the center below the surface (m)
!   profile output every N steps
!
! Output:
!   SPHERE_INFO      center cell, its position, number of sphere cells,
!                    equivalent radius, starting temperature
!   SPHERE_PROFILES  lines through the center along x, y (depth) and z after set-up
!                    (step 0) and every N steps: step, axis (1 x, 2 y, 3 z), cell
!                    index, temperature (C), melt fraction, material
!   SPHERE_MELT      every step: step, time (yr), melt volume of the material-2
!                    cells above the mantle (m3), melt volume of the other cells
!                    (m3), center temperature (C)
!----------------------------------------------------------------------------!
SUBROUTINE init_sphere
USE run
IMPLICIT NONE
LOGICAL::sp_there
CHARACTER(LEN=200)::sp_label
INTEGER::sp_ios,sp_ncell
DOUBLE PRECISION::sp_r2,sp_dist2

INQUIRE(FILE='SPHERE',EXIST=sp_there)
SPHERE=sp_there
IF (.NOT. sp_there) RETURN

OPEN(UNIT=987655,FILE='SPHERE',STATUS='OLD',ACTION='READ')
READ(987655,'(A)') sp_label; READ(987655,*,IOSTAT=sp_ios) SPHERE_RADIUS
READ(987655,'(A)') sp_label; READ(987655,*,IOSTAT=sp_ios) SPHERE_DEPTH
READ(987655,'(A)') sp_label; READ(987655,*,IOSTAT=sp_ios) SPHERE_EVERY
CLOSE(987655)
IF (SPHERE_EVERY<1) SPHERE_EVERY=1

SPHERE_I=BASE_X/2
SPHERE_K=BASE_Z/2
SPHERE_J=NINT((ZSRF(SPHERE_I,SPHERE_K)-SPHERE_DEPTH)/deltaY+0.5)   ! below the ground of the center column

sp_r2=SPHERE_RADIUS**2
IF (SPHERE_RADIUS<=0.0) sp_r2=-1.0   ! (2026-12-18) radius <= 0: no sphere cells (a run with no intrusions)
sp_ncell=0
DO K=1,BASE_Z
 DO J=1,BASE_Y
  DO I=1,BASE_X
   sp_dist2=(REAL(I-SPHERE_I)*deltaX)**2+(REAL(J-SPHERE_J)*deltaY)**2+(REAL(K-SPHERE_K)*deltaZ)**2
   IF (sp_dist2<=sp_r2) THEN
    sp_ncell=sp_ncell+1
    MaterialSwitch(I,J,K)=2
    oldA(I,J,K)=DikeTemp
    newA(I,J,K)=DikeTemp
    Temp(I,J,K)=DikeTemp
    MeltFracDikeN1(I,J,K)=1.0
    MeltFracDikeN2(I,J,K)=1.0
    MeltFracDikeN3(I,J,K)=1.0
   END IF
  END DO
 END DO
END DO

OPEN(UNIT=987656,FILE='SPHERE_INFO')
write(987656,'(A,3I6)') 'center cell I J K',SPHERE_I,SPHERE_J,SPHERE_K
write(987656,'(A,3F12.1)') 'center x, depth, z (m)',(REAL(SPHERE_I)-0.5)*deltaX,ZSRF(SPHERE_I,SPHERE_K)-(REAL(SPHERE_J)-0.5)*deltaY, &
     (REAL(SPHERE_K)-0.5)*deltaZ
write(987656,'(A,F12.1)') 'radius asked (m)',SPHERE_RADIUS
write(987656,'(A,I10)') 'sphere cells',sp_ncell
write(987656,'(A,F12.1)') 'equivalent radius (m)',(3.0*REAL(sp_ncell)*deltaX*deltaY*deltaZ/(4.0*3.14159265358979))**(1.0/3.0)
write(987656,'(A,F12.2)') 'starting temperature DikeTemp (C)',DikeTemp
write(987656,'(A,F12.1)') 'time step (yr)',deltaTime/(3600.0*24.0*365.25)
CLOSE(987656)

OPEN(UNIT=987657,FILE='SPHERE_PROFILES')
OPEN(UNIT=987658,FILE='SPHERE_MELT')
CALL sphere_output(0)
END SUBROUTINE init_sphere


SUBROUTINE sphere_output(sp_step)
USE run
IMPLICIT NONE
INTEGER,INTENT(IN)::sp_step
INTEGER::sp_i,sp_j,sp_k,sp_jmantle
DOUBLE PRECISION::sp_vmagma,sp_vhost,sp_dv

sp_dv=deltaX*deltaY*deltaZ
sp_jmantle=INT((ZSURF-BASE_CRUST)/deltaY)
sp_vmagma=0.0
sp_vhost=0.0
DO sp_k=1,BASE_Z
 DO sp_j=1,BASE_Y
  DO sp_i=1,BASE_X
   IF (MaterialSwitch(sp_i,sp_j,sp_k)==2) THEN
    sp_vmagma=sp_vmagma+MeltFracDikeN1(sp_i,sp_j,sp_k)*sp_dv
   ELSE IF (MaterialSwitch(sp_i,sp_j,sp_k)/=MANTLE_MAT) THEN
    sp_vhost=sp_vhost+MeltFracCrockN1(sp_i,sp_j,sp_k)*sp_dv
   END IF
  END DO
 END DO
END DO
write(987658,'(I8,F14.1,2ES16.7,F12.4)') sp_step,REAL(sp_step)*deltaTime/(3600.0*24.0*365.25),sp_vmagma,sp_vhost, &
     newA(SPHERE_I,SPHERE_J,SPHERE_K)

IF (MOD(sp_step,SPHERE_EVERY)/=0) RETURN
DO sp_i=1,BASE_X
 CALL sphere_line(sp_step,1,sp_i,sp_i,SPHERE_J,SPHERE_K)
END DO
DO sp_j=1,BASE_Y
 CALL sphere_line(sp_step,2,sp_j,SPHERE_I,sp_j,SPHERE_K)
END DO
DO sp_k=1,BASE_Z
 CALL sphere_line(sp_step,3,sp_k,SPHERE_I,SPHERE_J,sp_k)
END DO
FLUSH(987657)
FLUSH(987658)
END SUBROUTINE sphere_output


SUBROUTINE sphere_line(sp_step,sp_axis,sp_n,sp_i,sp_j,sp_k)
USE run
IMPLICIT NONE
INTEGER,INTENT(IN)::sp_step,sp_axis,sp_n,sp_i,sp_j,sp_k
DOUBLE PRECISION::sp_f
IF (MaterialSwitch(sp_i,sp_j,sp_k)==2 .OR. MaterialSwitch(sp_i,sp_j,sp_k)==MANTLE_MAT) THEN
 sp_f=MeltFracDikeN1(sp_i,sp_j,sp_k)
ELSE
 sp_f=MeltFracCrockN1(sp_i,sp_j,sp_k)
END IF
write(987657,'(I8,I3,I5,F12.4,F10.6,I4)') sp_step,sp_axis,sp_n,newA(sp_i,sp_j,sp_k),sp_f,MaterialSwitch(sp_i,sp_j,sp_k)
END SUBROUTINE sphere_line
