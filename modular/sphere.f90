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
!   (optional, 2026-12-24) box size x y z (m): a box (a sill) of NINT(size/d) cells along each axis instead of
!   the sphere, around the center cell (cells c-n/2+1 .. c-n/2+n); 0 0 0 or no line: the sphere
!   (optional, 2026-12-24) host temperature (C) and half-width (m): every rock cell (not magma, air or mantle)
!   within that distance of the center cell along each axis starts at that temperature (a warmed host);
!   0 or no line: the starting geotherm
!
! Output:
!   SPHERE_INFO      center cell, its position, number of sphere cells,
!                    equivalent radius, starting temperature
!   SPHERE_PROFILES  lines through the center along x, y (depth) and z after set-up
!                    (step 0) and every N steps: step, axis (1 x, 2 y, 3 z), cell
!                    index, temperature (C), melt fraction, material
!   SPHERE_MELT      every step: step, time (yr), melt volume of the material-2
!                    cells above the mantle (m3), melt volume of the other cells
!                    (m3), center temperature (C); (2026-12-24) then the eruptible melt
!                    (melt volume of material-2 cells with f > 0.4, m3) and the mean
!                    melt fraction of the cells that started as magma
!----------------------------------------------------------------------------!
SUBROUTINE init_sphere
USE run
IMPLICIT NONE
LOGICAL::sp_there
CHARACTER(LEN=200)::sp_label
INTEGER::sp_ios,sp_ncell
DOUBLE PRECISION::sp_r2,sp_dist2,sp_box(3),sp_th(2)
LOGICAL::sp_in

INQUIRE(FILE='SPHERE',EXIST=sp_there)
SPHERE=sp_there
IF (.NOT. sp_there) RETURN

OPEN(UNIT=987655,FILE='SPHERE',STATUS='OLD',ACTION='READ')
READ(987655,'(A)') sp_label; READ(987655,*,IOSTAT=sp_ios) SPHERE_RADIUS
READ(987655,'(A)') sp_label; READ(987655,*,IOSTAT=sp_ios) SPHERE_DEPTH
READ(987655,'(A)') sp_label; READ(987655,*,IOSTAT=sp_ios) SPHERE_EVERY
sp_box=0.0
READ(987655,'(A)',IOSTAT=sp_ios) sp_label
IF (sp_ios==0) READ(987655,*,IOSTAT=sp_ios) sp_box
IF (sp_ios/=0) sp_box=0.0
sp_th=0.0
IF (sp_ios==0) READ(987655,'(A)',IOSTAT=sp_ios) sp_label
IF (sp_ios==0) READ(987655,*,IOSTAT=sp_ios) sp_th
IF (sp_ios/=0) sp_th=0.0
CLOSE(987655)
IF (SPHERE_EVERY<1) SPHERE_EVERY=1

SPHERE_I=BASE_X/2
SPHERE_K=BASE_Z/2
SPHERE_J=NINT((ZSRF(SPHERE_I,SPHERE_K)-SPHERE_DEPTH)/deltaY+0.5)   ! below the ground of the center column

sp_r2=SPHERE_RADIUS**2
IF (SPHERE_RADIUS<=0.0) sp_r2=-1.0   ! (2026-12-18) radius <= 0: no sphere cells (a run with no intrusions)
SPHERE_NB=0
IF (MINVAL(sp_box)>0.0) SPHERE_NB=(/MAX(1,NINT(sp_box(1)/deltaX)),MAX(1,NINT(sp_box(2)/deltaY)),MAX(1,NINT(sp_box(3)/deltaZ))/)
ALLOCATE(SP_START(BASE_X,BASE_Y,BASE_Z)); SP_START=.FALSE.
sp_ncell=0
DO K=1,BASE_Z
 DO J=1,BASE_Y
  DO I=1,BASE_X
   sp_dist2=(REAL(I-SPHERE_I)*deltaX)**2+(REAL(J-SPHERE_J)*deltaY)**2+(REAL(K-SPHERE_K)*deltaZ)**2
   IF (SPHERE_NB(1)>0) THEN
    sp_in=(I-(SPHERE_I-SPHERE_NB(1)/2)>=1 .AND. I-(SPHERE_I-SPHERE_NB(1)/2)<=SPHERE_NB(1) .AND. &
           J-(SPHERE_J-SPHERE_NB(2)/2)>=1 .AND. J-(SPHERE_J-SPHERE_NB(2)/2)<=SPHERE_NB(2) .AND. &
           K-(SPHERE_K-SPHERE_NB(3)/2)>=1 .AND. K-(SPHERE_K-SPHERE_NB(3)/2)<=SPHERE_NB(3))
   ELSE
    sp_in=(sp_dist2<=sp_r2)
   END IF
   IF (sp_in) THEN
    SP_START(I,J,K)=.TRUE.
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

IF (sp_th(1)>0.0) THEN   ! (2026-12-24) warmed host around the center
 DO K=1,BASE_Z
  DO J=1,BASE_Y
   DO I=1,BASE_X
    IF (SP_START(I,J,K) .OR. MaterialSwitch(I,J,K)==AIR_MAT .OR. MaterialSwitch(I,J,K)==MANTLE_MAT) CYCLE
    IF (ABS(REAL(I-SPHERE_I))*deltaX>sp_th(2) .OR. ABS(REAL(J-SPHERE_J))*deltaY>sp_th(2) .OR. &
        ABS(REAL(K-SPHERE_K))*deltaZ>sp_th(2)) CYCLE
    oldA(I,J,K)=sp_th(1); newA(I,J,K)=sp_th(1); Temp(I,J,K)=sp_th(1)
   END DO
  END DO
 END DO
END IF

OPEN(UNIT=987656,FILE='SPHERE_INFO')
write(987656,'(A,3I6)') 'center cell I J K',SPHERE_I,SPHERE_J,SPHERE_K
write(987656,'(A,3F12.1)') 'center x, depth, z (m)',(REAL(SPHERE_I)-0.5)*deltaX,ZSRF(SPHERE_I,SPHERE_K)-(REAL(SPHERE_J)-0.5)*deltaY, &
     (REAL(SPHERE_K)-0.5)*deltaZ
write(987656,'(A,F12.1)') 'radius asked (m)',SPHERE_RADIUS
write(987656,'(A,3I6)') 'box cells x y z (0: sphere)',SPHERE_NB
write(987656,'(A,2F12.1)') 'host temperature (C), half-width (m) (0: geotherm)',sp_th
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
INTEGER::sp_i,sp_j,sp_k,sp_jmantle,sp_n0
DOUBLE PRECISION::sp_vmagma,sp_vhost,sp_dv,sp_verupt,sp_f0

sp_dv=deltaX*deltaY*deltaZ
sp_jmantle=INT((ZSURF-BASE_CRUST)/deltaY)
sp_vmagma=0.0
sp_vhost=0.0
sp_verupt=0.0; sp_f0=0.0; sp_n0=0
DO sp_k=1,BASE_Z
 DO sp_j=1,BASE_Y
  DO sp_i=1,BASE_X
   IF (MaterialSwitch(sp_i,sp_j,sp_k)==2) THEN
    sp_vmagma=sp_vmagma+MeltFracDikeN1(sp_i,sp_j,sp_k)*sp_dv
    IF (MeltFracDikeN1(sp_i,sp_j,sp_k)>0.4) sp_verupt=sp_verupt+MeltFracDikeN1(sp_i,sp_j,sp_k)*sp_dv
    IF (SP_START(sp_i,sp_j,sp_k)) THEN
     sp_f0=sp_f0+MeltFracDikeN1(sp_i,sp_j,sp_k); sp_n0=sp_n0+1
    END IF
   ELSE IF (MaterialSwitch(sp_i,sp_j,sp_k)/=MANTLE_MAT) THEN
    sp_vhost=sp_vhost+MeltFracCrockN1(sp_i,sp_j,sp_k)*sp_dv
   END IF
  END DO
 END DO
END DO
write(987658,'(I8,F14.1,2ES16.7,F12.4,ES16.7,F10.6)') sp_step,REAL(sp_step)*deltaTime/(3600.0*24.0*365.25),sp_vmagma, &
     sp_vhost,newA(SPHERE_I,SPHERE_J,SPHERE_K),sp_verupt,sp_f0/REAL(MAX(1,sp_n0))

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
