!----------------------------------------------------------------------------!
! Ground surface of each column (added 2026-12-18, step 4: topography).
!
! init_surface: sets, for every column (I,K),
!   JSRF(I,K)  the top rock row (the rows above it are air),
!   ZSRF(I,K)  the height of the ground surface above the bottom (m),
!   JLOFF(I,K) how many rows the layering of the column sits below that of the
!              highest ground (0 everywhere for a flat surface),
!   JMOHO(I,K) the Moho row of the column (the last mantle row).
! Flat surface (TOPO_FILE none, the default): JSRF=JSURF, ZSRF=ZSURF, JLOFF=0
!   and JMOHO=INT((ZSURF-BASE_CRUST)/deltaY) in every column, which are the
!   values the code used before, so a flat run is unchanged.
! Topography (TOPO_FILE names a file): the file holds BASE_X*BASE_Z ground
!   elevations (m, any datum), read list-directed with I varying fastest, as
!   the TOPO file of the Chimborazo code. The highest ground is the top rock
!   row JSURF (AIR_THICKNESS below the top of the grid; at least one air row is
!   needed); every other column sits NINT((highest-TOPO)/deltaY) rows lower.
! LAYER_REFERENCE 0 (default): the Moho and crustal layer depths in INPUT are
!   below the local ground surface (the layering follows the topography);
!   1: below the highest ground (flat layers; low columns have thinner top
!   layers).
! In mush mode the sill box depths are below the ground at the box center
!   column: INTRUDE_J1/J2 are moved down by JBOXOFF rows.
! update_surface: after material has moved (tectonics, intrusion, eruption),
!   the Moho row of each column is found again from the mantle marker MANTLE
!   (it moves with the material), and, with air, the top rock row from the
!   air cells (JLOFF moves with the ground).
!----------------------------------------------------------------------------!
SUBROUTINE init_surface
USE run
IMPLICIT NONE
INTEGER::sI,sK,s_ios,s_ic,s_kc
DOUBLE PRECISION::s_tmax
DOUBLE PRECISION,ALLOCATABLE,DIMENSION(:,:)::TOPO

IF (LAYER_REFERENCE<0 .OR. LAYER_REFERENCE>1) THEN
 WRITE(*,*) 'init_surface: LAYER_REFERENCE must be 0 or 1; INPUT has',LAYER_REFERENCE
 STOP 1
END IF
ALLOCATE(JSRF(BASE_X,BASE_Z),ZSRF(BASE_X,BASE_Z),JLOFF(BASE_X,BASE_Z),JMOHO(BASE_X,BASE_Z))

s_tmax=0.0
IF (USE_TOPO) THEN
 IF (NAIR<1) THEN
  WRITE(*,*) 'init_surface: a TOPO file needs at least one air row (AIR_THICKNESS >= one cell)'
  STOP 1
 END IF
 ALLOCATE(TOPO(BASE_X,BASE_Z))
 OPEN(770001,FILE=TRIM(TOPO_FILE),STATUS='OLD',IOSTAT=s_ios)
 IF (s_ios/=0) THEN
  WRITE(*,*) 'init_surface: cannot open the TOPO file ',TRIM(TOPO_FILE)
  STOP 1
 END IF
 READ(770001,*,IOSTAT=s_ios) TOPO
 CLOSE(770001)
 IF (s_ios/=0) THEN
  WRITE(*,*) 'init_surface: the TOPO file must hold BASE_X*BASE_Z values',BASE_X,BASE_Z
  STOP 1
 END IF
 s_tmax=MAXVAL(TOPO)
 DO sK=1,BASE_Z
  DO sI=1,BASE_X
   JSRF(sI,sK)=JSURF-NINT((s_tmax-TOPO(sI,sK))/deltaY)
  END DO
 END DO
ELSE
 JSRF=JSURF
END IF

DO sK=1,BASE_Z
 DO sI=1,BASE_X
  ZSRF(sI,sK)=ZSURF-REAL(JSURF-JSRF(sI,sK))*deltaY
  IF (LAYER_REFERENCE==0) THEN
   JLOFF(sI,sK)=JSURF-JSRF(sI,sK)
  ELSE
   JLOFF(sI,sK)=0
  END IF
  JMOHO(sI,sK)=INT((ZSURF-BASE_CRUST)/deltaY)-JLOFF(sI,sK)
 END DO
END DO

IF (MINVAL(JSRF)<2) THEN
 WRITE(*,*) 'init_surface: the lowest ground is below row 2; relief too large for the grid'
 STOP 1
END IF
IF (MINVAL(JMOHO)<1 .OR. ANY(JMOHO>=JSRF)) THEN
 WRITE(*,*) 'init_surface: the Moho (BASE_CRUST',BASE_CRUST,') is below the grid or above the ground in some column;', &
   ' Moho rows',MINVAL(JMOHO),MAXVAL(JMOHO)
 STOP 1
END IF
! mantle marker: rows 1..JMOHO of each column (2026-12-18); it moves with the material from here on
ALLOCATE(MANTLE(BASE_X,BASE_Y,BASE_Z))
MANTLE=0
DO sK=1,BASE_Z
 DO sI=1,BASE_X
  MANTLE(sI,1:JMOHO(sI,sK),sK)=1
 END DO
END DO

! mush box: depths below the ground at the box center column
s_ic=MAX(1,MIN(BASE_X,(INTRUDE_I1+INTRUDE_I2)/2))
s_kc=MAX(1,MIN(BASE_Z,(INTRUDE_K1+INTRUDE_K2)/2))
JBOXOFF=JSURF-JSRF(s_ic,s_kc)
INTRUDE_J1=INTRUDE_J1-JBOXOFF
INTRUDE_J2=INTRUDE_J2-JBOXOFF

OPEN(987663,FILE='SURFACE_INFO')
WRITE(987663,'(A,L2,2X,A)') 'topography from file',USE_TOPO,TRIM(TOPO_FILE)
WRITE(987663,'(A,I2,A)') 'LAYER_REFERENCE ',LAYER_REFERENCE,'  (0 layers below the local ground, 1 below the highest ground)'
WRITE(987663,'(A,2I6)') 'top rock row, lowest and highest ground ',MINVAL(JSRF),MAXVAL(JSRF)
WRITE(987663,'(A,F10.1)') 'relief (m) ',REAL(MAXVAL(JSRF)-MINVAL(JSRF))*deltaY
WRITE(987663,'(A,2I6)') 'Moho row, lowest and highest ',MINVAL(JMOHO),MAXVAL(JMOHO)
WRITE(987663,'(A,I6)') 'mush box rows moved down by ',JBOXOFF
WRITE(987663,'(A)') '# I K top rock row  ground height above the bottom (m)  Moho row'
DO sK=1,BASE_Z
 DO sI=1,BASE_X
  WRITE(987663,'(3I6,F12.1,I6)') sI,sK,JSRF(sI,sK),ZSRF(sI,sK),JMOHO(sI,sK)
 END DO
END DO
CLOSE(987663)
IF (ALLOCATED(TOPO)) DEALLOCATE(TOPO)
END SUBROUTINE init_surface


SUBROUTINE update_surface
USE run
IMPLICIT NONE
INTEGER::uI,uK,uJ,u_new
! Moho row of each column: top of the mantle marker at the bottom of the column (2026-12-18). The Moho moves
! with the material (pushed down by sills, carried by tectonics), not with the ground.
DO uK=1,BASE_Z
 DO uI=1,BASE_X
  u_new=0
  DO uJ=1,BASE_Y
   IF (MANTLE(uI,uJ,uK)/=1) EXIT
   u_new=uJ
  END DO
  JMOHO(uI,uK)=u_new
 END DO
END DO
IF (NAIR<=0) RETURN
DO uK=1,BASE_Z
 DO uI=1,BASE_X
  u_new=1
  DO uJ=BASE_Y,1,-1
   IF (MaterialSwitch(uI,uJ,uK)/=AIR_MAT) THEN
    u_new=uJ
    EXIT
   END IF
  END DO
  IF (u_new/=JSRF(uI,uK)) THEN
   JLOFF(uI,uK)=JLOFF(uI,uK)-(u_new-JSRF(uI,uK))   ! the depth reference of the layering moves with the ground
   JSRF(uI,uK)=u_new
   ZSRF(uI,uK)=ZSURF-REAL(JSURF-u_new)*deltaY
  END IF
 END DO
END DO
END SUBROUTINE update_surface
