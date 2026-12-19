!----------------------------------------------------------------------------!
! Room for sills (added 2026-12-18, step 5: intrusion accommodation).
!
! A sill of SILL_WIDTH rows is placed in each column of its footprint. The
! room is made by (INPUT line SILL_ROOM: three weights up, down, side,
! normalized; default 0 1 0, the original behavior):
!   down: the column below the sill is pushed down; the lowest rows leave
!         the domain at the bottom.
!   up:   the column above the sill is pushed up; the ground rises into the
!         air and the top air rows leave the grid. Needs air above the
!         ground: cells that would lift the ground past the top row of the
!         grid are made down instead (counted in ROOM_UP_LOST).
!   side: the rock in the sill's rows is pushed along x, half to the west
!         and half to the east of the footprint, out through the x
!         boundaries (whole x-rows move; z does not). Only where the sill
!         rows lie below the ground across the whole x-row; otherwise those
!         rows are made up/down instead (ROOM_SIDE_LOST).
! A mix splits the SILL_WIDTH rows: the side share is the same for every
! column of a sill (a remainder of a cell is carried from sill to sill in
! ROOM_SIDE_ACC); the rest is split up/down in each column with the
! remainder carried in that column (ROOM_ACC), so every column takes exactly
! SILL_WIDTH new cells and, over many sills, the shares match the weights.
! The sill cells are contiguous: from bottom to top the down rows, the up
! rows, then the side rows (the side rows are the drawn sill rows, the
! up/down rows are added below them).
! The Moho moves with the material: the mantle is its own material
! (MANTLE_MAT), so room made down pushes the mantle and the Moho row down,
! room made up leaves them in place (update_surface finds JMOHO again).
!
! init_accommodation: checks and normalizes the weights, allocates the maps.
! write_accommodation (end of run): SILL_ROOM_MAP (I K up down side, cells,
! sill columns only) and SILL_ROOM_SUMMARY (totals and the two lost counts).
!----------------------------------------------------------------------------!
SUBROUTINE init_accommodation
USE run
IMPLICIT NONE
DOUBLE PRECISION::r_sum
IF (ROOM_UP<0.0 .OR. ROOM_DOWN<0.0 .OR. ROOM_SIDE<0.0) THEN
 WRITE(*,*) 'init_accommodation: SILL_ROOM weights must not be negative:',ROOM_UP,ROOM_DOWN,ROOM_SIDE
 STOP
END IF
r_sum=ROOM_UP+ROOM_DOWN+ROOM_SIDE
IF (r_sum<=0.0) THEN
 WRITE(*,*) 'init_accommodation: SILL_ROOM weights sum to zero'
 STOP
END IF
ROOM_UP=ROOM_UP/r_sum
ROOM_DOWN=ROOM_DOWN/r_sum
ROOM_SIDE=ROOM_SIDE/r_sum
IF (ROOM_UP>0.0 .AND. NAIR<1) WRITE(*,*) 'init_accommodation: SILL_ROOM up needs air above the ground; ', &
    'with AIR_THICKNESS 0 every sill is made room downward'
ALLOCATE(ROOM_ACC(BASE_X,BASE_Z),ROOM_UP_MAP(BASE_X,BASE_Z),ROOM_DOWN_MAP(BASE_X,BASE_Z),ROOM_SIDE_MAP(BASE_X,BASE_Z))
ROOM_ACC=0.0
ROOM_UP_MAP=0
ROOM_DOWN_MAP=0
ROOM_SIDE_MAP=0
END SUBROUTINE init_accommodation


SUBROUTINE write_accommodation
USE run
IMPLICIT NONE
INTEGER::wI,wK,wJ,w_up,w_dn,w_sd,w_n,w_top   ! (SUM is a variable of MODULE run, so totals by loop)
w_up=0
w_dn=0
w_sd=0
OPEN(987665,FILE='SILL_ROOM_MAP')
WRITE(987665,'(A)') '# I K up down side (cells of room made for sills in the column, whole run)'
DO wK=1,BASE_Z
 DO wI=1,BASE_X
  w_up=w_up+ROOM_UP_MAP(wI,wK)
  w_dn=w_dn+ROOM_DOWN_MAP(wI,wK)
  w_sd=w_sd+ROOM_SIDE_MAP(wI,wK)
  IF (ROOM_UP_MAP(wI,wK)+ROOM_DOWN_MAP(wI,wK)+ROOM_SIDE_MAP(wI,wK)>0) &
   WRITE(987665,'(5I8)') wI,wK,ROOM_UP_MAP(wI,wK),ROOM_DOWN_MAP(wI,wK),ROOM_SIDE_MAP(wI,wK)
 END DO
END DO
CLOSE(987665)
OPEN(987666,FILE='SILL_ROOM_SUMMARY')
WRITE(987666,'(A,3F8.4)') 'weights up down side      ',ROOM_UP,ROOM_DOWN,ROOM_SIDE
WRITE(987666,'(A,3I12)')  'cells up down side        ',w_up,w_dn,w_sd
WRITE(987666,'(A,I12)')   'up cells made down (top)  ',ROOM_UP_LOST
WRITE(987666,'(A,I12)')   'side rows made up/down    ',ROOM_SIDE_LOST
WRITE(987666,'(A,I12)')   'sill columns skipped      ',ROOM_COL_SKIP
CLOSE(987666)
! final ground and Moho row of every column (the Moho moves with the material)
OPEN(987667,FILE='MOHO_MAP')
WRITE(987667,'(A)') '# I K at the end: top rock row JSRF, Moho row JMOHO (top of the mantle marker joined to the bottom; '// &
  '0 = none), mantle cells in the column, highest mantle row (above JMOHO: mantle left above a sill)'
DO wK=1,BASE_Z
 DO wI=1,BASE_X
  w_n=0
  w_top=0
  DO wJ=1,BASE_Y
   IF (MaterialSwitch(wI,wJ,wK)==MANTLE_MAT) THEN
    w_n=w_n+1
    w_top=wJ
   END IF
  END DO
  WRITE(987667,'(6I8)') wI,wK,JSRF(wI,wK),JMOHO(wI,wK),w_n,w_top
 END DO
END DO
CLOSE(987667)
END SUBROUTINE write_accommodation
