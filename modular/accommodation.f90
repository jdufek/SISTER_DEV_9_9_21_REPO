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
!         (2026-12-30) Now the ground is not capped: once the air of a
!         column is used up, the top rock rows leave the grid, as the
!         lowest rows do for room made down (ROOM_TOP_OUT; the top row is
!         held at the air temperature). Only up rows that would put the
!         sill itself above the top row are made down (ROOM_UP_LOST).
!   side: the rock in the sill's rows is pushed along x, half to the west
!         and half to the east of the footprint, out through the x
!         boundaries (whole x-rows move; z does not). Only where the sill
!         rows lie below the ground across the whole x-row; otherwise those
!         rows are made up/down instead (ROOM_SIDE_LOST).
!         (2026-12-30) A share ROOM_SIDE_Z of the side rows (optional 4th
!         value of SILL_ROOM; default 0.5 without tectonics, 0 with) is
!         pushed along z instead, half south and half north, out through
!         the z boundaries (whole z-rows move), under the same rule for the
!         ground across each z-row; z rows that fail it go along x if x is
!         allowed (ROOM_SIDEZ_MOVED), else up/down.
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
! eruption room (step 6)
IF (EROOM_FLOOR<0.0 .OR. EROOM_ROOF<0.0 .OR. EROOM_SIDE<0.0) THEN
 WRITE(*,*) 'init_accommodation: ERUPT_ROOM weights must not be negative:',EROOM_FLOOR,EROOM_ROOF,EROOM_SIDE
 STOP
END IF
r_sum=EROOM_FLOOR+EROOM_ROOF+EROOM_SIDE
ERUPT_CLOSE=(r_sum>0.0)
IF (ERUPT_CLOSE) THEN
 EROOM_FLOOR=EROOM_FLOOR/r_sum
 EROOM_ROOF=EROOM_ROOF/r_sum
 EROOM_SIDE=EROOM_SIDE/r_sum
END IF
IF (EROOM_ROOF>0.0 .AND. NAIR<1) WRITE(*,*) 'init_accommodation: ERUPT_ROOM roof > 0 with AIR_THICKNESS 0: ', &
    'the top rock row refills the column, so the ground does not subside and rock is added at the top'
IF (EFF_EXP==1 .AND. NAIR<1) WRITE(*,*) 'init_accommodation: effusive deposits are built on top of the ground; ', &
    'with AIR_THICKNESS 0 there is no room and they are counted as lost'
ALLOCATE(EROOM_F_MAP(BASE_X,BASE_Z),EROOM_R_MAP(BASE_X,BASE_Z),EROOM_S_MAP(BASE_X,BASE_Z),EROOM_DEP_MAP(BASE_X,BASE_Z))
ALLOCATE(DEP_ACC(BASE_X,BASE_Z))
EROOM_F_MAP=0
EROOM_R_MAP=0
EROOM_S_MAP=0
EROOM_DEP_MAP=0
DEP_ACC=0.0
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
DOUBLE PRECISION::w_car   ! carried deposit fractions (step 6)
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
WRITE(987666,'(A,I12)')   'rock cells out the top    ',ROOM_TOP_OUT   ! (2026-12-30)
WRITE(987666,'(A,I12)')   'side rows made up/down    ',ROOM_SIDE_LOST
WRITE(987666,'(A,F8.4)')  'side share along z (input)',ROOM_SIDE_Z          ! (2026-12-30)
WRITE(987666,'(A,I12)')   'side rows along z         ',ROOM_SIDEZ_N
WRITE(987666,'(A,I12)')   'z side rows made along x  ',ROOM_SIDEZ_MOVED
WRITE(987666,'(A,I12)')   'sill columns skipped      ',ROOM_COL_SKIP
IF (FEEDER_ON) THEN   ! (2026-12-20)
 WRITE(987666,'(A,I12)')  'feeder dike cells placed  ',FEEDER_CELLS
 WRITE(987666,'(A,I12)')  'feeder dike rows no room  ',FEEDER_NOROOM
 WRITE(987666,'(A,I12)')  'feeder cells skipped (mantle/air)',FEEDER_SKIP
END IF
CLOSE(987666)
! eruption room and effusive deposits (step 6)
OPEN(987668,FILE='ERUPT_ROOM_MAP')
WRITE(987668,'(A)') '# I K floor-up roof-down sides-in (cells closed after eruptions) deposit (effusive cells added on top), whole run'
DO wK=1,BASE_Z
 DO wI=1,BASE_X
  IF (EROOM_F_MAP(wI,wK)+EROOM_R_MAP(wI,wK)+EROOM_S_MAP(wI,wK)+EROOM_DEP_MAP(wI,wK)>0) &
   WRITE(987668,'(6I8)') wI,wK,EROOM_F_MAP(wI,wK),EROOM_R_MAP(wI,wK),EROOM_S_MAP(wI,wK),EROOM_DEP_MAP(wI,wK)
 END DO
END DO
CLOSE(987668)
OPEN(987666,FILE='SILL_ROOM_SUMMARY',POSITION='APPEND')
WRITE(987666,'(A,3F8.4)') 'eruption weights floor roof side ',EROOM_FLOOR,EROOM_ROOF,EROOM_SIDE
WRITE(987666,'(A,I12)')   'eruption side cells closed from the roof ',EROOM_SIDE_LOST
WRITE(987666,'(A,I12)')   'deposit cells lost at the grid top       ',EROOM_DEP_LOST
w_car=0.0
DO wK=1,BASE_Z
 DO wI=1,BASE_X
  w_car=w_car+DEP_ACC(wI,wK)
 END DO
END DO
WRITE(987666,'(A,F12.4)') 'deposit cells carried (fractions)       ',w_car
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
