!----------------------------------------------------------------------------!
! setup_intrusion_schedule: Random-run switch, intrusion frequency and sill geometry
! Moved verbatim from Sisters_BIN_2.f90 lines 1004-1096 (commit 3a8d90d).
!----------------------------------------------------------------------------!
SUBROUTINE setup_intrusion_schedule
USE run
IMPLICIT NONE
!Convert Frequency Range to Frequency
!Switch for random run - NEW 8_9_21
!initialize
RANDOM_RUN=.FALSE.

IF (FLAG_RANDOM_RUN==1) THEN
RANDOM_RUN=.TRUE.
END IF


IF (RANDOM_RUN .eqv. .TRUE.) THEN
CALL RANDOM_SEED
CALL RANDOM_NUMBER(R2)
ELSE
R2=0.2
END IF



write(100001,*) 'R2 1:',R2


!JJ1 - for static tests
!R2=.5

!The bottom has been modified to the old state
!where the frequency of intrusion is more explicitly given by the 
!INPUT 2_2_25 JD


FREQUENCY=FREQUENCY_RANGE !INT(2*R2*FREQUENCY_RANGE)

!IF (FREQUENCY_RANGE==0) THEN
!FREQUENCY=100000000
!write(100001,*) '0',FREQUENCY
!END IF


!IF (FREQUENCY_RANGE==3) THEN
!FREQUENCY=81+INT(40.*R2)
!write(100001,*) '3',FREQUENCY
!END IF

!IF (FREQUENCY_RANGE==4) THEN
!FREQUENCY=41+INT(40.*R2)
!write(100001,*) '4',FREQUENCY
!END IF

!IF (FREQUENCY_RANGE==5) THEN
!FREQUENCY=26+INT(14.*R2)
!write(100001,*) '5',FREQUENCY
!END IF

!IF (FREQUENCY_RANGE==6) THEN
!FREQUENCY=17+INT(8.*R2)
!write(100001,*) '6',FREQUENCY
!END IF

!IF (FREQUENCY_RANGE==7) THEN
!FREQUENCY=12+INT(4.*R2)
!write(100001,*) '7',FREQUENCY
!END IF

!IF (FREQUENCY_RANGE==8) THEN
!FREQUENCY=8+INT(3.*R2)
!write(100001,*) '8',FREQUENCY
!END IF

WRITE(1001,200) BASE_X
WRITE(1002,200) BASE_Y
WRITE(1003,300) WIDTH
WRITE(1004,300) HEIGHT
WRITE(1005,200) FREQUENCY
WRITE(1006,300) DeltaTime
WRITE(1008,200) FREQ_WRITEOUT
WRITE(1010,200) TIMESTEPS
WRITE(1102,300) TECTONIC_RATE



TECTONIC_RATE=TECTONIC_RATE/(365.0*24.0*60.0*60.0)
SED_RATE=SED_RATE/(365.0*24.0*60.0*60.0)

PDIKE=INT(DIKE_WIDTH)/(INT(WIDTH)/BASE_X)
WRITE(1103,*)DIKE_WIDTH,INT(WIDTH)/BASE_X,PDIKE
!(2026-12-20) feeder dike only where the grid resolves it: the most whole x cells within FEEDER_WIDTH, at least
!FEEDER_MIN_CELLS of them
FEEDER_NX=INT(FEEDER_WIDTH/(WIDTH/REAL(BASE_X))+1.0D-6)
FEEDER_ON=(FEEDER_DIKE==1 .AND. FEEDER_NX>=FEEDER_MIN_CELLS)
IF (FEEDER_DIKE==1 .AND. .NOT. FEEDER_ON) WRITE(*,'(A,F7.1,A,F7.1,A,I2,A)') ' setup: FEEDER_DIKE ignored: x cells of', &
   WIDTH/REAL(BASE_X),' m; a feeder of at most',FEEDER_WIDTH,' m needs at least',FEEDER_MIN_CELLS,' cells across'
IF (FEEDER_ON) WRITE(*,'(A,I3,A,F7.1,A,F5.2,A)') ' setup: feeder dikes on,',FEEDER_NX,' cells thick (x,', &
   REAL(FEEDER_NX)*WIDTH/REAL(BASE_X),' m), z length',FEEDER_ZFRAC,' of the sill''s'

!Sill thickness in cells: nearest whole number (changed 2026-12-14; integer division gave 600/225 -> 2 cells)
SILL_WIDTH=MAX(1,NINT(SILL_THICKNESS/(HEIGHT/REAL(BASE_Y))))
SILL_P1=INT(SILL_LENGTH)/(INT(WIDTH)/BASE_X)
WRITE(1104,*)SILL_THICKNESS,INT(HEIGHT)/BASE_Y,SILL_WIDTH,SILL_LENGTH,INT(WIDTH)/BASE_X,SILL_P1


magmagradient=50


!Sill box in cell indices (added 2026-12-12). In mush mode (INPUT line 76 = 1) sill centers
!lie within START_WIDTH..START_WIDTH+INTRUSION_WIDTH (x) and START_WIDTHZ..START_WIDTHZ+
!INTRUSION_WIDTHZ (z), and the whole sill between START_DEPTH and START_DEPTH+INTRUSION_DEPTH.
INTRUDE_I1=CEILING(START_WIDTH/(WIDTH/BASE_X)-1.0d-6)
INTRUDE_I2=FLOOR((START_WIDTH+INTRUSION_WIDTH)/(WIDTH/BASE_X)+1.0d-6)
INTRUDE_K1=CEILING(START_WIDTHZ/(WIDTHZ/BASE_Z)-1.0d-6)
INTRUDE_K2=FLOOR((START_WIDTHZ+INTRUSION_WIDTHZ)/(WIDTHZ/BASE_Z)+1.0d-6)
INTRUDE_J2=JSURF-CEILING(START_DEPTH/(HEIGHT/BASE_Y)-1.0d-6)
INTRUDE_J1=JSURF+SILL_WIDTH-FLOOR((START_DEPTH+INTRUSION_DEPTH)/(HEIGHT/BASE_Y)+1.0d-6)
IF (INTRUDE_J1>INTRUDE_J2) INTRUDE_J1=INTRUDE_J2
write(1882883,'(A)') '# sill box (cells): center I, center K, top cell J; then one line per sill:'
write(1882883,'(6I6)') INTRUDE_I1,INTRUDE_I2,INTRUDE_K1,INTRUDE_K2,INTRUDE_J1,INTRUDE_J2
write(1882883,'(A)') '# step  center I  center K  bottom J  top J  length x (cells)  length z (cells)'

! formats used in this routine
200 FORMAT(I8)
300 FORMAT(1F40.15)
END SUBROUTINE setup_intrusion_schedule
