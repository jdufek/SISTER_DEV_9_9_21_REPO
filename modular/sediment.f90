!----------------------------------------------------------------------------!
! sedimentation (added 2026-12-20, design step 7): basins and calderas partly filled with sediment.
!
! INPUT (line after FEEDER_DIKE): SEDIMENT_FILL f (0-1; 0, the default, is off) and SEDIMENT_RATE (m/yr, default 0.001).
! Each step, after tectonics, intrusion and eruption, every column whose rock surface lies below its starting ground
! (SED_JREF: an extension basin, a flexural moat, a caldera after roof-down eruption) is filled toward
!   target = rock top + f * (starting ground - rock top)      (rows; the rock top is the ground minus the sediment
!                                                               rows at the top of the column)
! so f = 1 fills the depression to the starting ground and f = 0.5 half of it; deposition is limited by the supply,
! SEDIMENT_RATE (a fraction of a row is carried in SED_ACC; supply with no room left is not stored beyond one row).
! Columns at or above their starting ground (uplift, lava deposits, relief) get none.
! Sediment: material 6 (the porous near-surface unit: its MELTS tables, density and conductivity) with porosity
! SED_PHI (0.30, fresh sediment, water-filled), the upper-crust marker, the temperature of the surface (AIR_TEMP), no
! melt, the radiogenic heat of the rock below it; SEDMARK marks it (written to the file SEDIMENT with the fields).
! Load: each row of sediment that replaces air weighs rho_sed/rho_mantle rows of Airy subsidence (crystal densities of
! pressure.f90, litho_rho; rho_mantle is the density of the column's base cell: the mantle, or the deep crust of a
! grid without mantle rows). Local Airy (ELASTIC_THICKNESS 0): the column moves down one row each time that adds up to
! one (the base row leaves, air enters at the top); flexure (ELASTIC_THICKNESS > 0): the load joins the column's Airy
! deflection TECT_Q and tect_flexure spreads it along x and moves the columns (tectonics.f90), so the basin deepens as
! it fills (about 1/(1 - f*rho_sed/rho_mantle) times the unfilled depth when local). Compaction is not modeled.
! Writes SEDIMENT_INFO.
!----------------------------------------------------------------------------!
SUBROUTINE init_sediment
USE run
IMPLICIT NONE
DOUBLE PRECISION,EXTERNAL::litho_rho
SED_ON=(SEDIMENT_FILL>0.0 .AND. SEDIMENT_RATE>0.0)
IF (.NOT. SED_ON) RETURN
IF (NAIR<=0) THEN
 WRITE(*,*) 'init_sediment: sedimentation needs air rows above the ground (AIR_THICKNESS > 0)'
 STOP 1
END IF
IF (SED_RATE>0.0) WRITE(*,*) 'init_sediment: NOTE the old SED_RATE line (strip shift) still runs; set it to 0 with', &
   ' SEDIMENT_FILL'
ALLOCATE(SED_JREF(BASE_X,BASE_Z),SED_ACC(BASE_X,BASE_Z),SED_SC(BASE_X,BASE_Z),SED_NS(BASE_X,BASE_Z))
SED_JREF=JSRF
SED_ACC=0.0; SED_SC=0.0; SED_NS=0
OPEN(987679,FILE='SEDIMENT',form='unformatted')
OPEN(987678,FILE='SEDIMENT_INFO')
WRITE(987678,'(A,F6.3,A,ES10.3,A,F5.2)') '# SEDIMENT_FILL',SEDIMENT_FILL,'  SEDIMENT_RATE (m/yr)',SEDIMENT_RATE, &
   '  porosity',SED_PHI
WRITE(987678,'(A,F8.1,A,F8.1,A)') '# sediment density',litho_rho(6,SED_PHI,0.0D0),' kg/m3; base cell of the center column', &
   litho_rho(MaterialSwitch(BASE_X/2,1,BASE_Z/2),POROSITY(BASE_X/2,1,BASE_Z/2),LITHO_P(BASE_X/2,1,BASE_Z/2)/1.0e8),' kg/m3'
IF (ELASTIC_THICKNESS>0.0) THEN
 WRITE(987678,'(A,F9.1,A)') '# load: flexure, ELASTIC_THICKNESS',ELASTIC_THICKNESS,' m'
ELSE
 WRITE(987678,'(A)') '# load: local Airy'
END IF
WRITE(987678,'(A)') '# step time_yr sediment_km3 | center column: sediment_rows ground_row starting_ground_row '// &
   'rows_sunk_by_load(Airy)'
WRITE(*,'(A,F6.3,A,ES10.3,A)') ' init_sediment: SEDIMENT_FILL',SEDIMENT_FILL,', at most',SEDIMENT_RATE,' m/yr'
END SUBROUTINE init_sediment


SUBROUTINE sedimentation
USE run
IMPLICIT NONE
INTEGER::sI,sK,sJ,s_ns,s_jb,s_n,s_room,s_ev,s_jg
INTEGER::SRC(BASE_Y)
DOUBLE PRECISION::s_add,s_rs,s_rm
DOUBLE PRECISION,EXTERNAL::litho_rho
IF (.NOT. SED_ON) RETURN
IF (.NOT. ALLOCATED(TECT_G0)) THEN   ! tect_apply reads it (base gradient; tectonics sets it when on)
 ALLOCATE(TECT_G0(BASE_X,BASE_Z))
 TECT_G0=MAX(0.0D0,Temp(:,1,:)-Temp(:,2,:))
END IF
s_add=SEDIMENT_RATE*DeltaTime/(86400.0*365.0)/deltaY   ! supply this step (rows)
s_rs=litho_rho(6,SED_PHI,0.0D0)
s_ev=0
DO sK=1,BASE_Z
 DO sI=1,BASE_X
  s_jg=JSRF(sI,sK)                        ! ground (update_surface has run)
  s_ns=0                                  ! sediment rows at the top of the column
  DO sJ=s_jg,1,-1
   IF (SEDMARK(sI,sJ,sK)/=1) EXIT
   s_ns=s_ns+1
  END DO
  s_jb=s_jg-s_ns                   ! rock top
  IF (s_jb>=SED_JREF(sI,sK)) CYCLE
  s_room=NINT(REAL(s_jb)+SEDIMENT_FILL*REAL(SED_JREF(sI,sK)-s_jb))-s_jg
  IF (s_room<=0) THEN
   SED_ACC(sI,sK)=MIN(SED_ACC(sI,sK),1.0D0)
   CYCLE
  END IF
  SED_ACC(sI,sK)=SED_ACC(sI,sK)+s_add
  s_n=MIN(s_room,INT(SED_ACC(sI,sK)+1.0D-9))
  IF (s_n<=0) CYCLE
  SED_ACC(sI,sK)=SED_ACC(sI,sK)-REAL(s_n)
  IF (s_n==s_room) SED_ACC(sI,sK)=MIN(SED_ACC(sI,sK),1.0D0)
  DO sJ=s_jg+1,s_jg+s_n
   MaterialSwitch(sI,sJ,sK)=6
   MaterialSwitchReal(sI,sJ,sK)=6.0
   SEDMARK(sI,sJ,sK)=1
   UCMARK(sI,sJ,sK)=1
   POROSITY(sI,sJ,sK)=SED_PHI
   oldA(sI,sJ,sK)=AIR_TEMP
   newA(sI,sJ,sK)=AIR_TEMP
   Temp(sI,sJ,sK)=AIR_TEMP
   MAXTEMP(sI,sJ,sK)=AIR_TEMP
   MeltFracCrockN1(sI,sJ,sK)=0.0
   MeltFracCrockN2(sI,sJ,sK)=0.0
   MeltFracCrockN3(sI,sJ,sK)=0.0
   MeltFracDikeN1(sI,sJ,sK)=0.0
   MeltFracDikeN2(sI,sJ,sK)=0.0
   MeltFracDikeN3(sI,sJ,sK)=0.0
   IF (RADIOGENIC==1) HRAD(sI,sJ,sK)=HRAD(sI,s_jg,sK)
  END DO
  SED_CELLS=SED_CELLS+s_n
  ! load
  s_rm=litho_rho(MaterialSwitch(sI,1,sK),POROSITY(sI,1,sK),LITHO_P(sI,1,sK)/1.0e8)
  IF (ELASTIC_THICKNESS>0.0) THEN
   TECT_Q(sI,sK)=TECT_Q(sI,sK)+REAL(s_n)*s_rs/s_rm
  ELSE
   SED_SC(sI,sK)=SED_SC(sI,sK)+REAL(s_n)*s_rs/s_rm
   DO WHILE (SED_SC(sI,sK)>=1.0)          ! the column moves down one row: the base row leaves, air enters at the top
    SED_SC(sI,sK)=SED_SC(sI,sK)-1.0
    IF (MaterialSwitch(sI,BASE_Y,sK)/=AIR_MAT) THEN
     WRITE(*,*) 'sedimentation: the ground reached the top of the grid; more AIR_THICKNESS is needed'
     STOP 1
    END IF
    DO sJ=1,BASE_Y-1
     SRC(sJ)=sJ+1
    END DO
    SRC(BASE_Y)=BASE_Y
    CALL tect_apply(sI,sK,SRC,.FALSE.,.TRUE.)
    SED_NS(sI,sK)=SED_NS(sI,sK)+1
   END DO
  END IF
 END DO
END DO
IF (ELASTIC_THICKNESS>0.0) CALL tect_flexure(s_ev)
IF (MOD(ZZ,100)==0) THEN
 sI=BASE_X/2; sK=BASE_Z/2
 s_ns=0; s_jg=0
 DO sJ=BASE_Y,1,-1
  IF (SEDMARK(sI,sJ,sK)==1) s_ns=s_ns+1
  IF (s_jg==0 .AND. MaterialSwitch(sI,sJ,sK)/=AIR_MAT) s_jg=sJ
 END DO
 WRITE(987678,'(I8,F12.1,F12.3,3X,I6,2I6,I6)') ZZ,REAL(ZZ)*DeltaTime/(86400.0*365.0), &
    REAL(SED_CELLS)*deltaX*deltaY*deltaZ/1.0D9,s_ns,s_jg,SED_JREF(sI,sK),SED_NS(sI,sK)
 FLUSH(987678)
END IF
END SUBROUTINE sedimentation
