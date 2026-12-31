!----------------------------------------------------------------------------!
! Surface erosion by diffusion (added 2026-12-30, relief step 2).
!
! INPUT (optional line after ERUPT_RULE): EROSION_KAPPA (m2/yr; 0, the default,
! is off). The ground height h of each column (its top rock row JSRF plus a
! carried fraction of a cell, EROS_ACC) diffuses each step:
!     dh/dt = kappa (d2h/dx2 + d2h/dz2)
! (Culling 1960; Hanks et al. 1984; hillslope creep kappa ~ 1e-4 to 1e-2
! m2/yr, landscape scale with river transport ~ 1e2 to 1e4 m2/yr, e.g.
! Avouac and Burov 1996). At 100 m cells and 100 kyr only kappa of ~10 or
! more changes anything. Explicit steps, split into sub-steps when
! kappa dt (1/dx2 + 1/dz2) > 0.45 so the scheme stays stable. No flux
! through the grid sides: the volume is conserved within the grid.
! Whole cells follow the height: where EROS_ACC reaches +1/2 a cell of
! sediment is laid on the ground (material 6, porosity SED_PHI, sediment and
! upper-crust markers, the air temperature, the radiogenic heat of the cell
! below, as sed_fill of sediment.f90); where it reaches -1/2 the top rock cell
! becomes air (as init_air). A deposit on a column whose ground is at the
! grid top leaves the grid (EROS_LOST). The surface moves with everything
! else (sills, eruptions, tectonics, sedimentation): EROS_ACC is only the
! fraction of a cell each column carries, so erosion acts on whatever relief
! there is, tectonic or volcanic. No isostatic response to the unloading or
! the deposits (as for the uplift over sills). With SEDIMENT_FILL off the
! deposits keep their porosity (no compaction; the pore-water heat
! properties are applied only when sedimentation is on).
! Writes EROSION_INFO (settings, then per step: cells eroded, deposited,
! lost at the top, and the relief).
!----------------------------------------------------------------------------!
SUBROUTINE init_erosion
USE run
IMPLICIT NONE
EROS_ON=(EROS_KAPPA>0.0)
IF (.NOT. EROS_ON) RETURN
IF (NAIR<=0) THEN
 WRITE(*,*) 'init_erosion: erosion needs air rows above the ground (AIR_THICKNESS > 0)'
 STOP 1
END IF
ALLOCATE(EROS_ACC(BASE_X,BASE_Z))
EROS_ACC=0.0
! sub-steps for stability of the explicit 2-D scheme
EROS_NSUB=MAX(1,CEILING(EROS_KAPPA*DeltaTime/(86400.0D0*365.0D0)*(1.0D0/deltaX**2+1.0D0/deltaZ**2)/0.45D0))
OPEN(987681,FILE='EROSION_INFO')
WRITE(987681,'(A,ES11.4,A,I4)') '# EROSION_KAPPA (m2/yr)',EROS_KAPPA,'  sub-steps per time step',EROS_NSUB
WRITE(987681,'(A)') '# step time_yr cells_eroded cells_deposited cells_lost_at_top (this step) | '// &
   'ground row min max | totals eroded deposited lost'
WRITE(*,'(A,ES11.4,A,I4,A)') ' init_erosion: kappa',EROS_KAPPA,' m2/yr,',EROS_NSUB,' sub-steps'
END SUBROUTINE init_erosion


SUBROUTINE erosion
USE run
IMPLICIT NONE
INTEGER::eI,eK,eJ,e_s,e_ne,e_nd,e_nl,e_top
DOUBLE PRECISION::e_ax,e_az,e_h(BASE_X,BASE_Z),e_d(BASE_X,BASE_Z)
IF (.NOT. EROS_ON) RETURN
e_ax=EROS_KAPPA*DeltaTime/(86400.0D0*365.0D0)/DBLE(EROS_NSUB)/deltaX**2
e_az=EROS_KAPPA*DeltaTime/(86400.0D0*365.0D0)/DBLE(EROS_NSUB)/deltaZ**2
! height in rows (deltaX, deltaZ and deltaY enter through the coefficients only: h is in rows, the gradients in rows
! per cell, so kappa dt/dx2 is the right factor for a height in any unit)
DO eK=1,BASE_Z
 DO eI=1,BASE_X
  e_h(eI,eK)=DBLE(JSRF(eI,eK))+EROS_ACC(eI,eK)
 END DO
END DO
DO e_s=1,EROS_NSUB
 ! no flux through the sides: a missing neighbor counts as the column itself
 DO eK=1,BASE_Z
  DO eI=1,BASE_X
   e_d(eI,eK)=e_ax*(e_h(MAX(eI-1,1),eK)-2.0D0*e_h(eI,eK)+e_h(MIN(eI+1,BASE_X),eK)) &
             +e_az*(e_h(eI,MAX(eK-1,1))-2.0D0*e_h(eI,eK)+e_h(eI,MIN(eK+1,BASE_Z)))
  END DO
 END DO
 e_h=e_h+e_d
END DO
e_ne=0
e_nd=0
e_nl=0
DO eK=1,BASE_Z
 DO eI=1,BASE_X
  EROS_ACC(eI,eK)=e_h(eI,eK)-DBLE(JSRF(eI,eK))
  e_top=JSRF(eI,eK)   ! top rock row as cells are added or removed (update_surface then sets JSRF, JLOFF, ZSRF)
  ! deposits: sediment cells on top of the ground
  DO WHILE (EROS_ACC(eI,eK)>=0.5D0)
   EROS_ACC(eI,eK)=EROS_ACC(eI,eK)-1.0D0
   eJ=e_top+1
   IF (eJ>BASE_Y) THEN
    e_nl=e_nl+1          ! the ground is at the grid top: the deposit leaves the grid
    CYCLE
   END IF
   MaterialSwitch(eI,eJ,eK)=6
   MaterialSwitchReal(eI,eJ,eK)=6.0
   SEDMARK(eI,eJ,eK)=1
   UCMARK(eI,eJ,eK)=1
   POROSITY(eI,eJ,eK)=SED_PHI
   oldA(eI,eJ,eK)=AIR_TEMP
   newA(eI,eJ,eK)=AIR_TEMP
   Temp(eI,eJ,eK)=AIR_TEMP
   MAXTEMP(eI,eJ,eK)=AIR_TEMP
   MeltFracCrockN1(eI,eJ,eK)=0.0
   MeltFracCrockN2(eI,eJ,eK)=0.0
   MeltFracCrockN3(eI,eJ,eK)=0.0
   MeltFracDikeN1(eI,eJ,eK)=0.0
   MeltFracDikeN2(eI,eJ,eK)=0.0
   MeltFracDikeN3(eI,eJ,eK)=0.0
   IF (RADIOGENIC==1) HRAD(eI,eJ,eK)=HRAD(eI,eJ-1,eK)
   IF (CHAMBER_MODE==1) THEN
    PEX(eI,eJ,eK)=0.0; CHW(eI,eJ,eK)=0.0; CHC(eI,eJ,eK)=0.0; CHNEW(eI,eJ,eK)=.FALSE.; CHSV(eI,eJ,eK)=0.0
   END IF
   e_top=eJ
   e_nd=e_nd+1
  END DO
  ! erosion: the top rock cell becomes air (never below row 2)
  DO WHILE (EROS_ACC(eI,eK)<-0.5D0 .AND. e_top>2)
   EROS_ACC(eI,eK)=EROS_ACC(eI,eK)+1.0D0
   eJ=e_top
   MaterialSwitch(eI,eJ,eK)=AIR_MAT
   MaterialSwitchReal(eI,eJ,eK)=REAL(AIR_MAT)
   SEDMARK(eI,eJ,eK)=0
   POROSITY(eI,eJ,eK)=1.0
   oldA(eI,eJ,eK)=AIR_TEMP
   newA(eI,eJ,eK)=AIR_TEMP
   Temp(eI,eJ,eK)=AIR_TEMP
   MeltFracCrockN1(eI,eJ,eK)=0.0
   MeltFracCrockN2(eI,eJ,eK)=0.0
   MeltFracCrockN3(eI,eJ,eK)=0.0
   MeltFracDikeN1(eI,eJ,eK)=0.0
   MeltFracDikeN2(eI,eJ,eK)=0.0
   MeltFracDikeN3(eI,eJ,eK)=0.0
   IF (CHAMBER_MODE==1) THEN
    PEX(eI,eJ,eK)=0.0; CHW(eI,eJ,eK)=0.0; CHC(eI,eJ,eK)=0.0; CHNEW(eI,eJ,eK)=.FALSE.; CHSV(eI,eJ,eK)=0.0
   END IF
   e_top=eJ-1
   e_ne=e_ne+1
  END DO
  ! (each cell added or removed moved EROS_ACC by one, so it is relative to the new top row; a deposit lost at
  ! the grid top took its cell of height with it)
 END DO
END DO
EROS_CELLS_OUT=EROS_CELLS_OUT+e_ne
EROS_CELLS_IN=EROS_CELLS_IN+e_nd
EROS_LOST=EROS_LOST+e_nl
WRITE(987681,'(I8,F12.1,3I8,2I6,3I10)') ZZ,DBLE(ZZ)*DeltaTime/(86400.0D0*365.0D0),e_ne,e_nd,e_nl, &
   MINVAL(JSRF),MAXVAL(JSRF),EROS_CELLS_OUT,EROS_CELLS_IN,EROS_LOST
END SUBROUTINE erosion
