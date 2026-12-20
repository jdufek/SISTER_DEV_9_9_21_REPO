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
! SED_PHI (0.30 at deposition, water-filled; compacting with burial, below), the upper-crust marker, the temperature of the surface (AIR_TEMP), no
! melt, the radiogenic heat of the rock below it; SEDMARK marks it (written to the file SEDIMENT with the fields).
! Load: each row of sediment that replaces air weighs rho_sed/rho_mantle rows of Airy subsidence (crystal densities of
! pressure.f90, litho_rho; rho_mantle is the density of the column's base cell: the mantle, or the deep crust of a
! grid without mantle rows). Local Airy (ELASTIC_THICKNESS 0): the column moves down one row each time that adds up to
! one (the base row leaves, air enters at the top); flexure (ELASTIC_THICKNESS > 0): the load joins the column's Airy
! deflection TECT_Q and tect_flexure spreads it along x and moves the columns (tectonics.f90), so the basin deepens as
! it fills (about 1/(1 - f*rho_sed/rho_mantle) times the unfilled depth when local).
! (2026-12-20) Compaction: buried sediment takes the starting crust's porosity-depth law (init_properties; sed_porosity),
! at most SED_PHI and never increasing; grains are conserved: the grain gained by the fixed-size cells is given back
! by removing a sediment row when it adds up to that row's grains, so the layer thins and the net load change is the
! expelled water. Pore water: the heat solve sees the grains mixed with water
! (sed_pore_water: density, heat capacity, conductivity); the pressure and the load already counted it.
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
ALLOCATE(SED_JREF(BASE_X,BASE_Z),SED_ACC(BASE_X,BASE_Z),SED_SC(BASE_X,BASE_Z),SED_NS(BASE_X,BASE_Z),SED_CG(BASE_X,BASE_Z))
SED_JREF=JSRF
SED_ACC=0.0; SED_SC=0.0; SED_NS=0; SED_CG=0.0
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
WRITE(987678,'(A)') '# step time_yr sediment_km3 (deposited) | center column: sediment_rows ground_row starting_ground_row '// &
   'rows_sunk_by_load(Airy) | grains deposited_km3 in_domain_km3 (less what left through the x sides), rows removed by compaction'
WRITE(*,'(A,F6.3,A,ES10.3,A)') ' init_sediment: SEDIMENT_FILL',SEDIMENT_FILL,', at most',SEDIMENT_RATE,' m/yr'
END SUBROUTINE init_sediment


SUBROUTINE sedimentation
USE run
IMPLICIT NONE
INTEGER::sI,sK,sJ,s_ns,s_n,s_ev,s_jg,s_r
INTEGER::SRC(BASE_Y)
DOUBLE PRECISION::s_add,s_rs,s_rm,s_load,s_phi,s_gr
DOUBLE PRECISION,EXTERNAL::litho_rho,sed_porosity
IF (.NOT. SED_ON) RETURN
IF (.NOT. ALLOCATED(TECT_G0)) THEN   ! tect_apply reads it (base gradient; tectonics sets it when on)
 ALLOCATE(TECT_G0(BASE_X,BASE_Z))
 TECT_G0=MAX(0.0D0,Temp(:,1,:)-Temp(:,2,:))
END IF
! a cell is sediment only while it is material 6: a sill, dike or deposit written over a marked cell (the sill's
! push-down copies the rows above it into the rows it then fills) leaves the mark behind, which would count the sill as
! sediment (and let compaction remove it as a sediment row)
WHERE (MaterialSwitch/=6) SEDMARK=0
s_add=SEDIMENT_RATE*DeltaTime/(86400.0*365.0)/deltaY   ! supply this step (rows)
s_rs=litho_rho(6,SED_PHI,0.0D0)
s_ev=0
DO sK=1,BASE_Z
 DO sI=1,BASE_X
  s_rm=litho_rho(MaterialSwitch(sI,1,sK),POROSITY(sI,1,sK),LITHO_P(sI,1,sK)/1.0e8)   ! base cell (compensation)
  s_load=0.0
  ! compaction: buried sediment takes the porosity of the starting crust's depth law (init_properties) at its depth
  ! below the ground of its column, never more than SED_PHI and never increasing. Grains are conserved: the porosity
  ! lost (grain gained by the fixed-size cells, SED_CG, in cells of grain) is given back by removing a sediment row
  ! (the most compacted, the deepest of equals; the column above moves down one row, air enters at the top) each time
  ! it reaches that row's grain content 1-phi. The load follows the mass: + grain gain, - the removed cell, so the
  ! net is the expelled pore water (1000 kg/m3 times the volume lost) leaving the column.
  DO sJ=1,JSRF(sI,sK)
   IF (SEDMARK(sI,sJ,sK)/=1) CYCLE
   s_phi=MIN(POROSITY(sI,sJ,sK),sed_porosity(ZSRF(sI,sK)-REAL(sJ)*deltaY))
   IF (s_phi<POROSITY(sI,sJ,sK)) THEN
    s_load=s_load+(POROSITY(sI,sJ,sK)-s_phi)*(litho_rho(6,0.0D0,LITHO_P(sI,sJ,sK)/1.0e8)-1000.0)/s_rm
    SED_CG(sI,sK)=SED_CG(sI,sK)+(POROSITY(sI,sJ,sK)-s_phi)
    POROSITY(sI,sJ,sK)=s_phi
   END IF
  END DO
  DO
   s_r=0; s_gr=2.0
   DO sJ=1,BASE_Y
    IF (SEDMARK(sI,sJ,sK)/=1 .OR. MaterialSwitch(sI,sJ,sK)==AIR_MAT) CYCLE
    IF (POROSITY(sI,sJ,sK)<s_gr) THEN
     s_r=sJ; s_gr=POROSITY(sI,sJ,sK)
    END IF
   END DO
   IF (s_r==0) EXIT
   IF (SED_CG(sI,sK)<1.0-POROSITY(sI,s_r,sK)-1.0D-12) EXIT
   SED_CG(sI,sK)=SED_CG(sI,sK)-(1.0-POROSITY(sI,s_r,sK))
   s_load=s_load-litho_rho(6,POROSITY(sI,s_r,sK),LITHO_P(sI,s_r,sK)/1.0e8)/s_rm
   DO sJ=1,BASE_Y
    SRC(sJ)=sJ
   END DO
   DO sJ=s_r,BASE_Y-1
    SRC(sJ)=sJ+1
   END DO
   CALL tect_apply(sI,sK,SRC,.FALSE.,.FALSE.)
   SED_THIN=SED_THIN+1
  END DO
  CALL sed_deposit(sI,sK,s_n)
  s_load=s_load+REAL(s_n)*s_rs/s_rm
  IF (s_load==0.0) CYCLE
  ! load
  IF (ELASTIC_THICKNESS>0.0) THEN
   TECT_Q(sI,sK)=TECT_Q(sI,sK)+s_load
  ELSE
   SED_SC(sI,sK)=SED_SC(sI,sK)+s_load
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
   DO WHILE (SED_SC(sI,sK)<=-1.0)         ! load removed (expelled water): the column moves up one row, base inflow
    SED_SC(sI,sK)=SED_SC(sI,sK)+1.0
    IF (MaterialSwitch(sI,BASE_Y,sK)/=AIR_MAT) THEN
     WRITE(*,*) 'sedimentation: the ground reached the top of the grid; more AIR_THICKNESS is needed'
     STOP 1
    END IF
    SRC(1)=1
    DO sJ=2,BASE_Y
     SRC(sJ)=sJ-1
    END DO
    CALL tect_apply(sI,sK,SRC,.TRUE.,.TRUE.)
    SED_NS(sI,sK)=SED_NS(sI,sK)-1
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
 s_gr=0.0     ! grains in the domain (cells of grain): sediment cells less the carried gains
 DO sK=1,BASE_Z
  DO sJ=1,BASE_Y
   DO sI=1,BASE_X
    IF (SEDMARK(sI,sJ,sK)==1 .AND. MaterialSwitch(sI,sJ,sK)/=AIR_MAT) s_gr=s_gr+(1.0-POROSITY(sI,sJ,sK))
   END DO
  END DO
 END DO
 DO sK=1,BASE_Z
  DO sI=1,BASE_X
   s_gr=s_gr-SED_CG(sI,sK)   ! gained by the cells and not yet given back by a row removal
  END DO
 END DO
 sI=BASE_X/2; sK=BASE_Z/2
 WRITE(987678,'(I8,F12.1,F12.3,3X,I6,2I6,I6,2F12.3,I8)') ZZ,REAL(ZZ)*DeltaTime/(86400.0*365.0), &
    REAL(SED_CELLS)*deltaX*deltaY*deltaZ/1.0D9,s_ns,s_jg,SED_JREF(sI,sK),SED_NS(sI,sK), &
    REAL(SED_CELLS)*(1.0-SED_PHI)*deltaX*deltaY*deltaZ/1.0D9,s_gr*deltaX*deltaY*deltaZ/1.0D9,SED_THIN
 FLUSH(987678)
END IF
CONTAINS

! new sediment rows on top of column (dI,dK): toward the fill target, no faster than the supply; d_n rows laid
SUBROUTINE sed_deposit(dI,dK,d_n)
INTEGER,INTENT(IN)::dI,dK
INTEGER,INTENT(OUT)::d_n
INTEGER::d_jg,d_ns,d_jb,d_room,dJ
d_n=0
d_jg=1                                  ! ground (a compaction row removal may have moved it this step)
DO dJ=BASE_Y,1,-1
 IF (MaterialSwitch(dI,dJ,dK)/=AIR_MAT) THEN
  d_jg=dJ
  EXIT
 END IF
END DO
d_ns=0                                  ! sediment rows at the top of the column
DO dJ=d_jg,1,-1
 IF (SEDMARK(dI,dJ,dK)/=1) EXIT
 d_ns=d_ns+1
END DO
d_jb=d_jg-d_ns                          ! rock top
IF (d_jb>=SED_JREF(dI,dK)) RETURN
d_room=NINT(REAL(d_jb)+SEDIMENT_FILL*REAL(SED_JREF(dI,dK)-d_jb))-d_jg
IF (d_room<=0) THEN
 SED_ACC(dI,dK)=MIN(SED_ACC(dI,dK),1.0D0)
 RETURN
END IF
SED_ACC(dI,dK)=SED_ACC(dI,dK)+s_add
d_n=MIN(d_room,INT(SED_ACC(dI,dK)+1.0D-9))
IF (d_n<=0) THEN
 d_n=0
 RETURN
END IF
SED_ACC(dI,dK)=SED_ACC(dI,dK)-REAL(d_n)
IF (d_n==d_room) SED_ACC(dI,dK)=MIN(SED_ACC(dI,dK),1.0D0)
DO dJ=d_jg+1,d_jg+d_n
 MaterialSwitch(dI,dJ,dK)=6
 MaterialSwitchReal(dI,dJ,dK)=6.0
 SEDMARK(dI,dJ,dK)=1
 UCMARK(dI,dJ,dK)=1
 POROSITY(dI,dJ,dK)=SED_PHI
 oldA(dI,dJ,dK)=AIR_TEMP
 newA(dI,dJ,dK)=AIR_TEMP
 Temp(dI,dJ,dK)=AIR_TEMP
 MAXTEMP(dI,dJ,dK)=AIR_TEMP
 MeltFracCrockN1(dI,dJ,dK)=0.0
 MeltFracCrockN2(dI,dJ,dK)=0.0
 MeltFracCrockN3(dI,dJ,dK)=0.0
 MeltFracDikeN1(dI,dJ,dK)=0.0
 MeltFracDikeN2(dI,dJ,dK)=0.0
 MeltFracDikeN3(dI,dJ,dK)=0.0
 IF (RADIOGENIC==1) HRAD(dI,dJ,dK)=HRAD(dI,d_jg,dK)
END DO
SED_CELLS=SED_CELLS+d_n
END SUBROUTINE sed_deposit

END SUBROUTINE sedimentation


! porosity of the starting crust at depth sd (m) below the ground (init_properties): 0.03557*(sd/1000)**-1.067 below
! 0.1 m, the deposit's SED_PHI (0.30) above; at most SED_PHI (the law gives 0.37 at 100 m)
DOUBLE PRECISION FUNCTION sed_porosity(sd)
USE run, ONLY: SED_PHI
IMPLICIT NONE
DOUBLE PRECISION,INTENT(IN)::sd
IF (sd>0.1) THEN
 sed_porosity=MIN(SED_PHI,(3.557D-2)*(sd/1000.0D0)**(-1.067D0))
ELSE
 sed_porosity=SED_PHI
END IF
END FUNCTION sed_porosity


! (2026-12-20) pore water in the heat solve: sediment cells (SEDMARK) take the properties of their grains (material 6,
! the same rules as update_properties) mixed with water filling the porosity phi: density (1-phi)*rho_s+phi*1000,
! heat capacity by mass ((1-phi)*rho_s*cp_s+phi*1000*4186)/rho, conductivity the geometric mean k_s**(1-phi)*0.6**phi.
! Water keeps these liquid values at every temperature (no boiling, no flow). Called just before ap0 and the face
! conductances are formed (prepare_heat_solve), from the solid values each time, so nothing compounds. The latent heat
! of the heat sweeps is per kg of the mixture, an overestimate by phi*1000/rho (at most 14 % at 0.30, the surface).
SUBROUTINE sed_pore_water
USE run
USE melt_curve, ONLY: mc_cp,mc_rho
IMPLICIT NONE
INTEGER::pI,pJ,pK
DOUBLE PRECISION::p_phi,p_rs,p_cs,p_ks
DOUBLE PRECISION,PARAMETER::RHO_W=1000.0,CP_W=4186.0,K_W=0.6
IF (.NOT. SED_ON) RETURN
!$OMP PARALLEL DO PRIVATE(pI,pJ,pK,p_phi,p_rs,p_cs,p_ks)
DO pK=1,BASE_Z
 DO pJ=1,BASE_Y
  DO pI=1,BASE_X
   IF (SEDMARK(pI,pJ,pK)/=1 .OR. MaterialSwitch(pI,pJ,pK)/=6) CYCLE
   p_phi=POROSITY(pI,pJ,pK)
   p_ks=rock_conductivity(6,MeltFracCrockN1(pI,pJ,pK),newA(pI,pJ,pK))
   p_cs=MeltFracCrockN1(pI,pJ,pK)*cp_melt_crock+(1.0-MeltFracCrockN1(pI,pJ,pK))*cp_solid_crock
   p_cs=mc_cp(6,LITHO_P(pI,pJ,pK)/1.0e8,MeltFracCrockN1(pI,pJ,pK),newA(pI,pJ,pK),p_cs)
   p_rs=MeltFracCrockN1(pI,pJ,pK)*rho_melt_crock+(1.0-MeltFracCrockN1(pI,pJ,pK))*rho_solid_crock
   p_rs=mc_rho(6,LITHO_P(pI,pJ,pK)/1.0e8,MeltFracCrockN1(pI,pJ,pK),p_rs)
   density(pI,pJ,pK)=(1.0-p_phi)*p_rs+p_phi*RHO_W
   cp(pI,pJ,pK)=((1.0-p_phi)*p_rs*p_cs+p_phi*RHO_W*CP_W)/density(pI,pJ,pK)
   kcond(pI,pJ,pK)=p_ks**(1.0-p_phi)*K_W**p_phi
  END DO
 END DO
END DO
!$OMP END PARALLEL DO
END SUBROUTINE sed_pore_water
