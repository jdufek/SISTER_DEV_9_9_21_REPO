!----------------------------------------------------------------------------!
! sedimentation (added 2026-12-20, design step 7): basins and calderas partly filled with sediment.
!
! INPUT (line after FEEDER_DIKE): SEDIMENT_FILL f (0-1; 0, the default, is off) and SEDIMENT_RATE (m/yr, default 0.001).
! Each step, after tectonics, intrusion and eruption, the columns whose rock surface (the ground less the sediment rows
! on top) lies below their starting ground (SED_JREF: an extension basin, a flexural moat, a caldera) are grouped into
! depressions (connected through x and z neighbors). (2026-12-20) Each depression pools the supply of its columns,
! SEDIMENT_RATE per column, and lays it lowest points first (sed_fill), so the fill is a level surface that rises over
! the lows, until its sediment reaches f of the depression's volume below the starting ground (f = 1 fills it to the
! starting ground, f = 0.5 half of its volume), never above a column's starting ground. (Before: each column filled
! toward its own target, rock top + f*(starting ground - rock top), which kept the roughness of the floor.)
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
! (2026-12-20) With ELASTIC_THICKNESS 0 the sediment load is carried by a plate of SEDIMENT_TE_MIN (INPUT, m, default
! 1000; 0 keeps local Airy): SED_Q collects each column's Airy deflection, spread over x and z by the 1-D flexure weights
! of tectonics.f90 in each direction (their product: a line load along z gives the 1-D flexure of x exactly), and each
! column moves whole rows to the nearest row of its deflection. Local Airy with lowest-first filling is unstable at the
! cell scale: a column that sinks becomes the lowest point, takes its depression's supply, compacts and sinks again
! (compacted sediment over mantle lifts the ground only about 0.13 of its thickness), leaving kilometer spikes.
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
SED_FLEX=(ELASTIC_THICKNESS<=0.0 .AND. SEDIMENT_TE_MIN>0.0)
IF (SED_FLEX) THEN
 ALLOCATE(SED_Q(BASE_X,BASE_Z),SED_FKX(0:BASE_X-1),SED_FLX(BASE_X),SED_FRX(BASE_X))
 ALLOCATE(SED_FKZ(0:BASE_Z-1),SED_FLZ(BASE_Z),SED_FRZ(BASE_Z))
 SED_Q=0.0
 SED_ALPHA=(4.0D0*7.0D10*DBLE(SEDIMENT_TE_MIN)**3/(12.0D0*(1.0D0-0.25D0**2))/(3229.0D0*9.81D0))**0.25D0
 CALL sed_weights(BASE_X,DBLE(deltaX),SED_FKX,SED_FLX,SED_FRX)
 CALL sed_weights(BASE_Z,DBLE(deltaZ),SED_FKZ,SED_FLZ,SED_FRZ)
END IF
OPEN(987679,FILE='SEDIMENT',form='unformatted')
OPEN(987678,FILE='SEDIMENT_INFO')
WRITE(987678,'(A,F6.3,A,ES10.3,A,F5.2)') '# SEDIMENT_FILL',SEDIMENT_FILL,'  SEDIMENT_RATE (m/yr)',SEDIMENT_RATE, &
   '  porosity',SED_PHI
WRITE(987678,'(A,F8.1,A,F8.1,A)') '# sediment density',litho_rho(6,SED_PHI,0.0D0),' kg/m3; base cell of the center column', &
   litho_rho(MaterialSwitch(BASE_X/2,1,BASE_Z/2),POROSITY(BASE_X/2,1,BASE_Z/2),LITHO_P(BASE_X/2,1,BASE_Z/2)/1.0e8),' kg/m3'
IF (ELASTIC_THICKNESS>0.0) THEN
 WRITE(987678,'(A,F9.1,A)') '# load: flexure, ELASTIC_THICKNESS',ELASTIC_THICKNESS,' m'
ELSE IF (SED_FLEX) THEN
 WRITE(987678,'(A,F9.1,A,F9.1,A)') '# load: plate of SEDIMENT_TE_MIN',SEDIMENT_TE_MIN,' m (ELASTIC_THICKNESS 0), x and z;'// &
    ' flexural parameter',SED_ALPHA,' m'
ELSE
 WRITE(987678,'(A)') '# load: local Airy (SEDIMENT_TE_MIN 0)'
 WRITE(*,*) 'init_sediment: WARNING local Airy sediment loading (SEDIMENT_TE_MIN 0) is unstable at the cell scale'
END IF
WRITE(987678,'(A)') '# step time_yr sediment_km3 (deposited) | center column: sediment_rows ground_row starting_ground_row '// &
   'rows_sunk_by_load(Airy) | grains deposited_km3 in_domain_km3 (less what left through the x sides), rows removed by compaction'
WRITE(*,'(A,F6.3,A,ES10.3,A)') ' init_sediment: SEDIMENT_FILL',SEDIMENT_FILL,', at most',SEDIMENT_RATE,' m/yr'
CONTAINS

! flexure weights along one direction of n cells of size w_d (as tectonics.f90, TECT_FK, FL, FR): fraction of a
! column's deflection that lands d cells away, and the far field beyond each side (the edge column continued)
SUBROUTINE sed_weights(w_n,w_d,w_k,w_l,w_r)
INTEGER,INTENT(IN)::w_n
DOUBLE PRECISION,INTENT(IN)::w_d
DOUBLE PRECISION,INTENT(OUT)::w_k(0:w_n-1),w_l(w_n),w_r(w_n)
INTEGER::wI
DOUBLE PRECISION::w_a,w_b
w_a=0.5D0*w_d/SED_ALPHA
w_k(0)=1.0D0-EXP(-w_a)*COS(w_a)
DO wI=1,w_n-1
 w_a=(DBLE(wI)-0.5D0)*w_d/SED_ALPHA
 w_b=(DBLE(wI)+0.5D0)*w_d/SED_ALPHA
 w_k(wI)=0.5D0*(EXP(-w_a)*COS(w_a)-EXP(-w_b)*COS(w_b))
END DO
DO wI=1,w_n
 w_a=(DBLE(wI)-0.5D0)*w_d/SED_ALPHA
 w_b=(DBLE(w_n-wI)+0.5D0)*w_d/SED_ALPHA
 w_l(wI)=0.5D0*EXP(-w_a)*COS(w_a)
 w_r(wI)=0.5D0*EXP(-w_b)*COS(w_b)
END DO
END SUBROUTINE sed_weights
END SUBROUTINE init_sediment


SUBROUTINE sedimentation
USE run
IMPLICIT NONE
INTEGER::sI,sK,sJ,s_ns,s_ev,s_jg,s_r
INTEGER::SRC(BASE_Y),s_dn(BASE_X,BASE_Z)
DOUBLE PRECISION::s_add,s_rs,s_rm,s_load,s_phi,s_gr,s_lc(BASE_X,BASE_Z),s_wx(BASE_X,BASE_Z)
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
s_add=SEDIMENT_RATE*DeltaTime/(86400.0*365.0)/deltaY   ! supply this step (rows per column)
s_rs=litho_rho(6,SED_PHI,0.0D0)
s_ev=0
s_lc=0.0
! 1. compaction, column by column
DO sK=1,BASE_Z
 DO sI=1,BASE_X
  s_rm=litho_rho(MaterialSwitch(sI,1,sK),POROSITY(sI,1,sK),LITHO_P(sI,1,sK)/1.0e8)   ! base cell (compensation)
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
    s_lc(sI,sK)=s_lc(sI,sK)+(POROSITY(sI,sJ,sK)-s_phi)*(litho_rho(6,0.0D0,LITHO_P(sI,sJ,sK)/1.0e8)-1000.0)/s_rm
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
   s_lc(sI,sK)=s_lc(sI,sK)-litho_rho(6,POROSITY(sI,s_r,sK),LITHO_P(sI,s_r,sK)/1.0e8)/s_rm
   DO sJ=1,BASE_Y
    SRC(sJ)=sJ
   END DO
   DO sJ=s_r,BASE_Y-1
    SRC(sJ)=sJ+1
   END DO
   CALL tect_apply(sI,sK,SRC,.FALSE.,.FALSE.)
   SED_THIN=SED_THIN+1
  END DO
 END DO
END DO
! 2. deposition: lowest points first in each depression
CALL sed_fill(s_dn)
! 3. load of each column: compaction and new sediment
DO sK=1,BASE_Z
 DO sI=1,BASE_X
  s_rm=litho_rho(MaterialSwitch(sI,1,sK),POROSITY(sI,1,sK),LITHO_P(sI,1,sK)/1.0e8)
  s_load=s_lc(sI,sK)+REAL(s_dn(sI,sK))*s_rs/s_rm
  IF (s_load==0.0) CYCLE
  IF (ELASTIC_THICKNESS>0.0) THEN
   TECT_Q(sI,sK)=TECT_Q(sI,sK)+s_load
  ELSE IF (SED_FLEX) THEN
   SED_Q(sI,sK)=SED_Q(sI,sK)+s_load
  ELSE
   SED_SC(sI,sK)=SED_SC(sI,sK)+s_load
   DO WHILE (SED_SC(sI,sK)>=1.0)          ! the column moves down one row: the base row leaves, air enters at the top
    SED_SC(sI,sK)=SED_SC(sI,sK)-1.0
    CALL sed_move(sI,sK,1)
   END DO
   DO WHILE (SED_SC(sI,sK)<=-1.0)         ! load removed (expelled water): the column moves up one row, base inflow
    SED_SC(sI,sK)=SED_SC(sI,sK)+1.0
    CALL sed_move(sI,sK,-1)
   END DO
  END IF
 END DO
END DO
IF (SED_FLEX) THEN   ! (2026-12-20) the plate of SEDIMENT_TE_MIN: deflection spread along x, then along z
 DO sK=1,BASE_Z
  DO sI=1,BASE_X
   s_wx(sI,sK)=SED_FLX(sI)*SED_Q(1,sK)+SED_FRX(sI)*SED_Q(BASE_X,sK)
   DO sJ=1,BASE_X
    s_wx(sI,sK)=s_wx(sI,sK)+SED_FKX(ABS(sI-sJ))*SED_Q(sJ,sK)
   END DO
  END DO
 END DO
 DO sK=1,BASE_Z
  DO sI=1,BASE_X
   s_load=SED_FLZ(sK)*s_wx(sI,1)+SED_FRZ(sK)*s_wx(sI,BASE_Z)
   DO sJ=1,BASE_Z
    s_load=s_load+SED_FKZ(ABS(sK-sJ))*s_wx(sI,sJ)
   END DO
   s_r=NINT(s_load)
   DO WHILE (SED_NS(sI,sK)<s_r)
    CALL sed_move(sI,sK,1)
   END DO
   DO WHILE (SED_NS(sI,sK)>s_r)
    CALL sed_move(sI,sK,-1)
   END DO
  END DO
 END DO
END IF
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

! column (m_i,m_k) moved one row down (m_d=1: the base row leaves, air enters at the top) or up (m_d=-1: base inflow,
! the top air row leaves) by the sediment load; SED_NS counts the rows down
SUBROUTINE sed_move(m_i,m_k,m_d)
INTEGER,INTENT(IN)::m_i,m_k,m_d
INTEGER::mJ
IF (MaterialSwitch(m_i,BASE_Y,m_k)/=AIR_MAT) THEN
 WRITE(*,*) 'sedimentation: the ground reached the top of the grid; more AIR_THICKNESS is needed'
 STOP 1
END IF
IF (m_d>0) THEN
 DO mJ=1,BASE_Y-1
  SRC(mJ)=mJ+1
 END DO
 SRC(BASE_Y)=BASE_Y
 CALL tect_apply(m_i,m_k,SRC,.FALSE.,.TRUE.)
ELSE
 SRC(1)=1
 DO mJ=2,BASE_Y
  SRC(mJ)=mJ-1
 END DO
 CALL tect_apply(m_i,m_k,SRC,.TRUE.,.TRUE.)
END IF
SED_NS(m_i,m_k)=SED_NS(m_i,m_k)+m_d
END SUBROUTINE sed_move

! (2026-12-20) deposition, lowest points first. The depressed columns (rock top below the starting ground; the rock top
! is the ground less the sediment rows on top of the column) form depressions: groups connected through their x and z
! neighbors. Each depression pools the supply of its columns (SED_ACC, rows) and lays it one cell at a time on its
! lowest column (equal lows: a fixed pseudo-random order), never above a column's starting ground, until its sediment
! reaches SEDIMENT_FILL of its volume below the starting ground (cells, rounded) or the pool runs out, so the fill is a
! level surface (to one row) that rises over the lows. Supply with no room left is kept to at most one cell per
! depression; columns not depressed keep none. f_dn: cells laid in each column.
SUBROUTINE sed_fill(f_dn)
INTEGER,INTENT(OUT)::f_dn(BASE_X,BASE_Z)
INTEGER::f_g(BASE_X,BASE_Z),f_jb(BASE_X,BASE_Z),f_q(2,BASE_X*BASE_Z)
LOGICAL::f_seen(BASE_X,BASE_Z)
INTEGER::fI,fK,fJ,f_h,f_m,f_i2,f_k2,f_d,f_cap,f_n,f_b,f_c
DOUBLE PRECISION::f_p,f_vol,f_key,f_bkey
INTEGER,PARAMETER::f_di(4)=(/1,-1,0,0/),f_dk(4)=(/0,0,1,-1/)
f_dn=0
DO fK=1,BASE_Z
 DO fI=1,BASE_X
  f_g(fI,fK)=1                           ! ground (compaction may have moved it this step)
  DO fJ=BASE_Y,1,-1
   IF (MaterialSwitch(fI,fJ,fK)/=AIR_MAT) THEN
    f_g(fI,fK)=fJ
    EXIT
   END IF
  END DO
  f_jb(fI,fK)=f_g(fI,fK)
  DO fJ=f_g(fI,fK),1,-1
   IF (SEDMARK(fI,fJ,fK)/=1) EXIT
   f_jb(fI,fK)=fJ-1
  END DO
 END DO
END DO
f_seen=.FALSE.
DO fK=1,BASE_Z
 DO fI=1,BASE_X
  IF (f_seen(fI,fK)) CYCLE
  IF (f_jb(fI,fK)>=SED_JREF(fI,fK)) THEN
   SED_ACC(fI,fK)=0.0
   CYCLE
  END IF
  ! the depression containing (fI,fK): breadth-first through depressed neighbors
  f_m=1; f_q(1,1)=fI; f_q(2,1)=fK; f_seen(fI,fK)=.TRUE.; f_h=0
  DO WHILE (f_h<f_m)
   f_h=f_h+1
   DO f_d=1,4
    f_i2=f_q(1,f_h)+f_di(f_d); f_k2=f_q(2,f_h)+f_dk(f_d)
    IF (f_i2<1 .OR. f_i2>BASE_X .OR. f_k2<1 .OR. f_k2>BASE_Z) CYCLE
    IF (f_seen(f_i2,f_k2)) CYCLE
    IF (f_jb(f_i2,f_k2)>=SED_JREF(f_i2,f_k2)) CYCLE
    f_m=f_m+1; f_q(1,f_m)=f_i2; f_q(2,f_m)=f_k2; f_seen(f_i2,f_k2)=.TRUE.
   END DO
  END DO
  ! its supply, volume and sediment
  f_p=0.0; f_vol=0.0; f_cap=0
  DO f_c=1,f_m
   f_i2=f_q(1,f_c); f_k2=f_q(2,f_c)
   SED_ACC(f_i2,f_k2)=SED_ACC(f_i2,f_k2)+s_add
   f_p=f_p+SED_ACC(f_i2,f_k2)
   f_vol=f_vol+REAL(SED_JREF(f_i2,f_k2)-f_jb(f_i2,f_k2))
   f_cap=f_cap-(f_g(f_i2,f_k2)-f_jb(f_i2,f_k2))
  END DO
  f_cap=f_cap+NINT(SEDIMENT_FILL*f_vol)
  f_n=0
  DO WHILE (f_n<MIN(f_cap,INT(f_p+1.0D-9)))
   f_b=0; f_bkey=2.0
   DO f_c=1,f_m
    f_i2=f_q(1,f_c); f_k2=f_q(2,f_c)
    IF (f_g(f_i2,f_k2)+f_dn(f_i2,f_k2)>=SED_JREF(f_i2,f_k2)) CYCLE
    f_key=MOD(0.6180339887D0*REAL(f_i2)+0.4142135624D0*REAL(f_k2)+0.2718281828D0*REAL(ZZ),1.0D0)
    IF (f_b==0) THEN
     f_b=f_c; f_bkey=f_key
    ELSE IF (f_g(f_i2,f_k2)+f_dn(f_i2,f_k2)<f_g(f_q(1,f_b),f_q(2,f_b))+f_dn(f_q(1,f_b),f_q(2,f_b)) .OR. &
            (f_g(f_i2,f_k2)+f_dn(f_i2,f_k2)==f_g(f_q(1,f_b),f_q(2,f_b))+f_dn(f_q(1,f_b),f_q(2,f_b)) .AND. f_key<f_bkey)) THEN
     f_b=f_c; f_bkey=f_key
    END IF
   END DO
   IF (f_b==0) EXIT
   f_dn(f_q(1,f_b),f_q(2,f_b))=f_dn(f_q(1,f_b),f_q(2,f_b))+1
   f_n=f_n+1
  END DO
  ! the pool less what was laid, shared back in proportion; at most one cell kept when it stopped for lack of room
  IF (f_p>0.0) THEN
   f_vol=(f_p-REAL(f_n))/f_p
   IF (f_n<INT(f_p+1.0D-9) .AND. f_p-REAL(f_n)>1.0) f_vol=1.0/f_p
   DO f_c=1,f_m
    SED_ACC(f_q(1,f_c),f_q(2,f_c))=SED_ACC(f_q(1,f_c),f_q(2,f_c))*f_vol
   END DO
  END IF
 END DO
END DO
! lay the cells on top of each column
DO fK=1,BASE_Z
 DO fI=1,BASE_X
  DO fJ=f_g(fI,fK)+1,f_g(fI,fK)+f_dn(fI,fK)
   MaterialSwitch(fI,fJ,fK)=6
   MaterialSwitchReal(fI,fJ,fK)=6.0
   SEDMARK(fI,fJ,fK)=1
   UCMARK(fI,fJ,fK)=1
   POROSITY(fI,fJ,fK)=SED_PHI
   oldA(fI,fJ,fK)=AIR_TEMP
   newA(fI,fJ,fK)=AIR_TEMP
   Temp(fI,fJ,fK)=AIR_TEMP
   MAXTEMP(fI,fJ,fK)=AIR_TEMP
   MeltFracCrockN1(fI,fJ,fK)=0.0
   MeltFracCrockN2(fI,fJ,fK)=0.0
   MeltFracCrockN3(fI,fJ,fK)=0.0
   MeltFracDikeN1(fI,fJ,fK)=0.0
   MeltFracDikeN2(fI,fJ,fK)=0.0
   MeltFracDikeN3(fI,fJ,fK)=0.0
   IF (RADIOGENIC==1) HRAD(fI,fJ,fK)=HRAD(fI,f_g(fI,fK),fK)
  END DO
  SED_CELLS=SED_CELLS+f_dn(fI,fK)
 END DO
END DO
END SUBROUTINE sed_fill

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
