!----------------------------------------------------------------------------!
! init_boundaries: boundary options (added 2026-12-18; see run_mod.f90)
!   Stores the starting temperature of each side and bottom cell, the bottom
!   heat-flux step (BOTTOM_BC=2) and the radiogenic heat production
!   (RADIOGENIC=1). Called after init_coefficients, so the flux option uses
!   the conductivity the solver uses. Writes BOUNDARY_INFO.
! set_edges: (2026-12-19) first the bottom row (BOTTOM_BC 1, 2), see below.
!   The vertical edge cells where an x side meets a z side are in no
!   sweep; with SIDE_BC>0 they are set to the mean of their two face
!   neighbors after each step (with SIDE_BC=0 they keep their starting value,
!   as in the original code).
!----------------------------------------------------------------------------!
SUBROUTINE init_boundaries
USE run
IMPLICIT NONE
INTEGER::bI,bJ,bK,bNMELT
DOUBLE PRECISION::by,bFMAX,bF

IF (BOTTOM_BC<0 .OR. BOTTOM_BC>2 .OR. SIDE_BC<0 .OR. SIDE_BC>2 .OR. RADIOGENIC<0 .OR. RADIOGENIC>1 &
    .OR. GEOTHERM<0 .OR. GEOTHERM>1) THEN
 WRITE(*,*) 'init_boundaries: BOTTOM_BC must be 0-2, SIDE_BC 0-2, RADIOGENIC 0-1, GEOTHERM 0-1; INPUT has', &
   BOTTOM_BC,SIDE_BC,RADIOGENIC,GEOTHERM
 STOP 1
END IF

ALLOCATE(TB_BOT(BASE_X,BASE_Z),TB_XLO(BASE_Y,BASE_Z),TB_XHI(BASE_Y,BASE_Z))
ALLOCATE(TB_ZLO(BASE_X,BASE_Y),TB_ZHI(BASE_X,BASE_Y))
IF (RADIOGENIC==1) THEN
 ALLOCATE(HRAD(BASE_X,BASE_Y,BASE_Z))
ELSE
 ALLOCATE(HRAD(1,1,1))
END IF

! starting temperatures of the side cells (the geotherm from init_properties)
DO bK=1,BASE_Z
 DO bJ=1,BASE_Y
  TB_XLO(bJ,bK)=Temp(1,bJ,bK)
  TB_XHI(bJ,bK)=Temp(BASE_X,bJ,bK)
 END DO
END DO
DO bJ=1,BASE_Y
 DO bI=1,BASE_X
  TB_ZLO(bI,bJ)=Temp(bI,bJ,1)
  TB_ZHI(bI,bJ)=Temp(bI,bJ,BASE_Z)
 END DO
END DO

! bottom: the starting temperature (BOTTOM_BC=1) or the temperature step q*dy/k across the base (BOTTOM_BC=2)
DO bK=1,BASE_Z
 DO bI=1,BASE_X
  IF (BOTTOM_BC==2) THEN
   IF (BOTTOM_FLUX>0.0) THEN
    TB_BOT(bI,bK)=BOTTOM_FLUX*deltaY/kcond(bI,1,bK)
   ELSE
    TB_BOT(bI,bK)=Temp(bI,1,bK)-Temp(bI,2,bK)   ! the starting geotherm's flux
   END IF
  ELSE
   TB_BOT(bI,bK)=Temp(bI,1,bK)
  END IF
 END DO
END DO

! radiogenic heat production (W/m3) with the depth convention of the starting geotherm (y=J*deltaY)
! (2026-12-18) per cell: the layer of the cell and its depth below the ground of its own column (topography)
HRAD=0.0
IF (RADIOGENIC==1) THEN
 DO bK=1,BASE_Z
  DO bJ=1,BASE_Y
   by=REAL(bJ)*deltaY
   DO bI=1,BASE_X
    IF (bJ>JSRF(bI,bK)) CYCLE   ! no heat production in air
    HRAD(bI,bJ,bK)=rho(MIN(bJ+JLOFF(bI,bK),BASE_Y))*H0*exp(-1.*(ZSRF(bI,bK)-by)/LL)
   END DO
  END DO
 END DO
END IF
bI=BASE_X/2
bK=BASE_Z/2
bJ=JSRF(bI,bK)
by=rho(MIN(bJ+JLOFF(bI,bK),BASE_Y))*H0*exp(-1.*(ZSRF(bI,bK)-REAL(bJ)*deltaY)/LL)

OPEN(987660,FILE='BOUNDARY_INFO')
WRITE(987660,'(A,I2,A)') 'BOTTOM_BC ',BOTTOM_BC,'  (0 fixed 1000 C, 1 starting temperature, 2 heat flux)'
IF (BOTTOM_BC==2) WRITE(987660,'(A,F12.6,A)') 'bottom heat flux ', &
   TB_BOT(BASE_X/2,BASE_Z/2)*kcond(BASE_X/2,1,BASE_Z/2)/deltaY,' W/m2 (center column)'
WRITE(987660,'(A,F10.3)') 'bottom temperature at start (center) ',Temp(BASE_X/2,1,BASE_Z/2)
WRITE(987660,'(A,I2,A)') 'SIDE_BC ',SIDE_BC,'  (0 row average, 1 starting temperature, 2 zero flux)'
WRITE(987660,'(A,I2,A,ES12.4,A)') 'RADIOGENIC ',RADIOGENIC,'  (surface heat production ',by,' W/m3)'
WRITE(987660,'(A,I2,A)') 'GEOTHERM ',GEOTHERM,'  (0 layer-wise formula, 1 continuous steady state)'
WRITE(987660,'(A,F10.3,A,F10.3)') 'starting T at mid-depth row and bottom (center) ', &
   Temp(BASE_X/2,BASE_Y/2,BASE_Z/2),'  ',Temp(BASE_X/2,1,BASE_Z/2)
! (2026-12-19) cells that start with melt: the starting geotherms assume none, so such a start is not steady
bNMELT=0
bFMAX=0.0
DO bK=1,BASE_Z
 DO bJ=1,BASE_Y
  DO bI=1,BASE_X
   IF (MaterialSwitch(bI,bJ,bK)==AIR_MAT) CYCLE
   IF (MaterialSwitch(bI,bJ,bK)==2 .OR. MaterialSwitch(bI,bJ,bK)==MANTLE_MAT) THEN
    bF=MeltFracDikeN1(bI,bJ,bK)
   ELSE
    bF=MeltFracCrockN1(bI,bJ,bK)
   END IF
   IF (bF>0.0) bNMELT=bNMELT+1
   bFMAX=MAX(bFMAX,bF)
  END DO
 END DO
END DO
WRITE(987660,'(A,F8.3,A)') 'mantle heat flow (base) ',1000.0*MANTLE_HEAT_FLOW,' mW/m2 (GEOTHERM=1)'
WRITE(987660,'(A,I10,A,F7.3)') 'cells with melt at the start ',bNMELT,'   largest melt fraction ',bFMAX
CLOSE(987660)
IF (bNMELT>0) WRITE(*,'(A,I10,A,F7.3,A)') 'init_boundaries: NOTE ',bNMELT,' cells start with melt (largest fraction ', &
   bFMAX,'); the starting geotherm is not steady there (BOUNDARY_INFO)'
END SUBROUTINE init_boundaries


SUBROUTINE set_edges
USE run
IMPLICIT NONE
INTEGER::bI,bJ,bK
! (2026-12-19) bottom row: the x and z sweeps run over row 1 too and smear it sideways where it is not uniform
! (relief); the y sweep has already used the boundary value, so only the stored row changes. Put it back.
IF (BOTTOM_BC==1 .OR. BOTTOM_BC==2) THEN
 DO bK=2,BASE_Z-1
  DO bI=2,BASE_X-1
   IF (BOTTOM_BC==1) newA(bI,1,bK)=TB_BOT(bI,bK)
   IF (BOTTOM_BC==2) newA(bI,1,bK)=newA(bI,2,bK)+TB_BOT(bI,bK)
   Temp(bI,1,bK)=newA(bI,1,bK)
  END DO
 END DO
END IF
IF (SIDE_BC==0) RETURN
DO bJ=1,BASE_Y
 newA(1,bJ,1)=0.5*(newA(2,bJ,1)+newA(1,bJ,2))
 newA(BASE_X,bJ,1)=0.5*(newA(BASE_X-1,bJ,1)+newA(BASE_X,bJ,2))
 newA(1,bJ,BASE_Z)=0.5*(newA(2,bJ,BASE_Z)+newA(1,bJ,BASE_Z-1))
 newA(BASE_X,bJ,BASE_Z)=0.5*(newA(BASE_X-1,bJ,BASE_Z)+newA(BASE_X,bJ,BASE_Z-1))
 Temp(1,bJ,1)=newA(1,bJ,1)
 Temp(BASE_X,bJ,1)=newA(BASE_X,bJ,1)
 Temp(1,bJ,BASE_Z)=newA(1,bJ,BASE_Z)
 Temp(BASE_X,bJ,BASE_Z)=newA(BASE_X,bJ,BASE_Z)
END DO
END SUBROUTINE set_edges


!----------------------------------------------------------------------------!
! init_geotherm (2026-12-18): GEOTHERM=1 replaces the starting geotherm of
!   init_properties by the steady state of the solver, so that a run with no
!   intrusions, RADIOGENIC=1 and BOTTOM_BC=1 keeps it exactly:
!     k_J*(T(J+1)-2T(J)+T(J-1))/dy**2 + H_J = 0,  T(BASE_Y)=0,
!   with the surface heat flow leaving the top cell (2026-12-19: MANTLE_HEAT_FLOW
!   through the base plus the heat produced in the column; it was the fixed
!   -qs of init_properties, 65 mW/m2), H_J the same heat production as HRAD (rho(J)*H0*exp(-depth/LL),
!   y=J*deltaY) and k_J the solid conductivity init_coefficients gives the
!   material of row J, from rock_conductivity (run_mod.f90), the rule the solver
!   uses (2026-12-19; before, its own list, which differed from the solver's).
!   (2026-12-19) Written with face conductivities, the harmonic mean of the two
!   cells (face_k), as the solver uses them (set_face_coefficients):
!     kf(J+1/2)*(T(J+1)-T(J)) - kf(J-1/2)*(T(J)-T(J-1)) + H_J*dy**2 = 0,
!   so it stays the solver's exact steady state when k varies with material.
!   Continuous across layers; no 900 C cap.
!   Called after init_properties, before the melt fractions are set.
!----------------------------------------------------------------------------!
SUBROUTINE init_geotherm
USE run
IMPLICIT NONE
INTEGER::gI,gJ,gK,gM,gS,gIT
DOUBLE PRECISION::gQB,gOLD,gQS
INTEGER,ALLOCATABLE,DIMENSION(:)::gmat
LOGICAL::gRELIEF
DOUBLE PRECISION,ALLOCATABLE,DIMENSION(:):: gtemp,gcond,gheat
IF (GEOTHERM/=1) RETURN
gQB=0.0
ALLOCATE(gtemp(BASE_Y),gcond(BASE_Y),gheat(BASE_Y),gmat(BASE_Y))
!(2026-12-18) solved column by column: each column has its own ground (JSRF), layering (JLOFF) and depth
DO gK=1,BASE_Z
DO gI=1,BASE_X
gS=JSRF(gI,gK)
DO gJ=1,BASE_Y
 gM=MaterialSwitch(gI,gJ,gK)
 gmat(gJ)=gM
 gcond(gJ)=rock_conductivity(gM,0.0D0,AIR_TEMP)   ! the solver's conductivity of this material, solid (2026-12-19);
 ! (2026-12-19) it depends on temperature: set again below as each row's temperature is found
 gheat(gJ)=rho(MIN(gJ+JLOFF(gI,gK),BASE_Y))*H0*exp(-1.*(ZSRF(gI,gK)-REAL(gJ)*deltaY)/LL)
 IF (gJ>gS) gheat(gJ)=0.0
END DO
! (2026-12-19) surface heat flow of this column: the mantle heat flow through the base (face between rows 1 and 2)
! plus the heat produced in rows 2 to the top rock row
gQS=MANTLE_HEAT_FLOW
DO gJ=2,MIN(gS,BASE_Y-1)
 gQS=gQS+gheat(gJ)*deltaY
END DO
IF (NAIR==0) THEN
 gtemp(BASE_Y)=0.0
 gcond(BASE_Y)=rock_conductivity(gmat(BASE_Y),0.0D0,0.0D0)
 DO gIT=1,100
  gOLD=gtemp(BASE_Y-1)
  gtemp(BASE_Y-1)=gQS*deltaY/face_kc(gcond(BASE_Y-1),gmat(BASE_Y-1),gcond(BASE_Y),gmat(BASE_Y))
  gcond(BASE_Y-1)=rock_conductivity(gmat(BASE_Y-1),0.0D0,gtemp(BASE_Y-1))
  IF (gIT>1 .AND. ABS(gtemp(BASE_Y-1)-gOLD)<1.0D-11) EXIT
 END DO
ELSE
!(2026-12-18) with air, the first air row (gS+1) plays the part of the fixed top row; air rows stay at AIR_TEMP
 gtemp(gS+1:BASE_Y)=AIR_TEMP
 DO gIT=1,100
  gOLD=gtemp(gS)
  gtemp(gS)=AIR_TEMP+gQS*deltaY/face_kc(gcond(gS),gmat(gS),gcond(gS+1),gmat(gS+1))
  gcond(gS)=rock_conductivity(gmat(gS),0.0D0,gtemp(gS))
  IF (gIT>1 .AND. ABS(gtemp(gS)-gOLD)<1.0D-11) EXIT
 END DO
END IF
! (2026-12-19) row J-1 from the balance of row J; the face below J depends on the conductivity of row J-1 at its
! own temperature, so each row is iterated (the conductivity changes slowly with temperature: a few passes)
DO gJ=MIN(gS,BASE_Y-1),2,-1
 gcond(gJ-1)=gcond(gJ)
 gtemp(gJ-1)=gtemp(gJ)
 DO gIT=1,100
  gOLD=gtemp(gJ-1)
  gtemp(gJ-1)=gtemp(gJ)-(face_kc(gcond(gJ),gmat(gJ),gcond(gJ+1),gmat(gJ+1))*(gtemp(gJ+1)-gtemp(gJ))+gheat(gJ)*deltaY**2) &
              /face_kc(gcond(gJ),gmat(gJ),gcond(gJ-1),gmat(gJ-1))
  gcond(gJ-1)=rock_conductivity(gmat(gJ-1),0.0D0,gtemp(gJ-1))
  IF (gIT>1 .AND. ABS(gtemp(gJ-1)-gOLD)<1.0D-11) EXIT
 END DO
END DO
! (2026-12-19) the heat flow up through the base, the same in every column
gQB=MANTLE_HEAT_FLOW
GEO_QB=gQB
DO gJ=1,BASE_Y
 oldA(gI,gJ,gK)=gtemp(gJ)
 Temp(gI,gJ,gK)=gtemp(gJ)
 newA(gI,gJ,gK)=gtemp(gJ)
END DO
IF (gI==BASE_X/2 .AND. gK==BASE_Z/2) THEN   ! side values and the printed profile: the center column
DO gJ=1,BASE_Y
 W(gJ)=gtemp(gJ)
 E(gJ)=gtemp(gJ)
END DO
OPEN(987661,FILE='GEOTHERM_START')
WRITE(987661,'(A)') 'J  depth(m)  T(C)  k(W/m/K)  H(W/m3)   (GEOTHERM=1, continuous steady state)'
DO gJ=BASE_Y,1,-1
 WRITE(987661,'(I5,F12.1,F10.3,F7.2,ES12.4)') gJ,ZSRF(gI,gK)-(REAL(gJ)-0.5)*deltaY,gtemp(gJ),gcond(gJ),gheat(gJ)
END DO
CLOSE(987661)
END IF
END DO
END DO
DEALLOCATE(gtemp,gcond,gheat,gmat)
! (2026-12-19) with relief the columns above are not a steady state together (heat flows sideways under the
! slopes): solve the 3-D steady state. Flat ground: every column is the same and the columns are exact.
gRELIEF=.FALSE.
DO gK=1,BASE_Z
 DO gI=1,BASE_X
  IF (JSRF(gI,gK)/=JSRF(1,1) .OR. JLOFF(gI,gK)/=JLOFF(1,1)) gRELIEF=.TRUE.
 END DO
END DO
IF (gRELIEF .AND. SPINUP_YEARS<=0.0) CALL geotherm_3d(gQB)   ! with a spin-up the columns are its start
END SUBROUTINE init_geotherm


!----------------------------------------------------------------------------!
! geotherm_3d (2026-12-19): the starting geotherm under relief, the 3-D steady
!   state of the solver's own discrete equations:
!     sum over the six faces of G*(T(n)-T(c)) + H(c)*V = 0   in every rock cell
!   with G the face conductance of set_face_coefficients (face_k of the two
!   cells' rock_conductivity, solid), H the heat production of init_geotherm
!   (HRAD), and
!   - top: air cells held at AIR_TEMP (no air: the top row at 0 C), also where
!     air is beside a rock cell under a slope;
!   - base: the same upward heat flow qb through the face between rows 1 and 2
!     in every column, MANTLE_HEAT_FLOW (2026-12-19; before, the value of the
!     column with the lowest ground under a 65 mW/m2 surface heat flow); row 1
!     is then T(2)+qb*dy/k, and BOTTOM_BC=1 keeps it;
!   - domain sides: no flux; the side cells are part of the solution, so
!     SIDE_BC=1 (side cells held at their start) keeps the steady state.
!   Under the peaks the surface heat flow is lower and in the valleys higher;
!   the isotherms are smoothed below the relief instead of copying it.
!   The system is symmetric positive definite; solved by conjugate gradients
!   with each column's own equations (tridiagonal) as the preconditioner,
!   starting from the column solution, to a residual of 1e-12 of the start.
!   Writes GEOTHERM_3D (iterations, residual, surface heat flow range).
!----------------------------------------------------------------------------!
SUBROUTINE geotherm_3d(g3_qb)
USE run
IMPLICIT NONE
DOUBLE PRECISION,INTENT(IN)::g3_qb
INTEGER::g3i_,g3j_,g3k_,g3n_,g3it_,g3top_,g3outer_,g3itall_
DOUBLE PRECISION::g3chg_
DOUBLE PRECISION::g3ax_,g3ay_,g3az_,g3tf_,g3rz_,g3rz0_,g3rzn_,g3pq_,g3al_,g3r0_,g3rn_,g3qs_,g3qmin_,g3qmax_
DOUBLE PRECISION,ALLOCATABLE,DIMENSION(:,:,:)::g3k3_,g3x_,g3b_,g3r_,g3z_,g3p_,g3q_,g3d_
DOUBLE PRECISION,ALLOCATABLE,DIMENSION(:,:,:)::g3gxp_,g3gxm_,g3gyp_,g3gym_,g3gzp_,g3gzm_
INTEGER,ALLOCATABLE,DIMENSION(:,:)::g3jt_
ALLOCATE(g3k3_(BASE_X,BASE_Y,BASE_Z),g3x_(BASE_X,BASE_Y,BASE_Z),g3b_(BASE_X,BASE_Y,BASE_Z),g3r_(BASE_X,BASE_Y,BASE_Z))
ALLOCATE(g3z_(BASE_X,BASE_Y,BASE_Z),g3p_(BASE_X,BASE_Y,BASE_Z),g3q_(BASE_X,BASE_Y,BASE_Z),g3d_(BASE_X,BASE_Y,BASE_Z))
ALLOCATE(g3gxp_(BASE_X,BASE_Y,BASE_Z),g3gxm_(BASE_X,BASE_Y,BASE_Z),g3gyp_(BASE_X,BASE_Y,BASE_Z),g3gym_(BASE_X,BASE_Y,BASE_Z))
ALLOCATE(g3gzp_(BASE_X,BASE_Y,BASE_Z),g3gzm_(BASE_X,BASE_Y,BASE_Z),g3jt_(BASE_X,BASE_Z))
g3ax_=deltaY*deltaZ/deltaX
g3ay_=deltaX*deltaZ/deltaY
g3az_=deltaX*deltaY/deltaZ
IF (NAIR>0) THEN
 g3tf_=AIR_TEMP
ELSE
 g3tf_=0.0
END IF
! unknowns: rows 2..g3jt_(I,K) of every column (the top rock row; with no air the row below the fixed top row)
DO g3k_=1,BASE_Z
 DO g3i_=1,BASE_X
  g3jt_(g3i_,g3k_)=MIN(JSRF(g3i_,g3k_),BASE_Y-1)
 END DO
END DO
! (2026-12-19) the conductivity depends on temperature: solve with k from the current temperatures, update k, and
! repeat (Picard) until the temperatures change by less than 1e-9 C
g3outer_=0
g3itall_=0
DO
g3outer_=g3outer_+1
DO g3k_=1,BASE_Z
 DO g3j_=1,BASE_Y
  DO g3i_=1,BASE_X
   g3k3_(g3i_,g3j_,g3k_)=rock_conductivity(MaterialSwitch(g3i_,g3j_,g3k_),0.0D0,Temp(g3i_,g3j_,g3k_))
  END DO
 END DO
END DO
! face conductances (W/K) and the right-hand side: heat production, fixed neighbors, heat flow from the base
g3gxp_=0.0; g3gxm_=0.0; g3gyp_=0.0; g3gym_=0.0; g3gzp_=0.0; g3gzm_=0.0; g3b_=0.0; g3x_=0.0
DO g3k_=1,BASE_Z
 DO g3i_=1,BASE_X
  g3top_=g3jt_(g3i_,g3k_)
  DO g3j_=2,g3top_
   IF (g3i_<BASE_X) g3gxp_(g3i_,g3j_,g3k_)=face_kc(g3k3_(g3i_,g3j_,g3k_),MaterialSwitch(g3i_,g3j_,g3k_),g3k3_(g3i_+1,g3j_,g3k_),MaterialSwitch(g3i_+1,g3j_,g3k_))*g3ax_
   IF (g3i_>1)      g3gxm_(g3i_,g3j_,g3k_)=face_kc(g3k3_(g3i_,g3j_,g3k_),MaterialSwitch(g3i_,g3j_,g3k_),g3k3_(g3i_-1,g3j_,g3k_),MaterialSwitch(g3i_-1,g3j_,g3k_))*g3ax_
   IF (g3k_<BASE_Z) g3gzp_(g3i_,g3j_,g3k_)=face_kc(g3k3_(g3i_,g3j_,g3k_),MaterialSwitch(g3i_,g3j_,g3k_),g3k3_(g3i_,g3j_,g3k_+1),MaterialSwitch(g3i_,g3j_,g3k_+1))*g3az_
   IF (g3k_>1)      g3gzm_(g3i_,g3j_,g3k_)=face_kc(g3k3_(g3i_,g3j_,g3k_),MaterialSwitch(g3i_,g3j_,g3k_),g3k3_(g3i_,g3j_,g3k_-1),MaterialSwitch(g3i_,g3j_,g3k_-1))*g3az_
   g3gyp_(g3i_,g3j_,g3k_)=face_kc(g3k3_(g3i_,g3j_,g3k_),MaterialSwitch(g3i_,g3j_,g3k_),g3k3_(g3i_,g3j_+1,g3k_),MaterialSwitch(g3i_,g3j_+1,g3k_))*g3ay_
   IF (g3j_>2) g3gym_(g3i_,g3j_,g3k_)=face_kc(g3k3_(g3i_,g3j_,g3k_),MaterialSwitch(g3i_,g3j_,g3k_),g3k3_(g3i_,g3j_-1,g3k_),MaterialSwitch(g3i_,g3j_-1,g3k_))*g3ay_
   g3d_(g3i_,g3j_,g3k_)=g3gxp_(g3i_,g3j_,g3k_)+g3gxm_(g3i_,g3j_,g3k_)+g3gzp_(g3i_,g3j_,g3k_)+g3gzm_(g3i_,g3j_,g3k_)+g3gyp_(g3i_,g3j_,g3k_)+g3gym_(g3i_,g3j_,g3k_)
   g3b_(g3i_,g3j_,g3k_)=rho(MIN(g3j_+JLOFF(g3i_,g3k_),BASE_Y))*H0* &
       exp(-1.*(ZSRF(g3i_,g3k_)-REAL(g3j_)*deltaY)/LL)*deltaX*deltaY*deltaZ
   IF (g3j_==2) g3b_(g3i_,g3j_,g3k_)=g3b_(g3i_,g3j_,g3k_)+g3_qb*deltaX*deltaZ
   IF (g3j_==g3top_) g3b_(g3i_,g3j_,g3k_)=g3b_(g3i_,g3j_,g3k_)+g3gyp_(g3i_,g3j_,g3k_)*g3tf_
   IF (g3i_<BASE_X) THEN
    IF (g3j_>g3jt_(g3i_+1,g3k_)) g3b_(g3i_,g3j_,g3k_)=g3b_(g3i_,g3j_,g3k_)+g3gxp_(g3i_,g3j_,g3k_)*g3tf_
   END IF
   IF (g3i_>1) THEN
    IF (g3j_>g3jt_(g3i_-1,g3k_)) g3b_(g3i_,g3j_,g3k_)=g3b_(g3i_,g3j_,g3k_)+g3gxm_(g3i_,g3j_,g3k_)*g3tf_
   END IF
   IF (g3k_<BASE_Z) THEN
    IF (g3j_>g3jt_(g3i_,g3k_+1)) g3b_(g3i_,g3j_,g3k_)=g3b_(g3i_,g3j_,g3k_)+g3gzp_(g3i_,g3j_,g3k_)*g3tf_
   END IF
   IF (g3k_>1) THEN
    IF (g3j_>g3jt_(g3i_,g3k_-1)) g3b_(g3i_,g3j_,g3k_)=g3b_(g3i_,g3j_,g3k_)+g3gzm_(g3i_,g3j_,g3k_)*g3tf_
   END IF
   g3x_(g3i_,g3j_,g3k_)=Temp(g3i_,g3j_,g3k_)   ! start: the column solution
  END DO
 END DO
END DO
! conjugate gradients
CALL g3_apply(g3x_,g3q_)
g3r_=g3b_-g3q_
CALL g3_precond(g3r_,g3z_)
g3p_=g3z_
g3rz_=g3_dot(g3r_,g3z_)
g3r0_=SQRT(g3_dot(g3r_,g3r_))
g3rn_=g3r0_
g3it_=0
DO WHILE (g3rn_>1.0D-12*MAX(g3r0_,1.0D-300) .AND. g3it_<20000)
 g3it_=g3it_+1
 CALL g3_apply(g3p_,g3q_)
 g3pq_=g3_dot(g3p_,g3q_)
 g3al_=g3rz_/g3pq_
 g3x_=g3x_+g3al_*g3p_
 g3r_=g3r_-g3al_*g3q_
 g3rn_=SQRT(g3_dot(g3r_,g3r_))
 CALL g3_precond(g3r_,g3z_)
 g3rzn_=g3_dot(g3r_,g3z_)
 g3p_=g3z_+(g3rzn_/g3rz_)*g3p_
 g3rz_=g3rzn_
END DO
g3itall_=g3itall_+g3it_
g3chg_=0.0
DO g3k_=1,BASE_Z
 DO g3i_=1,BASE_X
  DO g3j_=2,g3jt_(g3i_,g3k_)
   g3chg_=MAX(g3chg_,ABS(g3x_(g3i_,g3j_,g3k_)-Temp(g3i_,g3j_,g3k_)))
   Temp(g3i_,g3j_,g3k_)=g3x_(g3i_,g3j_,g3k_)
  END DO
  DO g3n_=1,20   ! row 1 from the base heat flow; its conductivity depends on its temperature
   g3k3_(g3i_,1,g3k_)=rock_conductivity(MaterialSwitch(g3i_,1,g3k_),0.0D0,Temp(g3i_,1,g3k_))
   Temp(g3i_,1,g3k_)=Temp(g3i_,2,g3k_)+g3_qb*deltaY/face_kc(g3k3_(g3i_,1,g3k_),MaterialSwitch(g3i_,1,g3k_), &
      rock_conductivity(MaterialSwitch(g3i_,2,g3k_),0.0D0,Temp(g3i_,2,g3k_)),MaterialSwitch(g3i_,2,g3k_))
  END DO
 END DO
END DO
IF (g3chg_<1.0D-9 .OR. g3outer_>=60) EXIT
END DO
DO g3k_=1,BASE_Z   ! conductivities at the final temperatures, for the surface heat flow below
 DO g3j_=1,BASE_Y
  DO g3i_=1,BASE_X
   g3k3_(g3i_,g3j_,g3k_)=rock_conductivity(MaterialSwitch(g3i_,g3j_,g3k_),0.0D0,Temp(g3i_,g3j_,g3k_))
  END DO
 END DO
END DO
! the solution, row 1 from the base heat flow, the fixed cells
g3qmin_=1.0D30
g3qmax_=-1.0D30
DO g3k_=1,BASE_Z
 DO g3i_=1,BASE_X
  g3top_=g3jt_(g3i_,g3k_)
  DO g3j_=g3top_+1,BASE_Y
   Temp(g3i_,g3j_,g3k_)=g3tf_
  END DO
  g3qs_=face_kc(g3k3_(g3i_,g3top_,g3k_),MaterialSwitch(g3i_,g3top_,g3k_),g3k3_(g3i_,g3top_+1,g3k_),MaterialSwitch(g3i_,g3top_+1,g3k_))*(Temp(g3i_,g3top_,g3k_)-g3tf_)/deltaY
  g3qmin_=MIN(g3qmin_,g3qs_)
  g3qmax_=MAX(g3qmax_,g3qs_)
  DO g3j_=1,BASE_Y
   oldA(g3i_,g3j_,g3k_)=Temp(g3i_,g3j_,g3k_)
   newA(g3i_,g3j_,g3k_)=Temp(g3i_,g3j_,g3k_)
  END DO
 END DO
END DO
DO g3j_=1,BASE_Y
 W(g3j_)=Temp(BASE_X/2,g3j_,BASE_Z/2)
 E(g3j_)=W(g3j_)
END DO
OPEN(987663,FILE='GEOTHERM_3D')
WRITE(987663,'(A)') '3-D steady starting geotherm under relief (geotherm_3d, boundaries.f90)'
WRITE(987663,'(A,I8,A,I4,A,ES12.4)') 'conjugate-gradient iterations ',g3itall_,' in ',g3outer_,' conductivity updates; last residual / start ',g3rn_/MAX(g3r0_,1.0D-300)
WRITE(987663,'(A,ES12.4)') 'largest temperature change in the last update (C) ',g3chg_
WRITE(987663,'(A,F10.3,A)') 'heat flow up through the base, every column ',1000.0*g3_qb,' mW/m2'
WRITE(987663,'(A,2F10.3,A)') 'surface heat flow, lowest and highest column ',1000.0*g3qmin_,1000.0*g3qmax_,' mW/m2'
WRITE(987663,'(A,F10.3)') 'center column: T at the base row (C) ',Temp(BASE_X/2,1,BASE_Z/2)
CLOSE(987663)
IF (g3it_>=20000) WRITE(*,*) 'geotherm_3d: not converged, residual / start',g3rn_/MAX(g3r0_,1.0D-300)
DEALLOCATE(g3k3_,g3x_,g3b_,g3r_,g3z_,g3p_,g3q_,g3d_,g3gxp_,g3gxm_,g3gyp_,g3gym_,g3gzp_,g3gzm_,g3jt_)

CONTAINS

! dot product over the whole grid (SUM is a variable of module run)
DOUBLE PRECISION FUNCTION g3_dot(da,db)
DOUBLE PRECISION,INTENT(IN)::da(:,:,:),db(:,:,:)
g3_dot=DOT_PRODUCT(RESHAPE(da,(/SIZE(da)/)),RESHAPE(db,(/SIZE(db)/)))
END FUNCTION g3_dot

! q = A v over the unknowns (zero elsewhere)
SUBROUTINE g3_apply(av,aq)
DOUBLE PRECISION,INTENT(IN)::av(:,:,:)
DOUBLE PRECISION,INTENT(OUT)::aq(:,:,:)
INTEGER::aI,aJ,aK
aq=0.0
!$OMP PARALLEL DO PRIVATE(aI,aJ,aK)
DO aK=1,BASE_Z
 DO aI=1,BASE_X
  DO aJ=2,g3jt_(aI,aK)
   aq(aI,aJ,aK)=g3d_(aI,aJ,aK)*av(aI,aJ,aK)-g3gyp_(aI,aJ,aK)*g3_v(av,aI,aJ+1,aK)-g3gym_(aI,aJ,aK)*g3_v(av,aI,aJ-1,aK) &
     -g3gxp_(aI,aJ,aK)*g3_v(av,aI+1,aJ,aK)-g3gxm_(aI,aJ,aK)*g3_v(av,aI-1,aJ,aK) &
     -g3gzp_(aI,aJ,aK)*g3_v(av,aI,aJ,aK+1)-g3gzm_(aI,aJ,aK)*g3_v(av,aI,aJ,aK-1)
  END DO
 END DO
END DO
!$OMP END PARALLEL DO
END SUBROUTINE g3_apply

! value of v at a cell if it is an unknown, else 0 (fixed cells are in the right-hand side)
DOUBLE PRECISION FUNCTION g3_v(vv,vI,vJ,vK)
DOUBLE PRECISION,INTENT(IN)::vv(:,:,:)
INTEGER,INTENT(IN)::vI,vJ,vK
g3_v=0.0
IF (vI<1 .OR. vI>BASE_X .OR. vK<1 .OR. vK>BASE_Z) RETURN
IF (vJ<2 .OR. vJ>g3jt_(vI,vK)) RETURN
g3_v=vv(vI,vJ,vK)
END FUNCTION g3_v

! z = M^-1 r, M = each column's own equations (vertical couplings, full diagonal), solved by the Thomas algorithm
SUBROUTINE g3_precond(pr,pz)
DOUBLE PRECISION,INTENT(IN)::pr(:,:,:)
DOUBLE PRECISION,INTENT(OUT)::pz(:,:,:)
INTEGER::pI,pJ,pK,pT
DOUBLE PRECISION::pm
DOUBLE PRECISION::pc(BASE_Y),pd(BASE_Y)
pz=0.0
!$OMP PARALLEL DO PRIVATE(pI,pJ,pK,pT,pm,pc,pd)
DO pK=1,BASE_Z
 DO pI=1,BASE_X
  pT=g3jt_(pI,pK)
  IF (pT<2) CYCLE
  pc(2)=-g3gyp_(pI,2,pK)/g3d_(pI,2,pK)
  pd(2)=pr(pI,2,pK)/g3d_(pI,2,pK)
  DO pJ=3,pT
   pm=g3d_(pI,pJ,pK)+g3gym_(pI,pJ,pK)*pc(pJ-1)
   pc(pJ)=-g3gyp_(pI,pJ,pK)/pm
   pd(pJ)=(pr(pI,pJ,pK)+g3gym_(pI,pJ,pK)*pd(pJ-1))/pm
  END DO
  pz(pI,pT,pK)=pd(pT)
  DO pJ=pT-1,2,-1
   pz(pI,pJ,pK)=pd(pJ)-pc(pJ)*pz(pI,pJ+1,pK)
  END DO
 END DO
END DO
!$OMP END PARALLEL DO
END SUBROUTINE g3_precond

END SUBROUTINE geotherm_3d


!----------------------------------------------------------------------------!
! spinup_geotherm (2026-12-19): SPINUP_YEARS>0 (GEOTHERM=1): heat conducts for
!   SPINUP_YEARS before step 1, from the depth-built columns of init_geotherm,
!   with the run's own conduction solver (heat_solve_x/y/z, steps of SPINUP_DT
!   years, or the run's step if 0) and no intrusion, eruption or tectonics.
!   The boundaries are those of geotherm_3d, so a long spin-up ends at its
!   steady state: air at AIR_TEMP, the heat flow GEO_QB up through the base of
!   every column, no flux through the domain sides. Afterward the run's own
!   boundaries start from the spun-up temperatures (BOTTOM_BC=1 holds the new
!   bottom row, SIDE_BC=1 the new sides). No output file gets a record; MAXTEMP
!   starts from the spun-up temperature. Writes SPINUP_INFO and SPINUP_PROFILE
!   (center column at the end).
!----------------------------------------------------------------------------!
SUBROUTINE spinup_geotherm
USE run
IMPLICIT NONE
INTEGER::sN,sNSTEP,sBB,sSB,sI,sJ,sK
DOUBLE PRECISION::sDTRUN,sDT,sCH,sCHMAX
DOUBLE PRECISION,ALLOCATABLE,DIMENSION(:,:,:)::sT0
IF (SPINUP_YEARS<=0.0) RETURN
IF (GEOTHERM/=1) THEN
 WRITE(*,*) 'spinup_geotherm: SPINUP_YEARS>0 needs GEOTHERM=1'
 STOP 1
END IF
sDTRUN=deltaTime
sDT=SPINUP_DT*3600.0*24.0*365.25
IF (sDT<=0.0) sDT=sDTRUN
sNSTEP=MAX(1,NINT(SPINUP_YEARS*3600.0*24.0*365.25/sDT))
ALLOCATE(sT0(BASE_X,BASE_Y,BASE_Z))
sT0=newA
! the boundaries of geotherm_3d for the spin-up: base heat flow GEO_QB, insulated sides
sBB=BOTTOM_BC
sSB=SIDE_BC
BOTTOM_BC=2
SIDE_BC=2
DO sK=1,BASE_Z
 DO sI=1,BASE_X
  TB_BOT(sI,sK)=GEO_QB*deltaY/face_kc(kcond(sI,1,sK),MaterialSwitch(sI,1,sK),kcond(sI,2,sK),MaterialSwitch(sI,2,sK))
 END DO
END DO
deltaTime=sDT
sCH=0.0
DO sN=1,sNSTEP
 !$OMP PARALLEL DO PRIVATE(sI,sJ,sK)
 DO sK=1,BASE_Z
  DO sJ=1,BASE_Y
   DO sI=1,BASE_X
    ap0(sI,sJ,sK)=(density(sI,sJ,sK)*cp(sI,sJ,sK)*(deltaY*deltaX*deltaZ))/(deltaTime)
   END DO
  END DO
 END DO
 !$OMP END PARALLEL DO
 DO sK=1,BASE_Z   ! (2026-12-19) the base heat flow with this step's conductivity
  DO sI=1,BASE_X
   TB_BOT(sI,sK)=GEO_QB*deltaY/face_kc(kcond(sI,1,sK),MaterialSwitch(sI,1,sK),kcond(sI,2,sK),MaterialSwitch(sI,2,sK))
  END DO
 END DO
 CALL set_face_coefficients
 CALL heat_solve_x
 CALL heat_solve_y
 CALL heat_solve_z
 CALL set_edges
 sCH=0.0
 DO sK=1,BASE_Z
  DO sJ=1,BASE_Y
   DO sI=1,BASE_X
    sCH=MAX(sCH,ABS(newA(sI,sJ,sK)-oldA(sI,sJ,sK)))
    oldA(sI,sJ,sK)=newA(sI,sJ,sK)
    Temp(sI,sJ,sK)=newA(sI,sJ,sK)
    MeltFracDikeN2(sI,sJ,sK)=MIN(MAX(MeltFracDikeN2(sI,sJ,sK),0.0D0),1.0D0)
    MeltFracDikeN1(sI,sJ,sK)=MeltFracDikeN2(sI,sJ,sK)
    MeltFracCrockN1(sI,sJ,sK)=MeltFracCrockN2(sI,sJ,sK)
    IF (MaterialSwitch(sI,sJ,sK)==2 .OR. MaterialSwitch(sI,sJ,sK)==MANTLE_MAT) THEN
     kcond(sI,sJ,sK)=rock_conductivity(MaterialSwitch(sI,sJ,sK),MeltFracDikeN1(sI,sJ,sK),newA(sI,sJ,sK))
    ELSE
     kcond(sI,sJ,sK)=rock_conductivity(MaterialSwitch(sI,sJ,sK),MeltFracCrockN1(sI,sJ,sK),newA(sI,sJ,sK))
    END IF
   END DO
  END DO
 END DO
END DO
deltaTime=sDTRUN
BOTTOM_BC=sBB
SIDE_BC=sSB
! the run's boundaries from the spun-up temperatures (as init_boundaries)
DO sK=1,BASE_Z
 DO sJ=1,BASE_Y
  TB_XLO(sJ,sK)=Temp(1,sJ,sK)
  TB_XHI(sJ,sK)=Temp(BASE_X,sJ,sK)
 END DO
END DO
DO sJ=1,BASE_Y
 DO sI=1,BASE_X
  TB_ZLO(sI,sJ)=Temp(sI,sJ,1)
  TB_ZHI(sI,sJ)=Temp(sI,sJ,BASE_Z)
 END DO
END DO
DO sK=1,BASE_Z
 DO sI=1,BASE_X
  IF (BOTTOM_BC==2) THEN
   IF (BOTTOM_FLUX>0.0) THEN
    TB_BOT(sI,sK)=BOTTOM_FLUX*deltaY/kcond(sI,1,sK)
   ELSE
    TB_BOT(sI,sK)=Temp(sI,1,sK)-Temp(sI,2,sK)
   END IF
  ELSE
   TB_BOT(sI,sK)=Temp(sI,1,sK)
  END IF
 END DO
END DO
DO sJ=1,BASE_Y
 W(sJ)=Temp(BASE_X/2,sJ,BASE_Z/2)
 E(sJ)=W(sJ)
END DO
MAXTEMP=newA
sCHMAX=MAXVAL(ABS(newA-sT0))
OPEN(987664,FILE='SPINUP_INFO')
WRITE(987664,'(A,F14.1,A,F10.1,A,I8)') 'spin-up ',SPINUP_YEARS,' yr in steps of ',sDT/(3600.0*24.0*365.25),' yr: ',sNSTEP
WRITE(987664,'(A,F10.3,A)') 'heat flow up through the base during the spin-up ',1000.0*GEO_QB,' mW/m2'
WRITE(987664,'(A,ES12.4)') 'largest change in the last step (C) ',sCH
WRITE(987664,'(A,F10.3)') 'largest change from the depth-built start (C) ',sCHMAX
CLOSE(987664)
OPEN(987665,FILE='SPINUP_PROFILE')
WRITE(987665,'(A)') 'J  T_start(C)  T_end(C)  material   (center column; spinup_geotherm)'
DO sJ=BASE_Y,1,-1
 WRITE(987665,'(I5,2F12.4,I5)') sJ,sT0(BASE_X/2,sJ,BASE_Z/2),Temp(BASE_X/2,sJ,BASE_Z/2),MaterialSwitch(BASE_X/2,sJ,BASE_Z/2)
END DO
CLOSE(987665)
DEALLOCATE(sT0)
END SUBROUTINE spinup_geotherm

