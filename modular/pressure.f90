!----------------------------------------------------------------------------!
! Lithostatic pressure (added 2026-12-18).
!
! LITHO_P(I,J,K) is the pressure (Pa) at the center of cell (I,J,K). It is the
! pressure used to pick the row of the melting tables (the solidus and
! liquidus of material 11 in the three heat sweeps, init_melt_fraction and the
! eruptive residual temperature in eruption).
!
! PRESSURE_MODE 1 (default): density integrated down each column from its own
!   ground surface,
!     P(J) = g * ( sum of rho*dy over the rock rows above J + rho(J)*dy/2 ),
!   so that P=0 at the top of the top rock row JSRF(I,K). The air above the
!   ground adds nothing (the air pressure, 0.1 MPa, is far below the 100 MPa
!   step of the tables). rho is the solid density of each cell's material with
!   no melt, the same values init_properties starts from:
!     1 amphibolite 3174, 2 mantle and basalt 3229, 3 3135,
!     4, 5, 6 (1-POROSITY)*(2650, 2540, 2443)+1000*POROSITY, 11 2600,
!     any other material 2700.
!   Melt is not counted: a partly molten cell weighs the same as solid rock.
!   (2026-12-19) With MELTS_DENSITY=1 materials 1-6 and 11 weigh their MELTS crystal density instead (row 1 of
!   SOLID_DENSITY_TABLE_n at the pressure of the top of the cell; melt_curve.f90, mc_rho at melt fraction 0), mixed
!   with water by POROSITY for 4, 5 and 6 as before; the mantle and air keep their values.
! PRESSURE_MODE 0: the earlier constant-density pressure,
!     P(J) = dy*(JSRF(I,K)-J)*9.81*2700, measured from the top of the top rock
!   row to the top of cell J (the formula the code used before), kept for
!   comparisons with earlier runs.
!
! init_pressure: allocates LITHO_P, fills it and writes PRESSURE_INFO (the
!   center column, both modes). update_pressure: refills it from the current
!   materials and ground surface; called every step after intrusion and
!   eruption have changed the materials.
!----------------------------------------------------------------------------!
SUBROUTINE init_pressure
USE run
IMPLICIT NONE
INTEGER::pI,pK,pJ
DOUBLE PRECISION::p_old
DOUBLE PRECISION,EXTERNAL::litho_rho

IF (PRESSURE_MODE<0 .OR. PRESSURE_MODE>1) THEN
 WRITE(*,*) 'init_pressure: PRESSURE_MODE must be 0 or 1; INPUT has',PRESSURE_MODE
 STOP
END IF

ALLOCATE(LITHO_P(BASE_X,BASE_Y,BASE_Z))
CALL update_pressure

! center column: row, depth of the cell center below the ground (m), material,
! density used (kg/m3), pressure in use (MPa), constant-density pressure (MPa)
pI=BASE_X/2
pK=BASE_Z/2
OPEN(987664,FILE='PRESSURE_INFO')
WRITE(987664,'(A,I2,A,I5,A,I5)') '# PRESSURE_MODE',PRESSURE_MODE,'  center column I',pI,' K',pK
WRITE(987664,'(A)') '# J  depth_m  material  rho  P_MPa  P_2700_MPa'
DO pJ=JSRF(pI,pK),1,-1
 p_old=DY*REAL(JSRF(pI,pK)-pJ)*9.81*2700.0
 WRITE(987664,'(I5,F12.1,I5,F9.1,2F11.3)') pJ,(REAL(JSRF(pI,pK)-pJ)+0.5)*DY,MaterialSwitch(pI,pJ,pK), &
      litho_rho(MaterialSwitch(pI,pJ,pK),POROSITY(pI,pJ,pK),LITHO_P(pI,pJ,pK)/1.0e8),LITHO_P(pI,pJ,pK)/1.0e6,p_old/1.0e6
END DO
CLOSE(987664)

END SUBROUTINE init_pressure


SUBROUTINE update_pressure
USE run
IMPLICIT NONE
INTEGER::pI,pK,pJ
DOUBLE PRECISION::p_top,p_rho
DOUBLE PRECISION,EXTERNAL::litho_rho

IF (PRESSURE_MODE==0) THEN
 DO pK=1,BASE_Z
  DO pJ=1,BASE_Y
   DO pI=1,BASE_X
    LITHO_P(pI,pJ,pK)=DY*REAL(JSRF(pI,pK)-pJ)*9.81*2700.0
   END DO
  END DO
 END DO
 RETURN
END IF

! (2026-12-27) OpenMP: columns are independent (each sums down its own column, in the same order as before)
!$OMP PARALLEL DO COLLAPSE(2) PRIVATE(pI,pJ,pK,p_top,p_rho)
DO pK=1,BASE_Z
 DO pI=1,BASE_X
  DO pJ=BASE_Y,JSRF(pI,pK)+1,-1
   LITHO_P(pI,pJ,pK)=0.0
  END DO
  p_top=0.0
  DO pJ=JSRF(pI,pK),1,-1
   p_rho=litho_rho(MaterialSwitch(pI,pJ,pK),POROSITY(pI,pJ,pK),p_top/1.0e8)
   LITHO_P(pI,pJ,pK)=p_top+0.5*p_rho*9.81*DY
   p_top=p_top+p_rho*9.81*DY
  END DO
 END DO
END DO
!$OMP END PARALLEL DO
END SUBROUTINE update_pressure


! Solid density (kg/m3, no melt) of a material, from the init_properties
! formulas at melt fraction 0. Air weighs nothing here.
! (2026-12-19) lr_pk: pressure (kbar) for the MELTS crystal density (MELTS_DENSITY=1)
DOUBLE PRECISION FUNCTION litho_rho(lr_mat,lr_phi,lr_pk)
USE run, ONLY: AIR_MAT,MANTLE_MAT
USE melt_curve, ONLY: mc_rho
IMPLICIT NONE
INTEGER,INTENT(IN)::lr_mat
DOUBLE PRECISION,INTENT(IN)::lr_phi,lr_pk
SELECT CASE (lr_mat)
CASE (1)
 litho_rho=mc_rho(1,lr_pk,0.0D0,3174.0D0)
CASE (2)
 litho_rho=mc_rho(2,lr_pk,0.0D0,3229.0D0)
CASE (MANTLE_MAT)
 litho_rho=3229.0
CASE (3)
 litho_rho=mc_rho(3,lr_pk,0.0D0,3135.0D0)
CASE (4)
 litho_rho=(1.0-lr_phi)*mc_rho(4,lr_pk,0.0D0,2650.0D0)+1000.0*lr_phi
CASE (5)
 litho_rho=(1.0-lr_phi)*mc_rho(5,lr_pk,0.0D0,2540.0D0)+1000.0*lr_phi
CASE (6)
 litho_rho=(1.0-lr_phi)*mc_rho(6,lr_pk,0.0D0,2443.0D0)+1000.0*lr_phi
CASE (11)
 litho_rho=mc_rho(11,lr_pk,0.0D0,2600.0D0)
CASE (AIR_MAT)
 litho_rho=0.0
CASE DEFAULT
 litho_rho=2700.0
END SELECT
END FUNCTION litho_rho
