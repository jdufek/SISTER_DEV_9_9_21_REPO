!----------------------------------------------------------------------------!
! init_conductivity (2026-12-19): room-temperature solid conductivity k0 of
!   each material (K0_MAT, run_mod.f90) from its MELTS mineral mode, used by
!   rock_conductivity when CONDUCTIVITY (K_ROCK) is 0.
!   For materials 1-6 and 11: the mineral tables (ALBITE_n ... SPINEL_n, volume
!   fractions of the whole system with LIQUID_n) at the first row with melt,
!   the solid part renormalized to 1, in each of the 10 pressure columns;
!   k0 = geometric mean of the mineral conductivities weighted by the mode
!   (the usual mixing rule for crystalline rocks), averaged (geometric) over
!   the pressure columns. The mode is that of the rock near its solidus; the
!   subsolidus mode is not in the tables.
!   Mantle (MANTLE_MAT): spinel lherzolite, 60 % olivine (Fo90: forsterite
!   0.9 / fayalite 0.1), 25 % orthopyroxene, 15 % clinopyroxene, same rule.
!   Other materials keep 3.0.
!   Mineral conductivities (W/m/K, room temperature): values of the Horai
!   (1971) / Clauser and Huenges (1995) compilation; hedenbergite takes the
!   augite value and ferrosilite the hypersthene value (no end-member data).
!   They are to be checked against the originals.
!   Writes CONDUCTIVITY_INFO: mode, k0, and k at 200, 400 and 600 C.
!----------------------------------------------------------------------------!
SUBROUTINE init_conductivity
USE run
IMPLICIT NONE
INTEGER,PARAMETER::KC_N=18,KC_NM=7
CHARACTER(LEN=12),PARAMETER::KC_MIN(KC_N)=(/'ALBITE      ','ANORTHITE   ','SANIDINE    ','QUARTZ      ', &
  'DIOPSIDE    ','HEDENBERGITE','ENSTATITE   ','FERROSILITE ','FORSTERITE  ','FAYALITE    ','PYROPE      ', &
  'ALMANDINE   ','GROSSULAR   ','SPINEL      ','ILMENITE    ','HORNBLENDE  ','PARGASITE   ','PHLOGOPITE  '/)
DOUBLE PRECISION,PARAMETER::KC_KMIN(KC_N)=(/2.31D0,1.68D0,2.31D0,7.69D0,4.66D0,3.82D0,4.47D0,3.95D0,5.03D0,3.16D0, &
  3.18D0,3.31D0,5.48D0,9.48D0,2.38D0,2.81D0,2.81D0,2.02D0/)
INTEGER,PARAMETER::KC_MAT(KC_NM)=(/1,2,3,4,5,6,11/)
CHARACTER(LEN=3)::kc_s
CHARACTER(LEN=40)::kc_f
INTEGER::kc_i,kc_m,kc_p,kc_r,kc_row,kc_u
DOUBLE PRECISION::kc_tab(KC_N,20,10),kc_liq(20,10),kc_w(KC_N),kc_wavg(KC_N),kc_sol,kc_lk,kc_lkp
LOGICAL::kc_there
IF (K_ROCK>0.0) THEN
 OPEN(987666,FILE='CONDUCTIVITY_INFO')
 WRITE(987666,'(A,F8.3,A,F8.3,A)') 'CONDUCTIVITY ',K_ROCK,' W/m/K for every solid (INPUT); melt ',K_MELT,' W/m/K'
 CLOSE(987666)
 RETURN
END IF
OPEN(987666,FILE='CONDUCTIVITY_INFO')
WRITE(987666,'(A)') 'Solid conductivity from the MELTS mineral modes (init_conductivity, conductivity.f90)'
WRITE(987666,'(A,F6.1,A,F6.3,A)') 'k(T) = k0/(1.007+T(0.0036-0.0072/k0)), T capped at ',K_T_CAP,' C; melt ',K_MELT,' W/m/K'
DO kc_m=1,KC_NM
 WRITE(kc_s,'(I0)') KC_MAT(kc_m)
 kc_u=987667
 kc_f='LIQUID_'//TRIM(kc_s)
 INQUIRE(FILE=TRIM(kc_f),EXIST=kc_there)
 IF (.NOT. kc_there) THEN
  WRITE(*,*) 'init_conductivity: missing table ',TRIM(kc_f),' (CONDUCTIVITY 0 needs the MELTS mineral tables)'
  STOP 1
 END IF
 OPEN(kc_u,FILE=TRIM(kc_f),STATUS='OLD',ACTION='READ')
 DO kc_r=1,20
  READ(kc_u,'(10F10.4)') kc_liq(kc_r,:)
 END DO
 CLOSE(kc_u)
 DO kc_i=1,KC_N
  kc_f=TRIM(KC_MIN(kc_i))//'_'//TRIM(kc_s)
  INQUIRE(FILE=TRIM(kc_f),EXIST=kc_there)
  IF (.NOT. kc_there) THEN
   WRITE(*,*) 'init_conductivity: missing table ',TRIM(kc_f)
   STOP 1
  END IF
  OPEN(kc_u,FILE=TRIM(kc_f),STATUS='OLD',ACTION='READ')
  DO kc_r=1,20
   READ(kc_u,'(10F10.4)') kc_tab(kc_i,kc_r,:)
  END DO
  CLOSE(kc_u)
 END DO
 kc_lk=0.0
 kc_wavg=0.0
 DO kc_p=1,10
  kc_row=0
  DO kc_r=1,20
   IF (kc_liq(kc_r,kc_p)>0.0) THEN
    kc_row=kc_r
    EXIT
   END IF
  END DO
  IF (kc_row==0) kc_row=1
  kc_sol=0.0
  DO kc_i=1,KC_N
   kc_w(kc_i)=MAX(kc_tab(kc_i,kc_row,kc_p),0.0D0)
   kc_sol=kc_sol+kc_w(kc_i)
  END DO
  kc_lkp=0.0
  DO kc_i=1,KC_N
   kc_w(kc_i)=kc_w(kc_i)/kc_sol
   kc_lkp=kc_lkp+kc_w(kc_i)*LOG(KC_KMIN(kc_i))
  END DO
  kc_lk=kc_lk+kc_lkp/10.0
  kc_wavg=kc_wavg+kc_w/10.0
 END DO
 K0_MAT(KC_MAT(kc_m))=EXP(kc_lk)
 WRITE(987666,'(A,I3,A,F6.3,A,3F7.3)') 'material',KC_MAT(kc_m),'  k0 ',K0_MAT(KC_MAT(kc_m)),'   k at 200, 400, 600 C ', &
   rock_conductivity(KC_MAT(kc_m),0.0D0,200.0D0),rock_conductivity(KC_MAT(kc_m),0.0D0,400.0D0),rock_conductivity(KC_MAT(kc_m),0.0D0,600.0D0)
 DO kc_i=1,KC_N
  IF (kc_wavg(kc_i)>0.001) WRITE(987666,'(A,A12,F7.3,A,F6.2)') '     ',KC_MIN(kc_i),kc_wavg(kc_i),'  k ',KC_KMIN(kc_i)
 END DO
END DO
! mantle: spinel lherzolite (olivine Fo90 60 %, orthopyroxene 25 %, clinopyroxene 15 %)
K0_MAT(MANTLE_MAT)=EXP(0.54D0*LOG(KC_KMIN(9))+0.06D0*LOG(KC_KMIN(10))+0.25D0*LOG(KC_KMIN(7))+0.15D0*LOG(KC_KMIN(5)))
WRITE(987666,'(A,I3,A,F6.3,A,3F7.3)') 'material',MANTLE_MAT,'  k0 ',K0_MAT(MANTLE_MAT),'   k at 200, 400, 600 C ', &
  rock_conductivity(MANTLE_MAT,0.0D0,200.0D0),rock_conductivity(MANTLE_MAT,0.0D0,400.0D0),rock_conductivity(MANTLE_MAT,0.0D0,600.0D0)
WRITE(987666,'(A)') '     spinel lherzolite: olivine 0.60 (Fo90), orthopyroxene 0.25, clinopyroxene 0.15 (assumed)'
CLOSE(987666)
END SUBROUTINE init_conductivity
