!----------------------------------------------------------------------------!
! heat_solve_z: Conduction sweep along z (lines in I, J) with melt-fraction update
! Moved verbatim from Sisters_BIN_2.f90 lines 4967-5603 (commit 3a8d90d).
!----------------------------------------------------------------------------!
SUBROUTINE heat_solve_z
USE run
USE melt_curve, ONLY: mc_has,mc_source,mc_update   ! table melting curves (2026-12-19)
IMPLICIT NONE
DOUBLE PRECISION::HS_PK,HS_COEF   ! cell pressure (kbar), density*volume/dt (2026-12-19)
JUNK=.TRUE.
IF (JUNK) THEN

!---------------------------
!(2026-12-15) OpenMP: the lines of this sweep are independent (each reads only its own cells,
!the coefficients and oldA), so they are shared among threads; results do not depend on the
!number of threads. Scalars and the 1-D work arrays set per line are private.
!(2026-12-27) loop order J outer, I inner, blocks of 16 adjacent I lines per thread: consecutive lines share cache
!lines (x is contiguous in memory), and neighboring threads seldom write the same cache line. Before, I outer and
!J inner with one line per chunk, so each fetched cache line served one point (profile: this sweep cost 4-5x the
!x sweep). Each line is solved exactly as before, so results are unchanged.
!$OMP PARALLEL DO COLLAPSE(2) SCHEDULE(DYNAMIC,16) DEFAULT(SHARED) &
!$OMP PRIVATE(HS_PK,HS_COEF,I,J,K,ConvergeCheck,ErrorCount,FSLOPECROCKER,FSLOPECROCKER11,FSLOPEDIKER,FreezeCrock,FreezeDike,ISEGD,MeltCrock,MeltDifference,MeltDike,PRESSURE_1,PRESSURE_2,PRESSURE_3,Residual2,P_Z,Q_Z,d_Z)
DO J=1,BASE_Y
!----------J loop (2026-12-27: now the outer loop)


!---------------------------
DO I=2,BASE_X-1
!----------I loop (2026-12-27: now the inner loop)


MeltDifference=100.0
ErrorCount=1
Residual2=.001
ConvergeCheck=0.0

DO WHILE (MeltDifference>Residual2*(10.0**ConvergeCheck))
!write(12123,*)2,ZZ,MeltDifference
!write(12123,*)I,Residual2*(10.0**ConvergeCheck)


ErrorCount=ErrorCount+1

IF (ErrorCount>100) THEN
ConvergeCheck=ConvergeCheck+1.0
END IF






!DO WHILE (MeltDifference>.00001)

DO K=1,BASE_Z
!(2026-12-19) MELT_LINEAR=0: latent heat from the table melting curve of the material at the cell's pressure
!(melt_curve.f90); MELT_LINEAR=1: the per-material linear blocks below
IF (MELT_LINEAR==0) THEN
 IF (mc_has(MaterialSwitch(I,J,K))) THEN
  HS_PK=LITHO_P(I,J,K)/1.0e8   ! Pa to kbar
  HS_COEF=density(I,J,K)*deltaX*deltaY*deltaZ/deltaTime
  IF (MaterialSwitch(I,J,K)==2 .OR. MaterialSwitch(I,J,K)==MANTLE_MAT) THEN
   CALL mc_source(MaterialSwitch(I,J,K),HS_PK,newA(I,J,K),MeltFracDikeN1(I,J,K),MeltFracDikeN2(I,J,K), &
        HS_COEF,LatentDike,Su(I,J,K),Sp(I,J,K))
  ELSE
   CALL mc_source(MaterialSwitch(I,J,K),HS_PK,newA(I,J,K),MeltFracCrockN1(I,J,K),MeltFracCrockN2(I,J,K), &
        HS_COEF,LatentCrock,Su(I,J,K),Sp(I,J,K))
  END IF
 ELSE   ! no melting curve (air; the mantle, which does not melt): no latent heat (2026-12-19)
  Su(I,J,K)=0.0
  Sp(I,J,K)=0.0
 END IF
 CYCLE
END IF


!Determine if in Crust or refractory mantle
IF (MaterialSwitch(I,J,K)/=MANTLE_MAT) THEN   ! not mantle (the mantle is its own material; 2026-12-18)
MeltDike=MeltDikeC
FreezeDike=FreezeDikeC
ELSE
!refrac - arbitrarily high value
MeltDike=1500.0
FreezeDike=1300.0


END IF




  IF (MaterialSwitch(I,J,K)==1) Then
  MeltCrock=MeltCrock1
  FreezeCrock=FreezeCrock1

   IF (newA(I,J,K)<=FreezeCrock) Then
    Sp(I,J,K)=0.0
    Su(I,J,K)=0.0
   ElSE IF (newA(I,J,K)>FreezeCrock .and. newA(I,J,K)<MeltCrock) Then
!DUFEK CHECKPOINT

FSLOPECROCKER=FSLOPECROCKER1 !(-3.7035e-8)*(newA(I,J,K)**2)+(7.4216e-5)*(newA(I,J,K))-.0343

    Sp(I,J,K)=-1*(LatentCrock*density(I,J,K)*FSLOPECROCKER*deltaX*deltaY*deltaZ)/(deltaTime)
    ! Latent-heat fix (2026-12-14, branch latent-heat-fix): deltaZ was missing here; Sp
    ! and every other latent term use the full cell volume
    Su(I,J,K)=(LatentCrock*density(I,J,K)*deltaX*deltaY*deltaZ)/(deltaTime)

    Su(I,J,K)=Su(I,J,K)* &
         ((MeltFracCrockN1(I,J,K)-MeltFracCrockN2(I,J,K))+FSLOPECROCKER*(MeltFracCrockN2(I,J,K)*(MeltCrock-FreezeCrock)+FreezeCrock))

   ELSE IF (newA(I,J,K)>=MeltCrock)Then
    Su(I,J,K)=0.0
    Sp(I,J,K)=0.0
   END IF
  END IF




 IF (MaterialSwitch(I,J,K)==3) Then
   MeltCrock=MeltCrock3
   FreezeCrock=FreezeCrock3

   IF (newA(I,J,K)<=FreezeCrock) Then
    Sp(I,J,K)=0.0
    Su(I,J,K)=0.0
   ElSE IF (newA(I,J,K)>FreezeCrock .and. newA(I,J,K)<MeltCrock) Then
!DUFEK CHECKPOINT
    FSLOPECROCKER=FSLOPECROCKER3 !(-2.9e-5)*newA(I,J,K)+3.92e-2 !


 Sp(I,J,K)=-1*(LatentCrock*density(I,J,K)*FSLOPECROCKER*deltaX*deltaY*deltaZ)/(deltaTime)
    Su(I,J,K)=(LatentCrock*density(I,J,K)*deltaX*deltaY*deltaZ)/(deltaTime)
    Su(I,J,K)=Su(I,J,K)* &
         ((MeltFracCrockN1(I,J,K)-MeltFracCrockN2(I,J,K))+FSLOPECROCKER*(MeltFracCrockN2(I,J,K)*(MeltCrock-FreezeCrock)+FreezeCrock))

   ELSE IF (newA(I,J,K)>=MeltCrock)Then
    Su(I,J,K)=0.0
    Sp(I,J,K)=0.0
   END IF
  END IF


 IF (MaterialSwitch(I,J,K)==4) Then
   MeltCrock=MeltCrock4
   FreezeCrock=FreezeCrock4

   IF (newA(I,J,K)<=FreezeCrock) Then
    Sp(I,J,K)=0.0
    Su(I,J,K)=0.0
   ElSE IF (newA(I,J,K)>FreezeCrock .and. newA(I,J,K)<MeltCrock) Then
!DUFEK CHECKPOINT
    FSLOPECROCKER=FSLOPECROCKER4 !(9.1198e-5)*newA(I,J,K)-9.9846e-2
    Sp(I,J,K)=-1*(LatentCrock*density(I,J,K)*FSLOPECROCKER*deltaX*deltaY*deltaZ)/(deltaTime)
    Su(I,J,K)=(LatentCrock*density(I,J,K)*deltaX*deltaY*deltaZ)/(deltaTime)
    Su(I,J,K)=Su(I,J,K)* &
         ((MeltFracCrockN1(I,J,K)-MeltFracCrockN2(I,J,K))+FSLOPECROCKER*(MeltFracCrockN2(I,J,K)*(MeltCrock-FreezeCrock)+FreezeCrock))

   ELSE IF (newA(I,J,K)>=MeltCrock)Then
    Su(I,J,K)=0.0
    Sp(I,J,K)=0.0
   END IF
  END IF

 IF (MaterialSwitch(I,J,K)==5) Then
   MeltCrock=MeltCrock5
   FreezeCrock=FreezeCrock5

   IF (newA(I,J,K)<=FreezeCrock) Then
    Sp(I,J,K)=0.0
    Su(I,J,K)=0.0
   ElSE IF (newA(I,J,K)>FreezeCrock .and. newA(I,J,K)<MeltCrock) Then
!DUFEK CHECKPOINT


!DUFEK CHECKPOINT
    FSLOPECROCKER=FSLOPECROCKER5 !(-2.9e-5)*newA(I,J,K)+3.92e-2 !
    Sp(I,J,K)=-1*(LatentCrock*density(I,J,K)*FSLOPECROCKER*deltaX*deltaY*deltaZ)/(deltaTime)
    Su(I,J,K)=(LatentCrock*density(I,J,K)*deltaX*deltaY*deltaZ)/(deltaTime)
    Su(I,J,K)=Su(I,J,K)* &
         ((MeltFracCrockN1(I,J,K)-MeltFracCrockN2(I,J,K))+FSLOPECROCKER*(MeltFracCrockN2(I,J,K)*(MeltCrock-FreezeCrock)+FreezeCrock))

   ELSE IF (newA(I,J,K)>=MeltCrock)Then
    Su(I,J,K)=0.0
    Sp(I,J,K)=0.0
   END IF
  END IF


 IF (MaterialSwitch(I,J,K)==6) Then
   MeltCrock=MeltCrock6
   FreezeCrock=FreezeCrock6

   IF (newA(I,J,K)<=FreezeCrock) Then
    Sp(I,J,K)=0.0
    Su(I,J,K)=0.0
   ElSE IF (newA(I,J,K)>FreezeCrock .and. newA(I,J,K)<MeltCrock) Then
!DUFEK CHECKPOINT
    FSLOPECROCKER=FSLOPECROCKER6 !(-2.9e-5)*newA(I,J,K)+3.92e-2 !
    Sp(I,J,K)=-1*(LatentCrock*density(I,J,K)*FSLOPECROCKER*deltaX*deltaY*deltaZ)/(deltaTime)
    Su(I,J,K)=(LatentCrock*density(I,J,K)*deltaX*deltaY*deltaZ)/(deltaTime)
    Su(I,J,K)=Su(I,J,K)* &
         ((MeltFracCrockN1(I,J,K)-MeltFracCrockN2(I,J,K))+FSLOPECROCKER*(MeltFracCrockN2(I,J,K)*(MeltCrock-FreezeCrock)+FreezeCrock))

   ELSE IF (newA(I,J,K)>=MeltCrock)Then
    Su(I,J,K)=0.0
    Sp(I,J,K)=0.0
   END IF
  END IF

 IF (MaterialSwitch(I,J,K)==11) Then
!   MeltCrock=MeltCrock11
!   FreezeCrock=FreezeCrock11

!For 11 phase first, modify MeltCrock, FreezeCrock, FSLOPECROCKER based on pressure conditiong
 !3_6_25:

!Determine nearest pressure
PRESSURE_1=LITHO_P(I,J,K)   ! lithostatic pressure of the cell, pressure.f90 (2026-12-18)
PRESSURE_2=PRESSURE_1/(1000.0*1e5) !Converts to kbar
PRESSURE_3=int(PRESSURE_2)

IF (PRESSURE_3<1) PRESSURE_3=1
IF (PRESSURE_3>10) PRESSURE_3=10

!Adjust solidus, liquidus and gradient
FreezeCrock=TEMPERATURE_TABLE_11(PRESSURE_3,1)
MeltCrock=TEMPERATURE_TABLE_11(PRESSURE_3,20)
FSLOPECROCKER11=1./(MeltCrock11-FreezeCrock11)

   IF (newA(I,J,K)<=FreezeCrock) Then
    Sp(I,J,K)=0.0
    Su(I,J,K)=0.0
   ElSE IF (newA(I,J,K)>FreezeCrock .and. newA(I,J,K)<MeltCrock) Then
!DUFEK CHECKPOINT
    FSLOPECROCKER= FSLOPECROCKER11 !(-2.9e-5)*newA(I,J,K)+3.92e-2 !
    Sp(I,J,K)=-1*(LatentCrock*density(I,J,K)*FSLOPECROCKER*deltaX*deltaY*deltaZ)/(deltaTime)
    Su(I,J,K)=(LatentCrock*density(I,J,K)*deltaX*deltaY*deltaZ)/(deltaTime)
    Su(I,J,K)=Su(I,J,K)* &
         ((MeltFracCrockN1(I,J,K)-MeltFracCrockN2(I,J,K))+FSLOPECROCKER*(MeltFracCrockN2(I,J,K)*(MeltCrock-FreezeCrock)+FreezeCrock))

   ELSE IF (newA(I,J,K)>=MeltCrock)Then
    Su(I,J,K)=0.0
    Sp(I,J,K)=0.0
   END IF
  END IF




 IF (MaterialSwitch(I,J,K)==2 .OR. MaterialSwitch(I,J,K)==MANTLE_MAT) Then
   IF (newA(I,J,K)<=FreezeDike) Then
   Sp(I,J,K)=0.0
   Su(I,J,K)=0.0
   ElSE IF (newA(I,J,K)>=FreezeDike .and. newA(I,J,K)<MeltDike) Then
      ISEGD=1   !segment of the sill melting curve containing newA (table curve, 2026-12-15)
      DO WHILE (ISEGD<NSEGD)
       IF (newA(I,J,K)<DikeInterv(ISEGD+1)) EXIT
       ISEGD=ISEGD+1
      END DO
        FSLOPEDIKER=fslopedike(ISEGD)
        Sp(I,J,K)=-1*(LatentDike*density(I,J,K)*FSLOPEDIKER*deltaX*deltaY*deltaZ)/(deltaTime)

        Su(I,J,K)=(LatentDike*density(I,J,K)*deltaX*deltaY*deltaZ)/(deltaTime)
        Su(I,J,K)=Su(I,J,K)*((MeltFracDikeN1(I,J,K)-MeltFracDikeN2(I,J,K))+FSLOPEDIKER&
*((1./FSLOPEDIKER)*(MeltFracDikeN2(I,J,K)-DikeMF(ISEGD))+DikeInterv(ISEGD)))
!  *(MeltFracDikeN2(I,J)+.379)/6.536e-4)


ELSE IF (newA(I,J,K)>=MeltDike)Then
    Su(I,J,K)=0.0
    Sp(I,J,K)=0.0
   END IF
  END IF
END DO
!K loop

!write(3,*) Sp(50,50)

DO K=2,BASE_Z-1
 d_Z(K)=ap0(I,J,K)+alphaZ(I,J,K)+betaZ(I,J,K)-Sp(I,J,K)
END DO
d_Z(1)=1.
d_Z(BASE_Z)=1.

!oldA(I,1)=600.0

!Set up P and Q terms

!P(1)=-1.0
P_Z(1)=0.0
!Q(1)=oldA(I,1)+oldA(I,2)
Q_Z(1)=E(J) !bottom_mark  !MARK1  W(I)
! side options (2026-12-18): 1 starting temperature, 2 zero flux (cell 1 = cell 2)
IF (SIDE_BC==1) Q_Z(1)=TB_ZLO(I,J)
IF (SIDE_BC==2) THEN
 P_Z(1)=1.0
 Q_Z(1)=0.0
END IF


!P(1)=(1.0/((aP0(1,1))+alpha(1,1)))*alpha(1,1)
!Q(1)=ap0(1,1)*(1.0/((aP0(1,1))+alpha(1,1)))*oldA(I,1)

DO K=2,BASE_Z-1
P_Z(K)=alphaZ(I,J,K)/(d_Z(K)-betaZ(I,J,K)*P_Z(K-1))
Q_Z(K)=((betaZ(I,J,K)*(Q_Z(K-1))+Su(I,J,K)+ap0(I,J,K)*Temp(I,J,K))/(d_Z(K)-betaZ(I,J,K)*P_Z(K-1)))
IF (MaterialSwitch(I,J,K)==AIR_MAT) THEN   ! air: fixed at AIR_TEMP (2026-12-18)
 P_Z(K)=0.0
 Q_Z(K)=AIR_TEMP
END IF
END DO

!write(9812,*) ZZ,'Kloop'
!write(9812,*) alphaZ(50,50,50),betaZ(50,50,50)
!write(9812,*)ap0(50,50,50),d_Z(50),P_Z(50)
!write(9812,*)Q_Z(50)

!Q_Z(BASE_Z)=W(J)!E(I) !MARK
newA(I,J,BASE_Z)=W(J) !Q_Y(BASE_Z)
! side options (2026-12-18): 1 starting temperature, 2 zero flux (cell BASE_Z = cell BASE_Z-1)
IF (SIDE_BC==1) newA(I,J,BASE_Z)=TB_ZHI(I,J)
IF (SIDE_BC==2) newA(I,J,BASE_Z)=Q_Z(BASE_Z-1)/(1.0-P_Z(BASE_Z-1))


DO K=BASE_Z-1,1,-1
 newA(I,J,K)=(P_Z(K)*newA(I,J,K+1))+Q_Z(K)
END DO



!
!---------------------Calculate MeltFraction-----------------
!

DO K=2,BASE_Z-1
!(2026-12-19) MELT_LINEAR=0: melt fraction from the table melting curve at the cell's pressure (melt_curve.f90)
IF (MELT_LINEAR==0) THEN
 IF (mc_has(MaterialSwitch(I,J,K))) THEN
  HS_PK=LITHO_P(I,J,K)/1.0e8   ! Pa to kbar
  IF (MaterialSwitch(I,J,K)==2 .OR. MaterialSwitch(I,J,K)==MANTLE_MAT) THEN
   MeltFracDikeN3(I,J,K)=mc_update(MaterialSwitch(I,J,K),HS_PK,newA(I,J,K),MeltFracDikeN2(I,J,K),relax)
  ELSE
   MeltFracCrockN3(I,J,K)=mc_update(MaterialSwitch(I,J,K),HS_PK,newA(I,J,K),MeltFracCrockN2(I,J,K),relax)
  END IF
 ELSE IF (MaterialSwitch(I,J,K)==MANTLE_MAT) THEN
  MeltFracDikeN3(I,J,K)=0.0   ! the mantle does not melt (2026-12-19)
 END IF
 CYCLE
END IF



!Determine if in Crust or refractory mantle
IF (MaterialSwitch(I,J,K)/=MANTLE_MAT) THEN   ! not mantle (the mantle is its own material; 2026-12-18)
MeltDike=MeltDikeC
FreezeDike=FreezeDikeC
ELSE
!refrac - arbitrarily high value
MeltDike=1500.0
FreezeDike=1300.0
END IF




 IF (MaterialSwitch(I,J,K)==1) Then
  MeltCrock=MeltCrock1
  FreezeCrock=FreezeCrock1

  IF (newA(I,J,K)<=FreezeCrock) Then
   MeltFracCrockN3(I,J,K)=0.0
  ElSE IF (newA(I,J,K)>FreezeCrock .and. newA(I,J,K)<MeltCrock) Then
!DUFEK CHECKPOINT

FSLOPECROCKER=FSLOPECROCKER1 !(-3.7035e-8)*(newA(I,J,K)**2)+(7.4216e-5)*(newA(I,J,K))-.0343
!FSLOPECROCKER=(-26.66217e-10*(newA(I,J)**2))+(9.77664e-6*(newA(I,J)))-3.40261e-3
!FSLOPECROCKER=5.33636e-6*newA(I,J)-1.57347e-3


!MeltFracCrockN3(I,J)=((-1.2345e-8)*newA(I,J)**3)+((3.7108e-5)*newA(I,J)**2)+((-.0343)*newA(I,J))+10.0096

!A=-1.038050E-06
!B=4.633660E-03
!C=-3.112640E+00
!INVFUNC_T=(-1.*B+sqrt(B**2-4.*A*(C-MeltFracCrockN2(I,J))))/(2.*A)

!MeltFracCrockN3(I,J)=MeltFracCrockN2(I,J)+relax*FSLOPECROCKER*(newA(I,J)-INVFUNC_T)
!MeltFracCrockN3(I,J)=MeltFracCrockN2(I,J)+relax*(newA(I,J)-INVFUNC_T)

MeltFracCrockN3(I,J,K)=MeltFracCrockN2(I,J,K)+relax*FSLOPECROCKER*(newA(I,J,K)-(MeltFracCrockN2(I,J,K)&
  *(MeltCrock-FreezeCrock)+FreezeCrock))

!CHECKPOINT

   IF (MeltFracCrockN3(I,J,K)>1.0) Then
    MeltFracCrockN3(I,J,K)=1.0
   END IF
   IF (MeltFracCrockN3(I,J,K)<0.0) Then
       MeltFracCrockN3(I,J,K)=0.0
   END IF
    ELSE IF (newA(I,J,K)>=MeltCrock)Then
     MeltFracCrockN3(I,J,K)=1.0
   END IF
   END IF

IF (MaterialSwitch(I,J,K)==3) Then
  MeltCrock=MeltCrock3
 FreezeCrock=FreezeCrock3

  IF (newA(I,J,K)<=FreezeCrock) Then
     MeltFracCrockN3(I,J,K)=0.0
   ElSE IF (newA(I,J,K)>FreezeCrock .and. newA(I,J,K)<MeltCrock) Then
!DUFEK CHECKPOINT
      FSLOPECROCKER=FSLOPECROCKER3 !(-2.9e-5)*newA(I,J,K)+3.92e-2
!(-26.66217e-10*(newA(I,J)**2))+(9.77664e-6*(newA(I,J)))-3.40261e-3
!      MeltFracCrockN3(I,J)=(-1.455e-5)*(newA(I,J)**2)+(3.922e-2*newA(I,J))-2.535e1
!      !MeltFracCrockN2(I,J)+relax*FSLOPECROCKER*(newA(I,J)-(MeltFracCrockN2(I,J)&

!A=-1.455420E-05
!B=3.922030E-02
!C=-2.534870E+01
!INVFUNC_T=(-1.*B+sqrt(B**2-4.*A*(C-MeltFracCrockN2(I,J))))/(2.*A)

!MeltFracCrockN3(I,J)=MeltFracCrockN2(I,J)+relax*FSLOPECROCKER*(newA(I,J)-INVFUNC_T)
!MeltFracCrockN3(I,J)=MeltFracCrockN2(I,J)+relax*(newA(I,J)-INVFUNC_T)

MeltFracCrockN3(I,J,K)=MeltFracCrockN2(I,J,K)+relax*FSLOPECROCKER*(newA(I,J,K)-(MeltFracCrockN2(I,J,K)&
  *(MeltCrock-FreezeCrock)+FreezeCrock))

  IF (MeltFracCrockN3(I,J,K)>1.0) Then
    MeltFracCrockN3(I,J,K)=1.0
   END IF
   IF (MeltFracCrockN3(I,J,K)<0.0) Then
       MeltFracCrockN3(I,J,K)=0.0
   END IF
    ELSE IF (newA(I,J,K)>=MeltCrock)Then
     MeltFracCrockN3(I,J,K)=1.0
   END IF
END IF


IF (MaterialSwitch(I,J,K)==4) Then
  MeltCrock=MeltCrock4
  FreezeCrock=FreezeCrock4

  IF (newA(I,J,K)<=FreezeCrock) Then
     MeltFracCrockN3(I,J,K)=0.0
   ElSE IF (newA(I,J,K)>FreezeCrock .and. newA(I,J,K)<MeltCrock) Then
!DUFEK CHECKPOINT
      FSLOPECROCKER=FSLOPECROCKER4 !(9.1198e-5)*newA(I,J,K)-9.9846e-2
!      MeltFracCrockN3(I,J)=(-1.455e-5)*(newA(I,J)**2)+(3.922e-2*newA(I,J))-2.535e1
!A=-1.455420E-05
!B=3.922030E-02
!C=-2.534870E+01
!INVFUNC_T=(-1.*B+sqrt(B**2-4.*A*(C-MeltFracCrockN2(I,J))))/(2.*A)

!MeltFracCrockN3(I,J)=MeltFracCrockN2(I,J)+relax*FSLOPECROCKER*(newA(I,J)-INVFUNC_T)

MeltFracCrockN3(I,J,K)=MeltFracCrockN2(I,J,K)+relax*FSLOPECROCKER*(newA(I,J,K)-(MeltFracCrockN2(I,J,K)&
  *(MeltCrock-FreezeCrock)+FreezeCrock))
   IF (MeltFracCrockN3(I,J,K)>1.0) Then
    MeltFracCrockN3(I,J,K)=1.0
   END IF
   IF (MeltFracCrockN3(I,J,K)<0.0) Then
       MeltFracCrockN3(I,J,K)=0.0
   END IF
    ELSE IF (newA(I,J,K)>=MeltCrock)Then
     MeltFracCrockN3(I,J,K)=1.0
   END IF
END IF

IF (MaterialSwitch(I,J,K)==5) Then
  MeltCrock=MeltCrock5
  FreezeCrock=FreezeCrock5

  IF (newA(I,J,K)<=FreezeCrock) Then
     MeltFracCrockN3(I,J,K)=0.0
   ElSE IF (newA(I,J,K)>FreezeCrock .and. newA(I,J,K)<MeltCrock) Then
!DUFEK CHECKPOINT
      FSLOPECROCKER=FSLOPECROCKER5 !(-2.9e-5)*newA(I,J,K)+3.92e-2
!(-26.66217e-10*(newA(I,J)**2))+(9.77664e-6*(newA(I,J)))-3.40261e-3
   !   MeltFracCrockN3(I,J)=(-1.455e-5)*(newA(I,J)**2)+(3.922e-2*newA(I,J))-2.535e1

!A=-1.455420E-05
!B=3.922030E-02
!C=-2.534870E+01
!INVFUNC_T=(-1.*B+sqrt(B**2-4.*A*(C-MeltFracCrockN2(I,J))))/(2.*A)

!MeltFracCrockN3(I,J)=MeltFracCrockN2(I,J)+relax*FSLOPECROCKER*(newA(I,J)-INVFUNC_T)
MeltFracCrockN3(I,J,K)=MeltFracCrockN2(I,J,K)+relax*FSLOPECROCKER*(newA(I,J,K)-(MeltFracCrockN2(I,J,K)&
  *(MeltCrock-FreezeCrock)+FreezeCrock))

 IF (MeltFracCrockN3(I,J,K)>1.0) Then
    MeltFracCrockN3(I,J,K)=1.0
   END IF
  IF (MeltFracCrockN3(I,J,K)<0.0) Then
       MeltFracCrockN3(I,J,K)=0.0
   END IF
    ELSE IF (newA(I,J,K)>=MeltCrock)Then
     MeltFracCrockN3(I,J,K)=1.0
   END IF
END IF

IF (MaterialSwitch(I,J,K)==6) Then
  MeltCrock=MeltCrock6
  FreezeCrock=FreezeCrock6

  IF (newA(I,J,K)<=FreezeCrock) Then
     MeltFracCrockN3(I,J,K)=0.0
   ElSE IF (newA(I,J,K)>FreezeCrock .and. newA(I,J,K)<MeltCrock) Then
!DUFEK CHECKPOINT
      FSLOPECROCKER=FSLOPECROCKER6 !(-2.9e-5)*newA(I,J,K)+3.92e-2
!(-26.66217e-10*(newA(I,J)**2))+(9.77664e-6*(newA(I,J)))-3.40261e-3
!      MeltFracCrockN3(I,J)=(-1.455e-5)*(newA(I,J)**2)+(3.922e-2*newA(I,J))-2.535e1

!A=-1.455420E-05
!B=3.922030E-02
!C=-2.534870E+01
!INVFUNC_T=(-1.*B+sqrt(B**2-4.*A*(C-MeltFracCrockN2(I,J))))/(2.*A)

!MeltFracCrockN3(I,J)=MeltFracCrockN2(I,J)+relax*FSLOPECROCKER*(newA(I,J)-INVFUNC_T)

MeltFracCrockN3(I,J,K)=MeltFracCrockN2(I,J,K)+relax*FSLOPECROCKER*(newA(I,J,K)-(MeltFracCrockN2(I,J,K)&
  *(MeltCrock-FreezeCrock)+FreezeCrock))

   IF (MeltFracCrockN3(I,J,K)>1.0) Then
    MeltFracCrockN3(I,J,K)=1.0
   END IF
   IF (MeltFracCrockN3(I,J,K)<0.0) Then
       MeltFracCrockN3(I,J,K)=0.0
   END IF
    ELSE IF (newA(I,J,K)>=MeltCrock)Then
     MeltFracCrockN3(I,J,K)=1.0
   END IF
END IF

IF (MaterialSwitch(I,J,K)==11) Then
  !MeltCrock=MeltCrock11
  !FreezeCrock=FreezeCrock11

  !For 11 phase first, modify MeltCrock, FreezeCrock, FSLOPECROCKER based on pressure conditiong
 !3_6_25:

!Determine nearest pressure
PRESSURE_1=LITHO_P(I,J,K)   ! lithostatic pressure of the cell, pressure.f90 (2026-12-18)
PRESSURE_2=PRESSURE_1/(1000.0*1e5) !Converts to kbar
PRESSURE_3=int(PRESSURE_2)

IF (PRESSURE_3<1) PRESSURE_3=1
IF (PRESSURE_3>10) PRESSURE_3=10

!Adjust solidus, liquidus and gradient
FreezeCrock=TEMPERATURE_TABLE_11(PRESSURE_3,1)
MeltCrock=TEMPERATURE_TABLE_11(PRESSURE_3,20)
FSLOPECROCKER11=1./(MeltCrock11-FreezeCrock11)

  IF (newA(I,J,K)<=FreezeCrock) Then
     MeltFracCrockN3(I,J,K)=0.0
   ElSE IF (newA(I,J,K)>FreezeCrock .and. newA(I,J,K)<MeltCrock) Then
!DUFEK CHECKPOINT

      FSLOPECROCKER=FSLOPECROCKER11 !(-2.9e-5)*newA(I,J,K)+3.92e-2
!(-26.66217e-10*(newA(I,J)**2))+(9.77664e-6*(newA(I,J)))-3.40261e-3
 !     MeltFracCrockN3(I,J)=(-1.455e-5)*(newA(I,J)**2)+(3.922e-2*newA(I,J))-2.535e1

!A=-1.455420E-05
!B=3.922030E-02
!C=-2.534870E+01
!INVFUNC_T=(-1.*B+sqrt(B**2-4.*A*(C-MeltFracCrockN2(I,J))))/(2.*A)

!MeltFracCrockN3(I,J)=MeltFracCrockN2(I,J)+relax*FSLOPECROCKER*(newA(I,J)-INVFUNC_T)

MeltFracCrockN3(I,J,K)=MeltFracCrockN2(I,J,K)+relax*FSLOPECROCKER*(newA(I,J,K)-(MeltFracCrockN2(I,J,K)&
  *(MeltCrock-FreezeCrock)+FreezeCrock))

   IF (MeltFracCrockN3(I,J,K)>1.0) Then
    MeltFracCrockN3(I,J,K)=1.0
   END IF
   IF (MeltFracCrockN3(I,J,K)<0.0) Then
       MeltFracCrockN3(I,J,K)=0.0
   END IF
    ELSE IF (newA(I,J,K)>=MeltCrock)Then
     MeltFracCrockN3(I,J,K)=1.0
   END IF
END IF



   IF (MaterialSwitch(I,J,K)==2 .OR. MaterialSwitch(I,J,K)==MANTLE_MAT) Then
    IF (newA(I,J,K)<=FreezeDike) Then
     MeltFracDikeN3(I,J,K)=0.0
   ElSE IF (newA(I,J,K)>=FreezeDike .and. newA(I,J,K)<MeltDike) Then
!DUFEK CHECKPOINT

    ISEGD=1   !segment of the sill melting curve containing newA (table curve, 2026-12-15)
    DO WHILE (ISEGD<NSEGD)
     IF (newA(I,J,K)<DikeInterv(ISEGD+1)) EXIT
     ISEGD=ISEGD+1
    END DO
    FSLOPEDIKER=fslopedike(ISEGD)
        MeltFracDikeN3(I,J,K)=MeltFracDikeN2(I,J,K)+relax*FSLOPEDIKER*(newA(I,J,K)-((1./FSLOPEDIKER)*(MeltFracDikeN2(I,J,K)-DikeMF(ISEGD))+DikeInterv(ISEGD)))

!((MeltFracDikeN2(I,J)&
           !  +.379)/6.536e-4))




!MeltFracDikeN3(I,J)=MeltFracDikeN2(I,J)+relax*FSLOPEDIKER*(newA(I,J)-(MeltFracDikeN2(I,J)*(MeltDike-FreezeDike)+FreezeDike))
   !MeltFracCrockN3(I,J)=MeltFracDikeN2(I,J)+relax*((newA(I,J)-FreezeDike)/(MeltDike-FreezeDike)-MeltFracDikeN2(I,J))
 IF (MeltFracDikeN3(I,J,K)>1.0) THEN
     MeltFracDikeN3(I,J,K)=1.0
  END IF
   IF (MeltFracDikeN3(I,J,K)<0.0) THEN
    MeltFracDikeN3(I,J,K)=0.0
   END IF
ELSE IF (newA(I,J,K)>=MeltDike)Then
    MeltFracDikeN3(I,J,K)=1.0
   END IF

  END IF
 END DO
!K Loop

MeltDifference=0.0

DO K=2,BASE_Z-1
  If(MaterialSwitch(I,J,K)/=2 .AND. MaterialSwitch(I,J,K)/=MANTLE_MAT ) THEN
   MeltDifference=MeltDifference+abs(MeltFracCrockN3(I,J,K)-MeltFracCrockN2(I,J,K))
  ELSE IF (MaterialSwitch(I,J,K)==2 .OR. MaterialSwitch(I,J,K)==MANTLE_MAT) THEN
   MeltDifference=MeltDifference+abs(MeltFracDikeN3(I,J,K)-MeltFracDikeN2(I,J,K))
  END IF
 END DO


DO K=2,BASE_Z-1
  MeltFracDikeN2(I,J,K)=relax1*MeltFracDikeN3(I,J,K)+(1.0-relax1)*MeltFracDikeN2(I,J,K)
  MeltFracCrockN2(I,J,K)=relax1*MeltFracCrockN3(I,J,K)+(1.0-relax1)*MeltFracCrockN2(I,J,K)
 END DO

END DO

!END MELT DIFFERENCE MeltDifference


!write(12123,*) 1,ZZ,MeltDifference


IF (ConvergeCheck>1.0) THEN
!$OMP CRITICAL (conv501)
write(501,*) ConvergeCheck
!$OMP END CRITICAL (conv501)
END IF



END DO
!the I loop

END DO
!$OMP END PARALLEL DO
!the J loop

END IF
END SUBROUTINE heat_solve_z
