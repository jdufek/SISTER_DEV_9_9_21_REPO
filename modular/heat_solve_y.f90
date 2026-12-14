!----------------------------------------------------------------------------!
! heat_solve_y: Conduction sweep along y (lines in I, K) with melt-fraction update
! Moved verbatim from Sisters_BIN_2.f90 lines 4328-4966 (commit 3a8d90d).
!----------------------------------------------------------------------------!
SUBROUTINE heat_solve_y
! The line-solve work arrays P_Y, Q_Y, d_Y are local here (2026-12-13) rather than the
! module copies, so each OpenMP thread has its own plain array (private allocatable module
! arrays aborted at random under gfortran/macOS)
USE run, P_Y_module=>P_Y, Q_Y_module=>Q_Y, d_Y_module=>d_Y
IMPLICIT NONE
DOUBLE PRECISION,DIMENSION(BASE_Y)::P_Y,Q_Y,d_Y
! OpenMP (added 2026-12-13): the lines are independent (each solve reads and writes only
! its own line of cells), so they are shared among threads; per-line work arrays and
! scalars are private copies. Same results as the serial loop, bit for bit.
!$OMP PARALLEL DO COLLAPSE(2) SCHEDULE(DYNAMIC) DEFAULT(SHARED) PRIVATE(I,J,K,P_Y,Q_Y,d_Y) &
!$OMP& FIRSTPRIVATE(ConvergeCheck,ErrorCount,FSLOPECROCKER,FSLOPECROCKER11,FSLOPEDIKER,FreezeCrock,FreezeDike,&
!$OMP&  MeltCrock,MeltDifference,MeltDike,PRESSURE_1,PRESSURE_2,PRESSURE_3,Residual2)
DO I=2,BASE_X-1
!----------I loop


!---------------------------
DO K=2,BASE_Z-1
!----------K loop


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

DO J=1,BASE_Y


!Determine if in Crust or refractory mantle
IF (J>INT((HEIGHT-BASE_CRUST)/deltaY)) THEN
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
    ! Latent-heat fix (2026-12-14, branch conduction-validation): deltaZ was missing here
    ! (as in Sisters_BIN_2.f90); Sp and every other latent term use the full cell volume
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
    FSLOPECROCKER=FSLOPECROCKER3 !(-2.9e-5)*newA(I,J,K)+3.92e-2 ! (-26.66217e-10*(newA(I,J)**2))+(9.77664e-6*(newA(I,J)))-3.40261e-3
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
 !  MeltCrock=MeltCrock11
 !  FreezeCrock=FreezeCrock11

!For 11 phase first, modify MeltCrock, FreezeCrock, FSLOPECROCKER based on pressure conditiong
 !3_6_25:

!Determine nearest pressure
PRESSURE_1=DY*REAL(BASE_Y-J)*9.81*2700.0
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
    FSLOPECROCKER= FSLOPECROCKER11!(-2.9e-5)*newA(I,J,K)+3.92e-2 !
    Sp(I,J,K)=-1*(LatentCrock*density(I,J,K)*FSLOPECROCKER*deltaX*deltaY*deltaZ)/(deltaTime)
    Su(I,J,K)=(LatentCrock*density(I,J,K)*deltaX*deltaY*deltaZ)/(deltaTime)
    Su(I,J,K)=Su(I,J,K)* &
         ((MeltFracCrockN1(I,J,K)-MeltFracCrockN2(I,J,K))+FSLOPECROCKER*(MeltFracCrockN2(I,J,K)*(MeltCrock-FreezeCrock)+FreezeCrock))

   ELSE IF (newA(I,J,K)>=MeltCrock)Then
    Su(I,J,K)=0.0
    Sp(I,J,K)=0.0
   END IF
  END IF




 IF (MaterialSwitch(I,J,K)==2) Then
   IF (newA(I,J,K)<=FreezeDike) Then
   Sp(I,J,K)=0.0
   Su(I,J,K)=0.0
   ElSE IF (newA(I,J,K)>=FreezeDike .and. newA(I,J,K)<MeltDike) Then
      IF (newA(I,J,K)>=DikeInterv(1) .and. newA(I,J,K)<DikeInterv(2)) THEN
        FSLOPEDIKER=fslopedike(1)
        Sp(I,J,K)=-1*(LatentDike*density(I,J,K)*FSLOPEDIKER*deltaX*deltaY*deltaZ)/(deltaTime)

        Su(I,J,K)=(LatentDike*density(I,J,K)*deltaX*deltaY*deltaZ)/(deltaTime)
        Su(I,J,K)=Su(I,J,K)*((MeltFracDikeN1(I,J,K)-MeltFracDikeN2(I,J,K))+FSLOPEDIKER&
*((1./FSLOPEDIKER)*(MeltFracDikeN2(I,J,K)-DikeMF(1))+DikeInterv(1)))         
!  *(MeltFracDikeN2(I,J)+.379)/6.536e-4)

      ELSE IF (newA(I,J,K)>=DikeInterv(2) .and. newA(I,J,K)<DikeInterv(3)) THEN
        FSLOPEDIKER=fslopedike(2)
        Sp(I,J,K)=-1*(LatentDike*density(I,J,K)*FSLOPEDIKER*deltaX*deltaY*deltaZ)/(deltaTime)

        Su(I,J,K)=(LatentDike*density(I,J,K)*deltaX*deltaY*deltaZ)/(deltaTime)
        Su(I,J,K)=Su(I,J,K)*((MeltFracDikeN1(I,J,K)-MeltFracDikeN2(I,J,K))+FSLOPEDIKER&
*((1./FSLOPEDIKER)*(MeltFracDikeN2(I,J,K)-DikeMF(2))+DikeInterv(2)))         
 ! *(MeltFracDikeN2(I,J)+1.778)/2.0e-3)

       ELSE IF (newA(I,J,K)>=DikeInterv(3) .and. newA(I,J,K)<DikeInterv(4)) THEN
        FSLOPEDIKER=fslopedike(3)
        Sp(I,J,K)=-1*(LatentDike*density(I,J,K)*FSLOPEDIKER*deltaX*deltaY*deltaZ)/(deltaTime)

        Su(I,J,K)=(LatentDike*density(I,J,K)*deltaX*deltaY*deltaZ)/(deltaTime)
        Su(I,J,K)=Su(I,J,K)*((MeltFracDikeN1(I,J,K)-MeltFracDikeN2(I,J,K))+FSLOPEDIKER&
*((1./FSLOPEDIKER)*(MeltFracDikeN2(I,J,K)-DikeMF(3))+DikeInterv(3)))
!           *(MeltFracDikeN2(I,J)+3.9655)/3.879e-3)
     
       ELSE IF (newA(I,J,K)>=DikeInterv(4) .and. newA(I,J,K)<MeltDike) THEN
        FSLOPEDIKER=fslopedike(4)
        Sp(I,J,K)=-1*(LatentDike*density(I,J,K)*FSLOPEDIKER*deltaX*deltaY*deltaZ)/(deltaTime)

        Su(I,J,K)=(LatentDike*density(I,J,K)*deltaX*deltaY*deltaZ)/(deltaTime)
        Su(I,J,K)=Su(I,J,K)*((MeltFracDikeN1(I,J,K)-MeltFracDikeN2(I,J,K))+FSLOPEDIKER&
*((1./FSLOPEDIKER)*(MeltFracDikeN2(I,J,K)-DikeMF(4))+DikeInterv(4)))

 END IF

ELSE IF (newA(I,J,K)>=MeltDike)Then
    Su(I,J,K)=0.0             
    Sp(I,J,K)=0.0
   END IF
  END IF
END DO


!write(3,*) Sp(50,50)

DO J=2,BASE_Y-1
! x/y fix (2026-12-13): the y sweep uses the y-face coefficients alpha/beta (k*dx*dz/dy);
! it used alphaX/betaX (k*dy*dz/dx, the x ones), the same only when dx = dy
 d_Y(J)=ap0(I,J,K)+alpha(I,J,K)+beta(I,J,K)-Sp(I,J,K)
END DO
d_Y(1)=1.
d_Y(BASE_Y)=1.

!oldA(I,1)=600.0

!Set up P and Q terms

!P(1)=-1.0
P_Y(1)=0.0
!Q(1)=oldA(I,1)+oldA(I,2)
Q_Y(1)=T_BOT_BC !1000.0 by default (run_mod.f90) !bottom_mark  !MARK1  W(I)


!P(1)=(1.0/((aP0(1,1))+alpha(1,1)))*alpha(1,1)
!Q(1)=ap0(1,1)*(1.0/((aP0(1,1))+alpha(1,1)))*oldA(I,1)


DO J=2,BASE_Y-1
! x/y fix (2026-12-13): the y sweep uses the y-face coefficients alpha/beta (k*dx*dz/dy);
! it used alphaX/betaX (k*dy*dz/dx, the x ones), the same only when dx = dy
P_Y(J)=alpha(I,J,K)/(d_Y(J)-beta(I,J,K)*P_Y(J-1))
Q_Y(J)=((beta(I,J,K)*(Q_Y(J-1))+Su(I,J,K)+ap0(I,J,K)*Temp(I,J,K))/(d_Y(J)-beta(I,J,K)*P_Y(J-1)))
END DO

Q_Y(BASE_Y)=T_TOP_BC !0.0 by default (run_mod.f90) !E(I) !MARK
newA(I,BASE_Y,K)=Q_Y(BASE_Y)


DO J=BASE_Y-1,1,-1
 newA(I,J,K)=(P_Y(J)*newA(I,J+1,K))+Q_Y(J)
END DO



!
!---------------------Calculate MeltFraction-----------------
!

DO J=2,BASE_Y-1



!Determine if in Crust or refractory mantle
IF (J>INT((HEIGHT-BASE_CRUST)/deltaY)) THEN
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
      FSLOPECROCKER=FSLOPECROCKER3 !(-2.9e-5)*newA(I,J,K)+3.92e-2 !(-26.66217e-10*(newA(I,J)**2))+(9.77664e-6*(newA(I,J)))-3.40261e-3
!      MeltFracCrockN3(I,J)=(-1.455e-5)*(newA(I,J)**2)+(3.922e-2*newA(I,J))-2.535e1 !MeltFracCrockN2(I,J)+relax*FSLOPECROCKER*(newA(I,J)-(MeltFracCrockN2(I,J)&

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
!  MeltCrock=MeltCrock11
!  FreezeCrock=FreezeCrock11

!For 11 phase first, modify MeltCrock, FreezeCrock, FSLOPECROCKER based on pressure conditiong
 !3_6_25:

!Determine nearest pressure
PRESSURE_1=DY*REAL(BASE_Y-J)*9.81*2700.0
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

      FSLOPECROCKER= FSLOPECROCKER11!(-2.9e-5)*newA(I,J,K)+3.92e-2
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



   IF (MaterialSwitch(I,J,K)==2) Then
    IF (newA(I,J,K)<=FreezeDike) Then
     MeltFracDikeN3(I,J,K)=0.0
   ElSE IF (newA(I,J,K)>=FreezeDike .and. newA(I,J,K)<MeltDike) Then
!DUFEK CHECKPOINT

    IF (newA(I,J,K)>=DikeInterv(1) .and. newA(I,J,K)<DikeInterv(2)) THEN
        FSLOPEDIKER=fslopedike(1)
        MeltFracDikeN3(I,J,K)=MeltFracDikeN2(I,J,K)+relax*FSLOPEDIKER*(newA(I,J,K)-((1./FSLOPEDIKER)*(MeltFracDikeN2(I,J,K)-DikeMF(1))+DikeInterv(1)))

!((MeltFracDikeN2(I,J)&
           !  +.379)/6.536e-4))


      ELSE IF (newA(I,J,K)>=DikeInterv(2) .and. newA(I,J,K)<DikeInterv(3)) THEN
        FSLOPEDIKER=fslopedike(2)
         MeltFracDikeN3(I,J,K)=MeltFracDikeN2(I,J,K)+relax*FSLOPEDIKER*(newA(I,J,K)-((1./FSLOPEDIKER)*(MeltFracDikeN2(I,J,K)-DikeMF(2))+DikeInterv(2)))

!((MeltFracDikeN2(I,J)&
             !+1.778)/2.0e-3))


       ELSE IF (newA(I,J,K)>=DikeInterv(3) .and. newA(I,J,K)<DikeInterv(4)) THEN
        FSLOPEDIKER=fslopedike(3)
         MeltFracDikeN3(I,J,K)=MeltFracDikeN2(I,J,K)+relax*FSLOPEDIKER*(newA(I,J,K)-((1./FSLOPEDIKER)*(MeltFracDikeN2(I,J,K)-DikeMF(3))+DikeInterv(3)))

!((MeltFracDikeN2(I,J)&
!             +3.9655)/3.879e-3))

       ELSE IF (newA(I,J,K)>=DikeInterv(4) .and. newA(I,J,K)<MeltDike) THEN
        FSLOPEDIKER=fslopedike(4)
         MeltFracDikeN3(I,J,K)=MeltFracDikeN2(I,J,K)+relax*FSLOPEDIKER*(newA(I,J,K)-((1./FSLOPEDIKER)*(MeltFracDikeN2(I,J,K)-DikeMF(4))+DikeInterv(4)))


      END IF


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


MeltDifference=0.0

DO J=2,BASE_Y-1
  If(MaterialSwitch(I,J,K)/=2 ) THEN
   MeltDifference=MeltDifference+abs(MeltFracCrockN3(I,J,K)-MeltFracCrockN2(I,J,K))
  ELSE IF (MaterialSwitch(I,J,K)==2) THEN
   MeltDifference=MeltDifference+abs(MeltFracDikeN3(I,J,K)-MeltFracDikeN2(I,J,K))
  END IF
 END DO


DO J=2,BASE_Y-1
  MeltFracDikeN2(I,J,K)=relax1*MeltFracDikeN3(I,J,K)+(1.0-relax1)*MeltFracDikeN2(I,J,K)
  MeltFracCrockN2(I,J,K)=relax1*MeltFracCrockN3(I,J,K)+(1.0-relax1)* MeltFracCrockN2(I,J,K)
 END DO

END DO

!END MELT DIFFERENCE MeltDifference


!write(12123,*) 1,ZZ,MeltDifference


IF (ConvergeCheck>1.0) THEN
!$OMP CRITICAL (convergence_log)
write(501,*) ConvergeCheck
!$OMP END CRITICAL (convergence_log)
END IF



END DO
!the I loop

END DO
!$OMP END PARALLEL DO
!the K loop
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!NEW ADI FOR Z

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

DO K=1,BASE_Z
DO M=1,BASE_Y
DO I=1,BASE_X

Temp(I,M,K)=newA(I,M,K)
!oldA(I,M)=newA(I,M)
END DO
END DO
END DO

! Latent-heat fix (2026-12-14, branch conduction-validation): the next sweep's latent
! term must start from the melt fraction this sweep reached, not the one at the start of
! the time step; otherwise melt formed in this sweep takes its latent heat again in the
! next. update_properties does the same at the end of the step.
MeltFracCrockN1(2:BASE_X-1,2:BASE_Y-1,2:BASE_Z-1)=MeltFracCrockN2(2:BASE_X-1,2:BASE_Y-1,2:BASE_Z-1)
MeltFracDikeN1(2:BASE_X-1,2:BASE_Y-1,2:BASE_Z-1)=MeltFracDikeN2(2:BASE_X-1,2:BASE_Y-1,2:BASE_Z-1)

END SUBROUTINE heat_solve_y
