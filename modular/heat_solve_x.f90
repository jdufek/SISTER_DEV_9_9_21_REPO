!----------------------------------------------------------------------------!
! heat_solve_x: Conduction sweep along x (lines in J, K) with melt-fraction update
! Moved verbatim from Sisters_BIN_2.f90 lines 3629-4327 (commit 3a8d90d).
!----------------------------------------------------------------------------!
SUBROUTINE heat_solve_x
! The line-solve work arrays P_X, Q_X, d_X are local here (2026-12-13) rather than the
! module copies, so each OpenMP thread has its own plain array (private allocatable module
! arrays aborted at random under gfortran/macOS)
USE run, P_X_module=>P_X, Q_X_module=>Q_X, d_X_module=>d_X
IMPLICIT NONE
DOUBLE PRECISION,DIMENSION(BASE_X)::P_X,Q_X,d_X
! OpenMP (added 2026-12-13): the lines are independent (each solve reads and writes only
! its own line of cells), so they are shared among threads; per-line work arrays and
! scalars are private copies. Same results as the serial loop, bit for bit.
!$OMP PARALLEL DO COLLAPSE(2) SCHEDULE(DYNAMIC) DEFAULT(SHARED) PRIVATE(I,J,K,P_X,Q_X,d_X) &
!$OMP& FIRSTPRIVATE(ConvergeCheck,ErrorCount,FSLOPECROCKER,FSLOPECROCKER11,FSLOPEDIKER,FreezeCrock,FreezeDike,&
!$OMP&  MeltCrock,MeltDifference,MeltDike,PRESSURE_1,PRESSURE_2,PRESSURE_3,Residual1)
DO J=1,BASE_Y
!--------------------------Jloop

DO K=2,BASE_Z-1
!--------------------------Kloop

  
  IF (J>INT((HEIGHT-BASE_CRUST)/deltaY)) Then  
  MeltDike=MeltDikeC
  FreezeDike=FreezeDikeC
  ELSE
  MeltDike=1500.0
  FreezeDike=1300.0
  END IF      


MeltDifference=100.0
ErrorCount=1
Residual1=.001
ConvergeCheck=0.0

DO WHILE (MeltDifference>Residual1*(10.0**ConvergeCheck))
ErrorCount=ErrorCount+1

IF (ErrorCount>100) THEN
ConvergeCheck=ConvergeCheck+1.0
END IF


DO I=1,BASE_X



  IF (MaterialSwitch(I,J,K)==1) Then
     MeltCrock=MeltCrock1
     FreezeCrock=FreezeCrock1

    IF (newA(I,J,K)<=FreezeCrock) Then
      Sp(I,J,K)=0.0
      Su(I,J,K)=0.0
    ELSE IF (newA(I,J,K)>FreezeCrock .and. newA(I,J,K)<MeltCrock) Then
!DUFEK CHECKPOINT
!Derivative
        FSLOPECROCKER=FSLOPECROCKER1 !(-3.7035e-8)*(newA(I,J,K)**2)+(7.4216e-5)*(newA(I,J,K))-.0343
        Sp(I,J,K)=-1*(LatentCrock*density(I,J,K)*FSLOPECROCKER*deltaX*deltaY*deltaZ)/(deltaTime)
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
    ELSE IF (newA(I,J,K)>FreezeCrock .and. newA(I,J,K)<MeltCrock) Then
!DUFEK CHECKPOINT
!Derivative
        FSLOPECROCKER=FSLOPECROCKER3 !(-2.9e-5)*newA(I,J,K)+3.92e-2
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
    ELSE IF (newA(I,J,K)>FreezeCrock .and. newA(I,J,K)<MeltCrock) Then
!DUFEK CHECKPOINT
!Derivative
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
    ELSE IF (newA(I,J,K)>FreezeCrock .and. newA(I,J,K)<MeltCrock) Then
!DUFEK CHECKPOINT
!Derivative
        FSLOPECROCKER=FSLOPECROCKER5 !(-2.9e-5)*newA(I,J,K)+3.92e-2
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
    ELSE IF (newA(I,J,K)>FreezeCrock .and. newA(I,J,K)<MeltCrock) Then
!DUFEK CHECKPOINT
!Derivative
        FSLOPECROCKER=FSLOPECROCKER6 !(-2.9e-5)*newA(I,J,K)+3.92e-2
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

         
!   MeltCrock=MeltCrock11
!  FreezeCrock=FreezeCrock11

  IF (newA(I,J,K)<=FreezeCrock) Then
    Sp(I,J,K)=0.0
    Su(I,J,K)=0.0
    ELSE IF (newA(I,J,K)>FreezeCrock .and. newA(I,J,K)<MeltCrock) Then
!DUFEK CHECKPOINT
!Derivative
        FSLOPECROCKER=FSLOPECROCKER11 !(-2.9e-5)*newA(I,J,K)+3.92e-2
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
!DUFEK CHECKPOINT - Piecewise derivative

      IF (newA(I,J,K)>=DikeInterv(1) .and. newA(I,J,K)<DikeInterv(2)) THEN
        FSLOPEDIKER=fslopedike(1)
        Sp(I,J,K)=-1*(LatentDike*density(I,J,K)*FSLOPEDIKER*deltaX*deltaY*deltaZ)/(deltaTime)

        Su(I,J,K)=(LatentDike*density(I,J,K)*deltaX*deltaY*deltaZ)/(deltaTime)
        Su(I,J,K)=Su(I,J,K)*((MeltFracDikeN1(I,J,K)-MeltFracDikeN2(I,J,K))+FSLOPEDIKER&
           *((1./FSLOPEDIKER)*(MeltFracDikeN2(I,J,K)-DikeMF(1))+DikeInterv(1))) 
!(MeltFracDikeN2(I,J)+.379)/6.536e-4)
!Su of the form deltaH*dF/dT*F-1*V where F-1 is the inverse mf reltionship (equation for T after Voller and Swaminathan)      
      ELSE IF (newA(I,J,K)>=DikeInterv(2) .and. newA(I,J,K)<DikeInterv(3)) THEN
        FSLOPEDIKER=fslopedike(2)
        Sp(I,J,K)=-1*(LatentDike*density(I,J,K)*FSLOPEDIKER*deltaX*deltaY*deltaZ)/(deltaTime)

        Su(I,J,K)=(LatentDike*density(I,J,K)*deltaX*deltaY*deltaZ)/(deltaTime)
        Su(I,J,K)=Su(I,J,K)*((MeltFracDikeN1(I,J,K)-MeltFracDikeN2(I,J,K))+FSLOPEDIKER&
               *((1./FSLOPEDIKER)*(MeltFracDikeN2(I,J,K)-DikeMF(2))+DikeInterv(2)))           
!*(MeltFracDikeN2(I,J)+1.778)/2.0e-3)

       ELSE IF (newA(I,J,K)>=DikeInterv(3) .and. newA(I,J,K)<DikeInterv(4)) THEN
        FSLOPEDIKER=fslopedike(3)
        Sp(I,J,K)=-1*(LatentDike*density(I,J,K)*FSLOPEDIKER*deltaX*deltaY*deltaZ)/(deltaTime)

        Su(I,J,K)=(LatentDike*density(I,J,K)*deltaX*deltaY*deltaZ)/(deltaTime)
        Su(I,J,K)=Su(I,J,K)*((MeltFracDikeN1(I,J,K)-MeltFracDikeN2(I,J,K))+FSLOPEDIKER&
               *((1./FSLOPEDIKER)*(MeltFracDikeN2(I,J,K)-DikeMF(3))+DikeInterv(3)))         
!  *(MeltFracDikeN2(I,J)+3.9655)/3.879e-3)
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

DO I=2,BASE_X-1
! x/y fix (2026-12-13): the x sweep uses the x-face coefficients alphaX/betaX (k*dy*dz/dx);
! it used alpha/beta (k*dx*dz/dy, the y ones), the same only when dx = dy
 d_X(I)=ap0(I,J,K)+alphaX(I,J,K)+betaX(I,J,K)-Sp(I,J,K)
END DO
d_X(1)=1.
d_X(BASE_X)=1.

!set up C terms--these terms sample laterally west and east

!Set up P and Q terms


P_X(1)=0.0!(1.0/((aP0(1,1))+alpha(1,1)))*alpha(1,1)
Q_X(1)=E(J)!aP0(1,1)*(1.0/((aP0(1,1))+alpha(1,1)))*E(J)!oldA(1,J)

!difference in P1Q1







DO I=2,BASE_X-1
! x/y fix (2026-12-13): the x sweep uses the x-face coefficients alphaX/betaX (k*dy*dz/dx);
! it used alpha/beta (k*dx*dz/dy, the y ones), the same only when dx = dy
P_X(I)=alphaX(I,J,K)/(d_X(I)-betaX(I,J,K)*P_X(I-1))
Q_X(I)=((betaX(I,J,K)*(Q_X(I-1))+Su(I,J,K)+ap0(I,J,K)*oldA(I,J,K))/(d_X(I)-betaX(I,J,K)*P_X(I-1)))
END DO

!write(9812,*) ZZ,'Iloop'
!write(9812,*) alpha(50,50,50),beta(50,50,50)
!write(9812,*)ap0(50,50,50),d_X(50),P_X(50)
!write(9812,*)Q_X(50)



!Difference in base terms

newA(BASE_X,J,K)=W(J)!(alpha(1,1)*Q_X(BASE_X-1)+oldA(BASE_X,J)*ap0(BASE_X,J))/(ap0(BASE_X,J)+alpha(1,1)-alpha(1,1)*P_X(BASE_X-1))


DO I=BASE_X-1,1,-1
newA(I,J,K)=(P_X(I)*newA(I+1,J,K))+Q_X(I)
END DO



!
!---------------------Calculate MeltFraction-----------------
!

DO I=2,BASE_X-1



 IF (MaterialSwitch(I,J,K)==1) Then
  MeltCrock=MeltCrock1
  FreezeCrock=FreezeCrock1
  
  IF (newA(I,J,K)<=FreezeCrock) Then
   MeltFracCrockN3(I,J,K)=0.0
  ElSE IF (newA(I,J,K)>FreezeCrock .and. newA(I,J,K)<MeltCrock) Then
!DUFEK CHECKPOINT
!Derivative
      FSLOPECROCKER=FSLOPECROCKER1 !(-3.7035e-8)*(newA(I,J,K)**2)+(7.4216e-5)*(newA(I,J,K))-.0343
!      MeltFracCrockN3(I,J)=((-1.2345e-8)*newA(I,J)**3)+((3.7108e-5)*newA(I,J)**2)+((-.0343)*newA(I,J))+10.0096


!A=-1.038050E-06
!B=4.633660E-03
!C=-3.112640E+00
!INVFUNC_T=(-1.*B+sqrt(B**2-4.*A*(C-MeltFracCrockN2(I,J))))/(2.*A)

!MeltFracCrockN3(I,J)=MeltFracCrockN2(I,J)+relax*FSLOPECROCKER*(newA(I,J)-INVFUNC_T)
!MeltFracCrockN3(I,J)=MeltFracCrockN2(I,J)+relax*(newA(I,J)-INVFUNC_T)
!write(12333,*)ZZ
!write(12333,*)I,J
!!write(12333,*)INVFUNC_T,MeltFracCrockN2(I,J)
!write(12333,*)newA(I,J),FSLOPECROCKER
!write(12333,*)MeltFracCrockN3(I,J)

MeltFracCrockN3(I,J,K)=MeltFracCrockN2(I,J,K)+relax*FSLOPECROCKER*(newA(I,J,K)-(MeltFracCrockN2(I,J,K)&
  *(MeltCrock-FreezeCrock)+FreezeCrock))

!write(12333,*)'AltT:', MeltFracCrockN2(I,J)*(MeltCrock-FreezeCrock)+FreezeCrock
!write(12333,*)'AltM:',MeltFracCrockN2(I,J)+relax*FSLOPECROCKER*(newA(I,J)-(MeltFracCrockN2(I,J)&
!  *(MeltCrock-FreezeCrock)+FreezeCrock))

  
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
!Derivative
      FSLOPECROCKER=FSLOPECROCKER3 !(-2.9e-5)*newA(I,J,K)+3.92e-2 !(-26.66217e-10*(newA(I,J)**2))+(9.77664e-6*(newA(I,J)))-3.40261e-3
     ! MeltFracCrockN3(I,J)=(-1.455e-5)*(newA(I,J)**2)+(3.922e-2*newA(I,J))-2.535e1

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
!Derivative
      FSLOPECROCKER=FSLOPECROCKER4 !(9.1198e-5)*newA(I,J,K)-9.9846e-2
!(-26.66217e-10*(newA(I,J)**2))+(9.77664e-6*(newA(I,J)))-3.40261e-3
    !  MeltFracCrockN3(I,J)=(-1.455e-5)*(newA(I,J)**2)+(3.922e-2*newA(I,J))-2.535e1
MeltFracCrockN3(I,J,K)=MeltFracCrockN2(I,J,K)+relax*FSLOPECROCKER*(newA(I,J,K)-(MeltFracCrockN2(I,J,K)&
  *(MeltCrock-FreezeCrock)+FreezeCrock))

!A=-1.455420E-05
!B=3.922030E-02
!C=-2.534870E+01
!INVFUNC_T=(-1.*B+sqrt(B**2-4.*A*(C-MeltFracCrockN2(I,J))))/(2.*A)

!MeltFracCrockN3(I,J)=MeltFracCrockN2(I,J)+relax*FSLOPECROCKER*(newA(I,J)-INVFUNC_T)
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
!Derivative
      FSLOPECROCKER=FSLOPECROCKER5 !(-2.9e-5)*newA(I,J,K)+3.92e-2
!(-26.66217e-10*(newA(I,J)**2))+(9.77664e-6*(newA(I,J)))-3.40261e-3
  !    MeltFracCrockN3(I,J)=(-1.455e-5)*(newA(I,J)**2)+(3.922e-2*newA(I,J))-2.535e1
MeltFracCrockN3(I,J,K)=MeltFracCrockN2(I,J,K)+relax*FSLOPECROCKER*(newA(I,J,K)-(MeltFracCrockN2(I,J,K)&
  *(MeltCrock-FreezeCrock)+FreezeCrock))

!A=-1.455420E-05
!B=3.922030E-02
!C=-2.534870E+01
!INVFUNC_T=(-1.*B+sqrt(B**2-4.*A*(C-MeltFracCrockN2(I,J))))/(2.*A)

!MeltFracCrockN3(I,J)=MeltFracCrockN2(I,J)+relax*FSLOPECROCKER*(newA(I,J)-INVFUNC_T)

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
!Derivative
      FSLOPECROCKER=FSLOPECROCKER6 !(-2.9e-5)*newA(I,J,K)+3.92e-2
!(-26.66217e-10*(newA(I,J)**2))+(9.77664e-6*(newA(I,J)))-3.40261e-3
      !MeltFracCrockN3(I,J)=(-1.455e-5)*(newA(I,J)**2)+(3.922e-2*newA(I,J))-2.535e1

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
!Derivative
      FSLOPECROCKER=FSLOPECROCKER11 !(-2.9e-5)*newA(I,J,K)+3.92e-2
!(-26.66217e-10*(newA(I,J)**2))+(9.77664e-6*(newA(I,J)))-3.40261e-3
      !MeltFracCrockN3(I,J)=(-1.455e-5)*(newA(I,J)**2)+(3.922e-2*newA(I,J))-2.535e1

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
      IF (newA(I,J,K)>=DikeInterv(1) .and. newA(I,J,K)<DikeInterv(2)) THEN
        FSLOPEDIKER=fslopedike(1)
        MeltFracDikeN3(I,J,K)=MeltFracDikeN2(I,J,K)+relax*FSLOPEDIKER*(newA(I,J,K)-((1./FSLOPEDIKER)*(MeltFracDikeN2(I,J,K)-DikeMF(1))+DikeInterv(1)))

      ELSE IF (newA(I,J,K)>=DikeInterv(2) .and. newA(I,J,K)<DikeInterv(3)) THEN
        FSLOPEDIKER=fslopedike(2)
         MeltFracDikeN3(I,J,K)=MeltFracDikeN2(I,J,K)+relax*FSLOPEDIKER*(newA(I,J,K)-((1./FSLOPEDIKER)*(MeltFracDikeN2(I,J,K)-DikeMF(2))+DikeInterv(2)))


       ELSE IF (newA(I,J,K)>=DikeInterv(3) .and. newA(I,J,K)< DikeInterv(4)) THEN
        FSLOPEDIKER=fslopedike(3)
         MeltFracDikeN3(I,J,K)=MeltFracDikeN2(I,J,K)+relax*FSLOPEDIKER*(newA(I,J,K)-((1./FSLOPEDIKER)*(MeltFracDikeN2(I,J,K)-DikeMF(3))+DikeInterv(3)))
      
       ELSE IF (newA(I,J,K)>=DikeInterv(4) .and. newA(I,J,K)< MeltDike) THEN
        FSLOPEDIKER=fslopedike(4)
         MeltFracDikeN3(I,J,K)=MeltFracDikeN2(I,J,K)+relax*FSLOPEDIKER*(newA(I,J,K)-((1./FSLOPEDIKER)*(MeltFracDikeN2(I,J,K)-DikeMF(4))+DikeInterv(4)))


      END IF

  
    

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

DO I=2,BASE_X-1
 IF (J>1 .and. J<BASE_Y) THEN
  IF (K>1 .and. K<BASE_Y) THEN
  If(MaterialSwitch(I,J,K)/=2) THEN
   MeltDifference=MeltDifference+abs(MeltFracCrockN3(I,J,K)-MeltFracCrockN2(I,J,K))
   !write(12123,*)'MaterialSwitch'
   !write(12123,*)MaterialSwitch(I,J)
   !write(12123,*) 'MeltDifference',MeltDifference
   !write(12123,*) 'N2',MeltFracCrockN3(I,J)
   !write(12123,*) 'N3',MeltFracCrockN2(I,J)
  ELSE IF (MaterialSwitch(I,J,K)==2) THEN
   MeltDifference=MeltDifference+abs(MeltFracDikeN3(I,J,K)-MeltFracDikeN2(I,J,K))
  ! write(12123,*)'MaterialSwitch','Dike'
  ! write(12123,*)MaterialSwitch(I,J)
  ! write(12123,*) 'MeltDifference',MeltDifference
  ! write(12123,*) 'N2',MeltFracDikeN3(I,J)
  ! write(12123,*) 'N3',MeltFracDikeN2(I,J)
  END IF
 END IF 
END IF
!IF (MeltFracCrockN3(I,J)>0.0 .OR. MeltFracDikeN3(I,J)>0.0) THEN
!write(12123,*)'Check'
!write(12123,*) ZZ,I,J
!write(12123,*)'Diff',MeltDifference
!write(12123,*) 'CN2',MeltFracCrockN3(I,J)
!write(12123,*) 'CN3',MeltFracCrockN2(I,J)
!write(12123,*) 'DN2',MeltFracDikeN3(I,J)
!write(12123,*) 'DN3',MeltFracDikeN2(I,J)
!END IF

END DO





!write(12123,*)2,ZZ,MeltDifference
!CHECKPOINT
DO I=2,BASE_X-1
  MeltFracDikeN2(I,J,K)=relax1*MeltFracDikeN3(I,J,K)+(1.0-relax1)*( MeltFracDikeN2(I,J,K))
  MeltFracCrockN2(I,J,K)=relax1*MeltFracCrockN3(I,J,K)+(1.0-relax1)*(MeltFracDikeN2(I,J,K))
END DO

END DO

!END MELT DIFFERENCE MeltDifference


!CHECKPOINT
!DO I=2,BASE_X-1
!  MeltFracDikeN2(I,J)=relax1*MeltFracDikeN3(I,J)+(1.0-relax1)*(MeltFracDikeN2(I,J))
!  MeltFracCrockN2(I,J)=relax1*MeltFracCrockN3(I,J)+(1.0-relax1)*(MeltFracDikeN2(I,J))
!END DO




IF (ConvergeCheck>1.0) THEN
!$OMP CRITICAL (convergence_log)
write(501,*) ConvergeCheck
!$OMP END CRITICAL (convergence_log)
END IF



END DO
!the K loop

END DO
!$OMP END PARALLEL DO
!the J loop

DO I=1,BASE_X
 DO J=1,BASE_Y
  DO K=1,BASE_Z
  IF (MeltFracDikeN2(I,J,K)<0.0) THEN
   MeltFracDikeN2(I,J,K)=0.0
  ELSE IF (MeltFracDikeN2(I,J,K)>1.0) THEN
   MeltFracDikeN2(I,J,K)=1.0
  END IF


IF (J<BASE_Y-INT(BASE_CRUST/deltaY)) THEN
  MeltFracDikeN2(I,J,K)=0.0
END IF



  END DO
 END DO
END DO














DO K=1,BASE_Z
DO M=1,BASE_Y
DO I=1,BASE_X

Temp(I,M,K)=newA(I,M,K)
!oldA(I,M)=newA(I,M)
END DO
END DO
END DO





!---------------------------
! Latent-heat fix (2026-12-14, branch conduction-validation): the next sweep's latent
! term must start from the melt fraction this sweep reached, not the one at the start of
! the time step; otherwise melt formed in this sweep takes its latent heat again in the
! next. update_properties does the same at the end of the step.
MeltFracCrockN1(2:BASE_X-1,2:BASE_Y-1,2:BASE_Z-1)=MeltFracCrockN2(2:BASE_X-1,2:BASE_Y-1,2:BASE_Z-1)
MeltFracDikeN1(2:BASE_X-1,2:BASE_Y-1,2:BASE_Z-1)=MeltFracDikeN2(2:BASE_X-1,2:BASE_Y-1,2:BASE_Z-1)

END SUBROUTINE heat_solve_x
