!----------------------------------------------------------------------------!
! heat_solve_x: Conduction sweep along x (lines in J, K) with melt-fraction update
! Moved verbatim from Sisters_BIN_2.f90 lines 3629-4327 (commit 3a8d90d).
!----------------------------------------------------------------------------!
SUBROUTINE heat_solve_x
USE run
USE melt_curve, ONLY: mc_has,mc_source,mc_update   ! table melting curves (2026-12-19)
IMPLICIT NONE
DOUBLE PRECISION::HS_PK,HS_COEF   ! cell pressure (kbar), density*volume/dt (2026-12-19)
!(2026-12-15) OpenMP: the lines of this sweep are independent (each reads only its own cells,
!the coefficients and oldA), so they are shared among threads; results do not depend on the
!number of threads. Scalars and the 1-D work arrays set per line are private.
!$OMP PARALLEL DO COLLAPSE(2) SCHEDULE(DYNAMIC) DEFAULT(SHARED) &
!$OMP PRIVATE(HS_PK,HS_COEF,I,J,K,ConvergeCheck,ErrorCount,FSLOPECROCKER,FSLOPECROCKER11,FSLOPEDIKER,FreezeCrock,FreezeDike,ISEGD,MeltCrock,MeltDifference,MeltDike,PRESSURE_1,PRESSURE_2,PRESSURE_3,Residual1,P_X,Q_X,d_X)
DO J=1,BASE_Y
!--------------------------Jloop

DO K=2,BASE_Z-1
!--------------------------Kloop

  
  IF (J>INT((ZSURF-BASE_CRUST)/deltaY)) Then  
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
!(2026-12-18) crust or mantle by the Moho row of this column (topography); the test above is per row
IF (MaterialSwitch(I,J,K)/=MANTLE_MAT) THEN   ! not mantle (the mantle is its own material; 2026-12-18)
 MeltDike=MeltDikeC
 FreezeDike=FreezeDikeC
ELSE
 MeltDike=1500.0
 FreezeDike=1300.0
END IF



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
PRESSURE_1=LITHO_P(I,J,K)   ! lithostatic pressure of the cell, pressure.f90 (2026-12-18)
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



 IF (MaterialSwitch(I,J,K)==2 .OR. MaterialSwitch(I,J,K)==MANTLE_MAT) Then
   IF (newA(I,J,K)<=FreezeDike) Then
   Sp(I,J,K)=0.0
   Su(I,J,K)=0.0
   ElSE IF (newA(I,J,K)>=FreezeDike .and. newA(I,J,K)<MeltDike) Then
!DUFEK CHECKPOINT - Piecewise derivative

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
!(MeltFracDikeN2(I,J)+.379)/6.536e-4)
!Su of the form deltaH*dF/dT*F-1*V where F-1 is the inverse mf reltionship (equation for T after Voller and Swaminathan)      

ELSE IF (newA(I,J,K)>=MeltDike)Then
    Su(I,J,K)=0.0             
    Sp(I,J,K)=0.0
   END IF
  END IF
END DO
!write(3,*) Sp(50,50)

DO I=2,BASE_X-1
! x/y fix (2026-12-13, ported 2026-12-18 from conduction-validation ccd29b0): the x sweep uses the x-face
! coefficients alphaX/betaX (k*dy*dz/dx); it used alpha/beta (k*dx*dz/dy, the y ones), the same only when dx = dy
 d_X(I)=ap0(I,J,K)+alphaX(I,J,K)+betaX(I,J,K)-Sp(I,J,K)
END DO
d_X(1)=1.
d_X(BASE_X)=1.

!set up C terms--these terms sample laterally west and east

!Set up P and Q terms


P_X(1)=0.0!(1.0/((aP0(1,1))+alpha(1,1)))*alpha(1,1)
Q_X(1)=E(J)!aP0(1,1)*(1.0/((aP0(1,1))+alpha(1,1)))*E(J)!oldA(1,J)
! side options (2026-12-18): 1 starting temperature, 2 zero flux (cell 1 = cell 2)
IF (SIDE_BC==1) Q_X(1)=TB_XLO(J,K)
IF (SIDE_BC==2) THEN
 P_X(1)=1.0
 Q_X(1)=0.0
END IF

!difference in P1Q1







DO I=2,BASE_X-1
! x/y fix (2026-12-13, ported 2026-12-18 from conduction-validation ccd29b0): the x sweep uses the x-face
! coefficients alphaX/betaX (k*dy*dz/dx); it used alpha/beta (k*dx*dz/dy, the y ones), the same only when dx = dy
P_X(I)=alphaX(I,J,K)/(d_X(I)-betaX(I,J,K)*P_X(I-1))
Q_X(I)=((betaX(I,J,K)*(Q_X(I-1))+Su(I,J,K)+ap0(I,J,K)*oldA(I,J,K))/(d_X(I)-betaX(I,J,K)*P_X(I-1)))
IF (MaterialSwitch(I,J,K)==AIR_MAT) THEN   ! air: fixed at AIR_TEMP (2026-12-18)
 P_X(I)=0.0
 Q_X(I)=AIR_TEMP
END IF
END DO

!write(9812,*) ZZ,'Iloop'
!write(9812,*) alpha(50,50,50),beta(50,50,50)
!write(9812,*)ap0(50,50,50),d_X(50),P_X(50)
!write(9812,*)Q_X(50)



!Difference in base terms

newA(BASE_X,J,K)=W(J)!(alpha(1,1)*Q_X(BASE_X-1)+oldA(BASE_X,J)*ap0(BASE_X,J))/(ap0(BASE_X,J)+alpha(1,1)-alpha(1,1)*P_X(BASE_X-1))
! side options (2026-12-18): 1 starting temperature, 2 zero flux (cell BASE_X = cell BASE_X-1)
IF (SIDE_BC==1) newA(BASE_X,J,K)=TB_XHI(J,K)
IF (SIDE_BC==2) newA(BASE_X,J,K)=Q_X(BASE_X-1)/(1.0-P_X(BASE_X-1))


DO I=BASE_X-1,1,-1
newA(I,J,K)=(P_X(I)*newA(I+1,J,K))+Q_X(I)
END DO



!
!---------------------Calculate MeltFraction-----------------
!

DO I=2,BASE_X-1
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
!(2026-12-18) crust or mantle by the Moho row of this column (topography); the test above is per row
IF (MaterialSwitch(I,J,K)/=MANTLE_MAT) THEN   ! not mantle (the mantle is its own material; 2026-12-18)
 MeltDike=MeltDikeC
 FreezeDike=FreezeDikeC
ELSE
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



   IF (MaterialSwitch(I,J,K)==2 .OR. MaterialSwitch(I,J,K)==MANTLE_MAT) Then
    IF (newA(I,J,K)<=FreezeDike) Then
     MeltFracDikeN3(I,J,K)=0.0
   ElSE IF (newA(I,J,K)>=FreezeDike .and. newA(I,J,K)<MeltDike) Then
      ISEGD=1   !segment of the sill melting curve containing newA (table curve, 2026-12-15)
      DO WHILE (ISEGD<NSEGD)
       IF (newA(I,J,K)<DikeInterv(ISEGD+1)) EXIT
       ISEGD=ISEGD+1
      END DO
        FSLOPEDIKER=fslopedike(ISEGD)
        MeltFracDikeN3(I,J,K)=MeltFracDikeN2(I,J,K)+relax*FSLOPEDIKER*(newA(I,J,K)-((1./FSLOPEDIKER)*(MeltFracDikeN2(I,J,K)-DikeMF(ISEGD))+DikeInterv(ISEGD)))


  
    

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
  If(MaterialSwitch(I,J,K)/=2 .AND. MaterialSwitch(I,J,K)/=MANTLE_MAT) THEN
   MeltDifference=MeltDifference+abs(MeltFracCrockN3(I,J,K)-MeltFracCrockN2(I,J,K))
   !write(12123,*)'MaterialSwitch'
   !write(12123,*)MaterialSwitch(I,J)
   !write(12123,*) 'MeltDifference',MeltDifference
   !write(12123,*) 'N2',MeltFracCrockN3(I,J)
   !write(12123,*) 'N3',MeltFracCrockN2(I,J)
  ELSE IF (MaterialSwitch(I,J,K)==2 .OR. MaterialSwitch(I,J,K)==MANTLE_MAT) THEN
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
!$OMP CRITICAL (conv501)
write(501,*) ConvergeCheck
!$OMP END CRITICAL (conv501)
END IF



END DO
!the K loop

END DO
!$OMP END PARALLEL DO
!the J loop

!(2026-12-15) loop order K, J, I (first index fastest) and OpenMP; each cell is independent.
!$OMP PARALLEL DO PRIVATE(I,J,K)
DO K=1,BASE_Z
 DO J=1,BASE_Y
  DO I=1,BASE_X
  IF (MeltFracDikeN2(I,J,K)<0.0) THEN
   MeltFracDikeN2(I,J,K)=0.0
  ELSE IF (MeltFracDikeN2(I,J,K)>1.0) THEN
   MeltFracDikeN2(I,J,K)=1.0
  END IF


IF (MaterialSwitch(I,J,K)==MANTLE_MAT) THEN   ! mantle cell (was J<BASE_Y-INT(BASE_CRUST/deltaY), from the grid top; 2026-12-18)
  MeltFracDikeN2(I,J,K)=0.0
END IF



  END DO
 END DO
END DO
!$OMP END PARALLEL DO














DO K=1,BASE_Z
DO M=1,BASE_Y
DO I=1,BASE_X

Temp(I,M,K)=newA(I,M,K)
!oldA(I,M)=newA(I,M)
END DO
END DO
END DO





!---------------------------
! Latent-heat fix (2026-12-14, branch latent-heat-fix): the next sweep's latent term must
! start from the melt fraction this sweep reached, not the one at the start of the time
! step; otherwise melt formed in this sweep takes its latent heat again in the next.
! update_properties does the same at the end of the step.
MeltFracCrockN1(2:BASE_X-1,2:BASE_Y-1,2:BASE_Z-1)=MeltFracCrockN2(2:BASE_X-1,2:BASE_Y-1,2:BASE_Z-1)
MeltFracDikeN1(2:BASE_X-1,2:BASE_Y-1,2:BASE_Z-1)=MeltFracDikeN2(2:BASE_X-1,2:BASE_Y-1,2:BASE_Z-1)

END SUBROUTINE heat_solve_x
