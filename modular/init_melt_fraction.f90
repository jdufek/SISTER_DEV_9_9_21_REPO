!----------------------------------------------------------------------------!
! init_melt_fraction: Initial melt fraction from the lookup tables
! Moved verbatim from Sisters_BIN_2.f90 lines 1951-2115 (commit 3a8d90d).
!----------------------------------------------------------------------------!
SUBROUTINE init_melt_fraction
USE run
IMPLICIT NONE
!Initialize melt fraction------------------------------------------------------------------------!
!It is important to accurately reflect the melt fracion diagram here-----------------------------!
!------------------------------------------------------------------------------------------------!



DO I=1,BASE_X
 DO J=1,BASE_Y
  DO K=1,BASE_Z
  IF (MaterialSwitch(I,J,K)==1) Then
   MeltCrock=MeltCrock1
   FreezeCrock=FreezeCrock1
   FSLOPECROCKER=FSLOPECROCKER1
  
  IF (newA(I,J,K)<FreezeCrock) Then
     MeltFracCrockN1(I,J,K)=0.0
    ElSE IF (newA(I,J,K)>FreezeCrock .and. newA(I,J,K)<MeltCrock) Then
!DUFEK CHECKPOINT
     MeltFracCrockN1(I,J,K)=(newA(I,J,K)-FreezeCrock)*FSLOPECROCKER !((-1.2345e-8)*newA(I,J,K)**3)+((3.7108e-5)*newA(I,J,K)**2)+((-.0343)*newA(I,J,K))+10.0096 !JDufek, 2013 
     ELSE IF (newA(I,J,K)>MeltCrock)Then
     MeltFracCrockN1(I,J,K)=1.0
    END IF
  END IF

  IF (MaterialSwitch(I,J,K)==3) Then
  MeltCrock=MeltCrock3
  FreezeCrock=FreezeCrock3
  FSLOPECROCKER=FSLOPECROCKER3
 
   IF (newA(I,J,K)<FreezeCrock) Then
     MeltFracCrockN1(I,J,K)=0.0
    ElSE IF (newA(I,J,K)>FreezeCrock .and. newA(I,J,K)<MeltCrock) Then

!DUFEK CHECKPOINT
       MeltFracCrockN1(I,J,K)=(newA(I,J,K)-FreezeCrock)*FSLOPECROCKER !(-1.455e-5)*(newA(I,J,K)**2)+(3.922e-2*newA(I,J,K))-2.535e1 
     ELSE IF (newA(I,J,K)>MeltCrock)Then
     MeltFracCrockN1(I,J,K)=1.0
    END IF
  END IF
 

 IF (MaterialSwitch(I,J,K)==4) Then
  MeltCrock=MeltCrock4
  FreezeCrock=FreezeCrock4
  FSLOPECROCKER=FSLOPECROCKER4

   IF (newA(I,J,K)<FreezeCrock) Then
     MeltFracCrockN1(I,J,K)=0.0
    ElSE IF (newA(I,J,K)>FreezeCrock .and. newA(I,J,K)<MeltCrock) Then

!DUFEK CHECKPOINT 11_1
       MeltFracCrockN1(I,J,K)=(newA(I,J,K)-FreezeCrock)*FSLOPECROCKER !(4.5599e-5)*(newA(I,J,K)**2)+(-9.98e-2*newA(I,J,K))+5.46e1
     ELSE IF (newA(I,J,K)>MeltCrock)Then
     MeltFracCrockN1(I,J,K)=1.0
    END IF
  END IF

  
 IF (MaterialSwitch(I,J,K)==5) Then
  MeltCrock=MeltCrock5
  FreezeCrock=FreezeCrock5
  FSLOPECROCKER=FSLOPECROCKER5

   IF (newA(I,J,K)<FreezeCrock) Then
     MeltFracCrockN1(I,J,K)=0.0
    ElSE IF (newA(I,J,K)>FreezeCrock .and. newA(I,J,K)<MeltCrock) Then

!DUFEK CHECKPOINT 11_1
       MeltFracCrockN1(I,J,K)=(newA(I,J,K)-FreezeCrock)*FSLOPECROCKER  !(-1.455e-5)*(newA(I,J,K)**2)+(3.922e-2*newA(I,J,K))-2.535e1
     ELSE IF (newA(I,J,K)>MeltCrock)Then
     MeltFracCrockN1(I,J,K)=1.0
    END IF
  END IF

 IF (MaterialSwitch(I,J,K)==6) Then
  MeltCrock=MeltCrock6
  FreezeCrock=FreezeCrock6
  FSLOPECROCKER=FSLOPECROCKER6

   IF (newA(I,J,K)<FreezeCrock) Then
     MeltFracCrockN1(I,J,K)=0.0
    ElSE IF (newA(I,J,K)>FreezeCrock .and. newA(I,J,K)<MeltCrock) Then

!DUFEK CHECKPOINT 11_1
       MeltFracCrockN1(I,J,K)=(newA(I,J,K)-FreezeCrock)*FSLOPECROCKER  !(-1.455e-5)*(newA(I,J,K)**2)+(3.922e-2*newA(I,J,K))-2.535e1
     ELSE IF (newA(I,J,K)>MeltCrock)Then
     MeltFracCrockN1(I,J,K)=1.0
    END IF
  END IF

 IF (MaterialSwitch(I,J,K)==11) Then
!  MeltCrock=MeltCrock11
!  FreezeCrock=FreezeCrock11
!  FSLOPECROCKER=FSLOPECROCKER11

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


   IF (newA(I,J,K)<FreezeCrock) Then
     MeltFracCrockN1(I,J,K)=0.0
    ElSE IF (newA(I,J,K)>FreezeCrock .and. newA(I,J,K)<MeltCrock) Then

!DUFEK CHECKPOINT 11_1
       MeltFracCrockN1(I,J,K)=(newA(I,J,K)-FreezeCrock)*FSLOPECROCKER11!(-1.455e-5)*(newA(I,J,K)**2)+(3.922e-2*newA(I,J,K))-2.535e1
     ELSE IF (newA(I,J,K)>MeltCrock)Then
     MeltFracCrockN1(I,J,K)=1.0
    END IF
  END IF


  IF (MaterialSwitch(I,J,K)==2) Then
      IF (newA(I,J,K)<FreezeDike) Then
         MeltFracDikeN1(I,J,K)=0.0
      ElSE IF (newA(I,J,K)>FreezeDike .and. newA(I,J,K)<MeltDike) Then
!DUFEK CHECKPOINT
             IF (newA(I,J,K)>DikeInterv(1) .and. newA(I,J,K)<=DikeInterv(2)) THEN
              ! MeltFracDikeN1(I,J)=(4.01639e-4*newA(I,J))-.276207
               MeltFracDikeN1(I,J,K)=(0.0028*newA(I,J,K))-1.818
             ELSE IF (newA(I,J,K)>DikeInterv(2) .and. newA(I,J,K)<=DikeInterv(3)) THEN
              !  MeltFracDikeN1(I,J)=(1.05717e-3*newA(I,J))-.87327
             MeltFracDikeN1(I,J,K)=(0.000830681*newA(I,J,K))-.434822666
             ELSE IF (newA(I,J,K)>DikeInterv(3) .and. newA(I,J,K)<=DikeInterv(4)) THEN
              !  MeltFracDikeN1(I,J)=(4.82454e-3*newA(I,J))-4.97382
             MeltFracDikeN1(I,J,K)=(0.0045920635*newA(I,J,K))-4.1204126984
             ELSE IF (newA(I,J,K)>DikeInterv(4) .and. newA(I,J,K)<=MeltDike) THEN
             MeltFracDikeN1(I,J,K)=(0.001138292*newA(I,J,K))-0.3288942
              END IF
       ELSE IF (newA(I,J,K)>MeltDike)Then
          MeltFracDikeN1(I,J,K)=1.0
     END IF
  END IF
 

END DO
END DO
END DO



DO I=1,BASE_X
 DO J=1,BASE_Y
  DO K=1,BASE_Z
    MAXTEMP(I,J,K)=0.0
 END DO 
END DO
END DO

!write(11,300) newA
!write(13,300) MeltFracCrockN1


END SUBROUTINE init_melt_fraction
