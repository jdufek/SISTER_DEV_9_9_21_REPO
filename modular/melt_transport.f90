!----------------------------------------------------------------------------!
! melt_transport: Transport of melt from the lower to the upper crust
! Moved verbatim from Sisters_BIN_2.f90 lines 2794-3109 (commit 3a8d90d).
!----------------------------------------------------------------------------!
SUBROUTINE melt_transport
USE run
USE utilities
IMPLICIT NONE
!----------------------------------
!This region of code will describe the transport of melt from the lower crust to
!upper crust (no net crustal thickening is implied
!for now use a simple rule to determine if sufficient melt is available
!

!Determine whether to tranport melt

EXTRACT_LIMIT=1e9 !Currently set for 1 km^3

DZ=(WIDTHZ/REAL(BASE_Z))
DY=(HEIGHT/REAL(BASE_Y))
DX=(WIDTH/REAL(BASE_X))
TOTAL_MELT_LC=0.0

IF (mod(ZZ,INT(EXTRACT_FREQUENCY))==0) THEN
write(777777,*) ZZ

DO I=(BASE_X/2)-InjectZone/2,(BASE_X/2)+InjectZone/2
 DO J=BASE_Y-INT(BASE_CRUST/DY),BASE_Y-INT(BASE_CRUST/DY)+INT(10000/DY)   !100
  DO K=(BASE_Z/2)-InjectZoneZ/2,(BASE_Z/2)+InjectZoneZ/2

IF (MeltFracDikeN1(I,J,K)>0.4 .or. MeltFracCrockN1(I,J,K)>0.4) THEN
   TOTAL_MELT_LC=TOTAL_MELT_LC+MeltFracDikeN1(I,J,K)*DX*DY*DZ
   TOTAL_MELT_LC=TOTAL_MELT_LC+MeltFracCrockN1(I,J,K)*DX*DY*DZ

!Reset at extraction condition
IF (MaterialSwitch(I,J,K)==2 .and. TOTAL_MELT_LC>EXTRACT_LIMIT) THEN
  newA(I,J,K)=1131.0
  oldA(I,J,K)=1131.0
  Temp(I,J,K)=1131.0
  MeltFracDikeN1(I,J,K)=0.4
  MeltFracDikeN2(I,J,K)=0.4

END IF



END IF !MeltFrac

   END DO !K
  END DO !J
END DO !I

!Reset
DO I=(BASE_X/2)-InjectZone/2,(BASE_X/2)+InjectZone/2
 DO J=BASE_Y-INT(BASE_CRUST/DY),BASE_Y-INT(BASE_CRUST/DY)+INT(10000/DY)   !100
  DO K=(BASE_Z/2)-InjectZoneZ/2,(BASE_Z/2)+InjectZoneZ/2

IF (MeltFracDikeN1(I,J,K)>0.4 .or. MeltFracCrockN1(I,J,K)>0.4) THEN
!Reset at extraction condition
IF (MaterialSwitch(I,J,K)==2 .and. TOTAL_MELT_LC>EXTRACT_LIMIT) THEN
  newA(I,J,K)=1131.0
  oldA(I,J,K)=1131.0
  Temp(I,J,K)=1131.0
  MeltFracDikeN1(I,J,K)=0.4
  MeltFracDikeN2(I,J,K)=0.4

END IF



END IF

   END DO !K
  END DO !J
END DO !I




END IF  !FREQ


IF (TOTAL_MELT_LC<EXTRACT_LIMIT) TOTAL_MELT_LC=0.0

IF (TOTAL_MELT_LC>EXTRACT_LIMIT) THEN
write(899970,200) ZZ

!Check to see if extract volume is large enough
write(899971,300) TOTAL_MELT_LC
END IF




WIDTH_LC=sqrt(TOTAL_MELT_LC/SILL_THICKNESS)
!write(7681,*) ZZ,TOTAL_MELT_LC,WIDTH_LC



IF (WIDTH_LC>DX) THEN


IF (WIDTH_LC>SILL_LENGTH) THEN
 WIDTH_LC=SILL_LENGTH
END IF


SILL_P2=int(WIDTH_LC/DX)

IF (SILL_P2<1) SILL_P2=1
!IF (MeltFracDikeN1(BASE_X/2,BASE_Y-INT(MID_CRUST/DY))>0.05) THEN
INT_TEMP=MeltCrock11 !newA(BASE_X/2,BASE_Y-INT(50000.0)/INT(HEIGHT/BASE_Y),BASE_Z/2)




!write(121213,*)INT_TEMP




!Determine temperature of melt



!Place intrusion

random_input=rand1
basestart=int((BASE_X/2))+int((.5-ran2(random_input))*REAL(InjectZone))

random_input=rand1
random_input2=rand7


 baseend=int((BASE_X/2))+(int((.5-ran2(random_input))*REAL(InjectZone))*FOCUS_FACTOR)-5.0+int(10.0*ran2(random_input2))


IF (basestart==baseend) THEN
basestart=basestart+1
END IF
rand1=rand1-1
rand7=rand7-1
random_input=rand1
basestartZ=int((BASE_Z/2))+int((.5-ran2(random_input))*REAL(InjectZoneZ))

random_input2=rand7
random_input=rand1

baseendZ=int((BASE_Z/2))+(int((.5-ran2(random_input))*REAL(InjectZoneZ))*FOCUS_FACTOR)-5.0+int(10.0*ran2(random_input2))
IF (basestartZ==baseendZ) THEN
basestartZ=basestartZ+1
END IF

random_input=rand2
     randomL=INT((HEIGHT-(10000.0*ran2(random_input)))/DY)


DIKE_LENGTH=randomL-INT((HEIGHT-50000.)/(HEIGHT/BASE_Y))
!write(121212,*)ZZ,randomL,DIKE_LENGTH
!write(121212,*)int((HEIGHT-10000.)/REAL(HEIGHT/BASE_Y))
!write(121212,*)BASE_Y-randomL


!Check to see if intersecting melt pocket

randomM=randomL

DO J=int((HEIGHT-BASE_CRUST)/REAL(HEIGHT/BASE_Y))+200,(BASE_Y-randomL)
 Bterm=1.0-((BASE_Y-1.0)/(basestart-baseend))*basestart
 Mterm=((BASE_Y-1.0)/(basestart-baseend))
 I=int(((REAL(J)-(Bterm))/Mterm))

BtermZ=1.0-((BASE_Z-1.0)/(basestartZ-baseendZ))*basestartZ
 MtermZ=((BASE_Z-1.0)/(basestartZ-baseendZ))
 K=int(((REAL(J)-(BtermZ))/MtermZ))



IF (MeltFracCrockN1(I,J,K)>CRITICAL_MELT) THEN
 randomM=BASE_Y-J
 !write(8211,*) 2,randomM,randomL
 !write(8211,*) MeltFracCrockN1(I,J,K)
 EXIT
END IF


IF (MeltFracDikeN1(I,J,K)>CRITICAL_MELT) THEN
 randomM=BASE_Y-J
 !write(8211,*)3,randomM,randomL
 !write(8211,*) MeltFracDikeN1(I,J,K)
 EXIT
END IF


END DO !J

IF ((BASE_Y-randomM)<(BASE_Y-randomL)) THEN
  randomL=randomM
 ! write(8211,*) 4
END IF


!!!!!!!!!!



DO J=int((HEIGHT-BASE_CRUST)/REAL(HEIGHT/BASE_Y))+1,(BASE_Y-randomL)
 Bterm=1.0-((BASE_Y-1.0)/(basestart-baseend))*basestart
 Mterm=((BASE_Y-1.0)/(basestart-baseend))
 I=int(((REAL(J)-(Bterm))/Mterm))

 BtermZ=1.0-((BASE_Z-1.0)/(basestartZ-baseendZ))*basestartZ
 MtermZ=((BASE_Z-1.0)/(basestartZ-baseendZ))
 K=int(((REAL(J)-(BtermZ))/MtermZ))



!!DO KK=0,((PDIKE/2)-1)
!!DO II=0,((PDIKE/2)-1)
!!   MaterialSwitch(I-II,J,K-KK)=11
!!   MaterialSwitch_B(I-II,J,K-KK)=11
!!   oldA(I-II,J,K-KK)=Int_Temp
!!   newA(I-II,J,K-KK)=Int_Temp
!!   Temp(I-II,J,K-KK)=Int_Temp
!!   MeltFracCrockN1(I-II,J,K-KK)=1.0
!!S_VOLUME=S_VOLUME+deltaX*deltaY*deltaZ
!!write(1122,*) I, I-II,K-KK
!!END DO
!!END DO


!!DO KK=1,PDIKE/2
!!DO II=1,PDIKE/2
!!   MaterialSwitch(I+II,J,K+KK)=11
!!   MaterialSwitch_B(I+II,J,K+KK)=11
!!   oldA(I+II,J,K+KK)=Int_Temp
!!   newA(I+II,J,K+KK)=Int_Temp
!!   Temp(I+II,J,K+KK)=Int_Temp
!!   MeltFracDikeN1(I+II,J,K+KK)=1.0
!!S_VOLUME=S_VOLUME+deltaX*deltaY*deltaZ
!!write(1122,*) I, I+II,K+KK
!!END DO
!!END DO

END DO





J=BASE_Y-randomL

!DO J=50000,BASE_Y-5 !int((HEIGHT-50000.)/REAL(HEIGHT/BASE_Y)),BASE_Y-randomL !DUFEK4_19
 Bterm=1.0-((BASE_Y-1.0)/(basestart-baseend))*basestart
 Mterm=((BASE_Y-1.0)/(basestart-baseend))

 I=int(((REAL(J)-(Bterm))/Mterm))

BtermZ=1.0-((BASE_Z-1.0)/(basestartZ-baseendZ))*basestartZ
MtermZ=((BASE_Z-1.0)/(basestartZ-baseendZ))

 K=BASE_Z/2 !int(((REAL(J)-(BtermZ))/MtermZ))



rand4=rand4-1
random_input=rand4
randomX=int(ran2(random_input)*REAL(SILL_P2))

DO WHILE(randomX<PDIKE)
rand4=rand4-1
random_input=rand4
randomX=int(ran2(random_input)*REAL(SILL_P2))
END DO

rand4=rand4-1
random_input=rand4
randomZ=int(ran2(random_input)*REAL(SILL_P2))

DO WHILE(randomZ<PDIKE)
rand4=rand4-1
random_input=rand4
randomZ=int(ran2(random_input)*REAL(SILL_P2))
END DO
TOTAL_MELT_LC=0.0

DO KK=K-randomZ+1,K+randomZ
DO II=I-randomX+1,I+randomX
IF (II>1) THEN
IF (KK>1) THEN
DO JJ=1,SILL_WIDTH
! IF (J>JJ) THEN
   MaterialSwitch(II,J-SILL_WIDTH+JJ,KK)=11
   MaterialSwitch_B(II,J-SILL_WIDTH+JJ,KK)=11
   oldA(II,J-SILL_WIDTH+JJ,KK)=INT_Temp !DikeTemp
   newA(II,J-SILL_WIDTH+JJ,KK)=INT_Temp !DikeTemp
   Temp(II,J-SILL_WIDTH+JJ,KK)=INT_Temp !DikeTemp
   MeltFracCrockN1(II,J-SILL_WIDTH+JJ,KK)=1.0
S_VOLUME=S_VOLUME+deltaX*deltaY*deltaZ

   TOTAL_MELT_LC=TOTAL_MELT_LC+MeltFracCrockN1(I,J,K)*DX*DY*DZ

!END IF

END DO !SILL_WIDTH
END IF !KK
END IF !II

 END DO !II
END DO !KK

!write(99997122,300) TOTAL_MELT_LC

END IF !WIDTH_LC

!END IF
!END DO




!-------- END Lower to Upper Melt Transport



! formats used in this routine
200 FORMAT(I8)
300 FORMAT(1F40.15)
END SUBROUTINE melt_transport
