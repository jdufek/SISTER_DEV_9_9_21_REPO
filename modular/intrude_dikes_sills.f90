!----------------------------------------------------------------------------!
! intrude_dikes_sills: Random diking routine: place dikes and sills
! Moved verbatim from Sisters_BIN_2.f90 lines 2407-2793 (commit 3a8d90d).
!----------------------------------------------------------------------------!
SUBROUTINE intrude_dikes_sills
USE run
USE utilities
IMPLICIT NONE
INTEGER::Icen,Kcen,Jsill,leanX,leanZ
!----------------Start of random diking routine---------------------------!
!--------------------------------------------------------------------------!


IF (ZZ==1) THEN
 IF (FLAG_MUSH==1) THEN


write(124323,*) 'I',int((START_WIDTH)/(WIDTH/BASE_X)),int((START_WIDTH+INTRUSION_WIDTH)/(WIDTH/BASE_X))
write(124323,*) 'J',int((HEIGHT-START_DEPTH-INTRUSION_DEPTH)/(HEIGHT/BASE_Y)),int((HEIGHT-START_DEPTH)/(HEIGHT/BASE_Y))
write(124323,*) 'K',int((START_WIDTHZ)/(WIDTHZ/BASE_Z)),int((START_WIDTHZ+INTRUSION_WIDTHZ)/(WIDTHZ/BASE_Z))
write(124323,*) 'T:',INTRUSION_TEMPERATURE
write(124323,*) 'MF:',(INTRUSION_TEMPERATURE-FreezeCrock11)/(MeltCrock11-FreezeCrock11)

!Initial Temperature anomaly
IF (FLAG_TEMPCONT==1) THEN


DO I=int((START_WIDTH)/(WIDTH/BASE_X)),int((START_WIDTH+INTRUSION_WIDTH)/(WIDTH/BASE_X))
 DO J=int((HEIGHT-START_DEPTH-INTRUSION_DEPTH)/(HEIGHT/BASE_Y)),int((HEIGHT-START_DEPTH)/(HEIGHT/BASE_Y))
  DO K=int((START_WIDTHZ)/(WIDTHZ/BASE_Z)),int((START_WIDTHZ+INTRUSION_WIDTHZ)/(WIDTHZ/BASE_Z))
   oldA(I,J,K)=INTRUSION_TEMPERATURE
   Temp(I,J,K)=INTRUSION_TEMPERATURE
   newA(I,J,K)=INTRUSION_TEMPERATURE
MaterialSwitch(I,J,K)=11
   MaterialSwitch_B(I,J,K)=11
!Initial Estimate of melt fraction
   MeltFracCrockN1(I,J,K)=(INTRUSION_TEMPERATURE-FreezeCrock11)/(MeltCrock11-FreezeCrock11)
IF (MeltFracCrockN1(I,J,K)>1.0) MeltFracCrockN1(I,J,K)=1.0
IF (MeltFracCrockN1(I,J,K)<0.0) MeltFracCrockN1(I,J,K)=0.0
  MeltFracCrockN2(I,J,K)=MeltFracCrockN1(I,J,K)
  MeltFracCrockN3(I,J,K)=MeltFracCrockN1(I,J,K)
  !COMPT(I,J,K)=7.0
END DO
END DO
END DO

END IF !Flag_TempCont

END IF !FLAG_MUSH
END IF !ZZ=1



DO WHILE (ZZ==FREQUENCYADJUST)
write(1838881,*) ZZ

INTRUSION_TIME=ZZ
INTRUSION_VOLUME=0.0
INTRUSION_ENTHALPY=0.0

length=0.0
rand5=rand5-21


!Readjust the frequency---------------------!
!-------------------------------------------!

rand5=rand5-1
random_input=rand5

FREQUENCYADJUST1=Int(2.*ran2(random_input)*FREQUENCY)
 IF (FREQUENCYADJUST1<1.0) THEN
  FREQUENCYADJUST1=1.0
 END IF


FREQUENCYADJUST=FREQUENCYADJUST+FREQUENCYADJUST1
!write(12,*) ZZ, FREQUENCYADJUST1, FREQUENCYADJUST

!FREQUENCYADJUST=9
!write(12,*) FREQUENCYADJUST

!-------change random number seeds in an incremental way----------------------------!
!-----------------------------------------------------------------------------------!

rand1=rand1-1
rand2=rand2-2
rand3=rand3-3
rand4=rand4-4
rand5=rand5-5
rand6=rand6-6
rand7=rand7-7



!IF ( ZZ<5000) THEN

!REWRITE
TectonicZone=int(TECTONIC_REGION/deltaX)
InjectZone=int(INJECT_WIDTH/deltaX)

TectonicZoneZ=int(TECTONIC_REGIONZ/deltaZ)
InjectZoneZ=int(INJECT_WIDTHZ/deltaZ)


IF (FLAG_MUSH_INTRUSION==1) THEN !Adjust intrusion zone to mush
InjectZone=int(INTRUSION_WIDTH/deltaX)
InjectZoneZ=int(INTRUSION_WIDTHZ/deltaZ)
write(1882881,*) InjectZone,InjectZoneZ
END IF

IF (FLAG_MUSH_INTRUSION==1) THEN
!Mush mode (changed 2026-12-12): pick the sill center and depth inside the INPUT box,
!then set the dike line so that it reaches that center at the sill depth.
!The dike lean (-5..+4 cells over the domain height, never 0) is drawn as before.
random_input=rand1
Icen=INTRUDE_I1+INT(ran2(random_input)*REAL(INTRUDE_I2-INTRUDE_I1+1))
IF (Icen>INTRUDE_I2) Icen=INTRUDE_I2
random_input=rand7
leanX=-5+INT(10.0*ran2(random_input))
IF (leanX==0) leanX=-1
rand1=rand1-1
rand2=rand2-1
random_input=rand1
Kcen=INTRUDE_K1+INT(ran2(random_input)*REAL(INTRUDE_K2-INTRUDE_K1+1))
IF (Kcen>INTRUDE_K2) Kcen=INTRUDE_K2
random_input=rand7
leanZ=-5+INT(10.0*ran2(random_input))
IF (leanZ==0) leanZ=-1
random_input=rand2
Jsill=INTRUDE_J1+INT(ran2(random_input)*REAL(INTRUDE_J2-INTRUDE_J1+1))
IF (Jsill>INTRUDE_J2) Jsill=INTRUDE_J2
!the dike loops below end at J=BASE_Y-randomL; the sill goes at the next cell, Jsill
randomL=BASE_Y+1-Jsill
!dike line: I(J)=basestart-(J-1)*lean/(BASE_Y-1); +0.5 so INT() returns Icen at Jsill
basestart=REAL(Icen)+REAL(Jsill-1)*REAL(leanX)/REAL(BASE_Y-1)+0.5
baseend=basestart+REAL(leanX)
basestartZ=REAL(Kcen)+REAL(Jsill-1)*REAL(leanZ)/REAL(BASE_Y-1)+0.5
baseendZ=basestartZ+REAL(leanZ)
write(1882881,*) randomL
ELSE
random_input=rand1
basestart=int((BASE_X/2))+int((.5-ran2(random_input))*REAL(InjectZone))!(int((BASE_X/2)+int(magmagradient/2))*ran2(rand7))!int((BASE_X/2)+(InjectZone/2)-ran2(rand1)*InjectZone)


random_input=rand7
baseend=basestart-5.0+int(10.0*ran2(random_input))!int((BASE_X/2)+(InjectZone/2)-ran2(rand1)*InjectZone)

IF (basestart==baseend) THEN
basestart=basestart+1
END IF

rand1=rand1-1
rand2=rand2-1
random_input=rand1
basestartZ=int((BASE_Z/2))+int((.5-ran2(random_input))*REAL(InjectZoneZ))

random_input=rand7
baseendZ=basestartZ-5.0+int(10.0*ran2(random_input))!int((BASE_X/2)+(InjectZone/2)-ran2(rand1)*InjectZone)

IF (basestartZ==baseendZ) THEN
basestartZ=basestartZ+1
END IF

random_input=rand2
randomL=INT((INT(BASE_CRUST)/(INT(HEIGHT)/BASE_Y))*ran2(random_input))+int((HEIGHT-BASE_CRUST)/(int(HEIGHT)/BASE_Y))   

DO WHILE (randomL>((int(HEIGHT)/(int(HEIGHT)/BASE_Y))-int(INJECT_HEIGHT/deltaY)))
 rand2=rand2-1
 random_input=rand2
 randomL=INT((INT(BASE_CRUST)/(INT(HEIGHT)/BASE_Y))*ran2(random_input))+int((HEIGHT-BASE_CRUST)/(int(HEIGHT)/BASE_Y))
END DO

END IF !FLAG_MUSH_INTRUSION placement


!Check to see if the dike will intersect a pocket of high melt fraction melt, if
!so, adjust randomL


randomM=randomL

!write(997,*) 2

DO J=int((HEIGHT-BASE_CRUST)/REAL(HEIGHT/BASE_Y))+15,(BASE_Y-randomL)
 Bterm=1.0-((BASE_Y-1.0)/(basestart-baseend))*basestart
 Mterm=((BASE_Y-1.0)/(basestart-baseend))
 I=int(((REAL(J)-(Bterm))/Mterm))

 BtermZ=1.0-((BASE_Z-1.0)/(basestartZ-baseendZ))*basestartZ
 MtermZ=((BASE_Z-1.0)/(basestartZ-baseendZ))
 K=int(((REAL(J)-(BtermZ))/MtermZ))

!write(997,*)3,Bterm,Mterm
!write(997,*)4,I,K
!write(997,*)5,BtermZ,MtermZ


IF (MeltFracCrockN1(I,J,K)>CRITICAL_MELT) THEN
 randomM=BASE_Y-J
! write(8211,*) 2,randomM,randomL
! write(8211,*) MeltFracCrockN1(I,J,K)
 EXIT
END IF


IF (MeltFracDikeN1(I,J,K)>CRITICAL_MELT) THEN
 randomM=BASE_Y-J
 !write(8211,*)3,randomM,randomL
 !write(8211,*) MeltFracDikeN1(I,J,K)
 EXIT
END IF


END DO !J loop

IF ((BASE_Y-randomM)<(BASE_Y-randomL)) THEN
  randomL=randomM
  !write(8211,*) 4
END IF


!write(10001,*)randomL
DIKE_LENGTH=randomL-INT((HEIGHT-BASE_CRUST)/(HEIGHT/BASE_Y))
!write(10001,*)basestart,baseend,randomL,DIKE_LENGTH


INTRUSION=1



IF (INTRUSION==1) THEN
!write(10002,*)int((HEIGHT-BASE_CRUST)/REAL(HEIGHT/BASE_Y)),randomL

DO J=int((HEIGHT-BASE_CRUST)/REAL(HEIGHT/BASE_Y)),BASE_Y-randomL !DUFEK4_19
 Bterm=1.0-((BASE_Y-1.0)/(basestart-baseend))*basestart
 Mterm=((BASE_Y-1.0)/(basestart-baseend))
 
 I=int(((REAL(J)-(Bterm))/Mterm))

 BtermZ=1.0-((BASE_Y-1.0)/(basestartZ-baseendZ))*basestartZ
 MtermZ=((BASE_Y-1.0)/(basestartZ-baseendZ))

 K=int(((REAL(J)-(BtermZ))/MtermZ))

!write(997,*)6,I,K

!write(10002,*)Mterm,Bterm,I,J

 IF (I==0) THEN
  I=1
 END IF


!-----Now "Draw in ELEMENTS"
!-------------------------------randomL is subtracted from the length, keep at 0 if you want dikes to pass all
!---------------------------------the way through.



SILL_HEIGHT=J+1

IF (J<SILL_HEIGHT) THEN




   DO II=1,BASE_X
    DO JJ=1,BASE_Y
     DO KK=1,BASE_Z
     MaterialSwitchC(II,JJ,KK)=MaterialSwitch(II,JJ,KK)
     MaterialSwitchC_B(II,JJ,KK)=MaterialSwitch_B(II,JJ,KK)
     oldAC(II,JJ,KK)=oldA(II,JJ,KK)
     newAC(II,JJ,KK)=newA(II,JJ,KK)
     TempC(II,JJ,KK)=Temp(II,JJ,KK)
     MeltFracDikeN1C(II,JJ,KK)=MeltFracDikeN1(II,JJ,KK)
     MeltFracCrockN1C(II,JJ,KK)=MeltFracCrockN1(II,JJ,KK)
     MeltFracDikeN2C(II,JJ,KK)=MeltFracDikeN2(II,JJ,KK)
     MeltFracCrockN2C(II,JJ,KK)=MeltFracCrockN2(II,JJ,KK)
     MeltFracDikeN3C(II,JJ,KK)=MeltFracDikeN3(II,JJ,KK)
     MeltFracCrockN3C(II,JJ,KK)=MeltFracCrockN3(II,JJ,KK)
   END DO
END DO
END DO

!EXTENSION: Shift things away from dike
random_input=rand3
random_switch=ran2(rand3)
rand3=rand3-1
!tracker

dikeshift=PDIKE/2



END IF  !SILL_HEIGHT
END DO  !J 


!put in sills

  DO II=1,BASE_X
    DO JJ=1,BASE_Y
      DO KK=1,BASE_Z
     MaterialSwitchC(II,JJ,KK)=MaterialSwitch(II,JJ,KK)
     MaterialSwitchC_B(II,JJ,KK)=MaterialSwitch_B(II,JJ,KK)
     oldAC(II,JJ,KK)=oldA(II,JJ,KK)
     newAC(II,JJ,KK)=newA(II,JJ,KK)
     TempC(II,JJ,KK)=Temp(II,JJ,KK)
     MeltFracDikeN1C(II,JJ,KK)=MeltFracDikeN1(II,JJ,KK)
     MeltFracCrockN1C(II,JJ,KK)=MeltFracCrockN1(II,JJ,KK)
     MeltFracDikeN2C(II,JJ,KK)=MeltFracDikeN2(II,JJ,KK)
     MeltFracCrockN2C(II,JJ,KK)=MeltFracCrockN2(II,JJ,KK)
     MeltFracDikeN3C(II,JJ,KK)=MeltFracDikeN3(II,JJ,KK)
     MeltFracCrockN3C(II,JJ,KK)=MeltFracCrockN3(II,JJ,KK)
   END DO
END DO
END DO

!J=BASE_Y-randomL
!!!CHECK1   J=randomL
!J is from last element in dike loop

I=int(((REAL(J)-(Bterm))/Mterm))
K=int(((REAL(J)-(BtermZ))/MtermZ))

IF (J>int((HEIGHT-BASE_CRUST)/REAL(HEIGHT/BASE_Y))) THEN

!Sill lengths (changed 2026-12-14): each horizontal length is drawn uniformly between DIKE_WIDTH and
!SILL_LENGTH and rounded to whole cells (at least 1). The old rule, half-width int(ran2*SILL_P1) redrawn
!until >= PDIKE, fixed every sill at 4x4 cells with 225 m cells.
rand4=rand4-1
random_input=rand4
SILL_NX=MAX(1,NINT((DIKE_WIDTH+ran2(random_input)*(SILL_LENGTH-DIKE_WIDTH))/deltaX))
rand4=rand4-1
random_input=rand4
SILL_NZ=MAX(1,NINT((DIKE_WIDTH+ran2(random_input)*(SILL_LENGTH-DIKE_WIDTH))/deltaZ))




!Dufek check point 8_4
!IF (I==0) THEN  
!I=1 
!END IF
!Sill cells ISL1..ISL1+SILL_NX-1 (x) and KSL1..KSL1+SILL_NZ-1 (z) around the dike position I, K.
!In mush mode the whole sill stays in the box (changed 2026-12-14; only the center was kept in the box,
!so sills reached up to half their length outside it); a sill longer than the box is cut to the box.
IF (FLAG_MUSH_INTRUSION==1) THEN
 SILL_NX=MIN(SILL_NX,INTRUDE_I2-INTRUDE_I1+1)
 SILL_NZ=MIN(SILL_NZ,INTRUDE_K2-INTRUDE_K1+1)
END IF
ISL1=I-SILL_NX/2
KSL1=K-SILL_NZ/2
IF (FLAG_MUSH_INTRUSION==1) THEN
 ISL1=MAX(INTRUDE_I1,MIN(INTRUDE_I2-SILL_NX+1,ISL1))
 KSL1=MAX(INTRUDE_K1,MIN(INTRUDE_K2-SILL_NZ+1,KSL1))
 I=ISL1+SILL_NX/2
 K=KSL1+SILL_NZ/2
END IF
randomX=SILL_NX/2   !kept for record_intrusion_flux
randomZ=SILL_NZ/2
write(1882883,'(7I8)') ZZ,I,K,J-SILL_WIDTH+1,J,SILL_NX,SILL_NZ
IF (I>3 .and. I<BASE_X-3) THEN
IF (K>3 .and. K<BASE_Z-3) THEN
!write(10005,*)J,SILL_HEIGHT,randomL,randomX,I,SILL_WIDTH

DO KK=KSL1,KSL1+SILL_NZ-1
DO II=ISL1,ISL1+SILL_NX-1
IF (II>1) THEN
IF (KK>1) THEN
 DO JJ=SILL_WIDTH+1,J+SILL_WIDTH
     MaterialSwitch(II,JJ-SILL_WIDTH,KK)=MaterialSwitchC(II,JJ,KK)
     MaterialSwitch_B(II,JJ-SILL_WIDTH,KK)=MaterialSwitchC_B(II,JJ,KK)
   !oldA(II,JJ-1)=oldA(II,JJ)
   newA(II,JJ-SILL_WIDTH,KK)=newAC(II,JJ,KK)
oldA(II,JJ-SILL_WIDTH,KK)=oldAC(II,JJ,KK)   
Temp(II,JJ-SILL_WIDTH,KK)=TempC(II,JJ,KK)   !was TempC(..)=TempC(..), which left Temp unshifted (2026-12-14)
!Temp(II-1,J)=TempC(II,JJ)
   MeltFracDikeN1(II,JJ-SILL_WIDTH,KK)=MeltFracDikeN1C(II,JJ,KK)
!The rest of the column state moves too (added 2026-12-14): the crustal melt fractions were left in place,
!so shifted crust took the melt fractions of the cells that had been there
   MeltFracDikeN2(II,JJ-SILL_WIDTH,KK)=MeltFracDikeN2C(II,JJ,KK)
   MeltFracDikeN3(II,JJ-SILL_WIDTH,KK)=MeltFracDikeN3C(II,JJ,KK)
   MeltFracCrockN1(II,JJ-SILL_WIDTH,KK)=MeltFracCrockN1C(II,JJ,KK)
   MeltFracCrockN2(II,JJ-SILL_WIDTH,KK)=MeltFracCrockN2C(II,JJ,KK)
   MeltFracCrockN3(II,JJ-SILL_WIDTH,KK)=MeltFracCrockN3C(II,JJ,KK)
   MAXTEMP(II,JJ-SILL_WIDTH,KK)=MAXTEMP(II,JJ,KK)   !JJ ascending, so the source is not yet overwritten
 END DO



   DO JJ=1,SILL_WIDTH
! IF (J>JJ) THEN
   MaterialSwitch(II,J-SILL_WIDTH+JJ,KK)=2
   MaterialSwitch_B(II,J-SILL_WIDTH+JJ,KK)=2
   oldA(II,J-SILL_WIDTH+JJ,KK)=DikeTemp
   newA(II,J-SILL_WIDTH+JJ,KK)=DikeTemp
   Temp(II,J-SILL_WIDTH+JJ,KK)=DikeTemp
   MeltFracDikeN1(II,J-SILL_WIDTH+JJ,KK)=1.0
   MeltFracDikeN2(II,J-SILL_WIDTH+JJ,KK)=1.0   !N2, N3 too (2026-12-14)
   MeltFracDikeN3(II,J-SILL_WIDTH+JJ,KK)=1.0
IF (FLAG_MUSH_INTRUSION/=1 .or. MUSH_SILL_MATERIAL==2) THEN  !each sill cell counted once (2026-12-12)
  M_VOLUME=M_VOLUME+deltaX*deltaY*deltaZ
  INTRUSION_VOLUME=INTRUSION_VOLUME+deltaX*deltaY*deltaZ
  !thermal energy brought in, relative to 0 C: fully molten at DikeTemp (added 2026-12-15)
  INTRUSION_ENTHALPY=INTRUSION_ENTHALPY+rho_melt_basalt*deltaX*deltaY*deltaZ*(cp_melt_basalt*DikeTemp+Latentdike)
END IF
!END IF

IF (FLAG_MUSH_INTRUSION==1 .and. MUSH_SILL_MATERIAL==11) THEN
   MaterialSwitch(II,J-SILL_WIDTH+JJ,KK)=11
   MaterialSwitch_B(II,J-SILL_WIDTH+JJ,KK)=11
   oldA(II,J-SILL_WIDTH+JJ,KK)=MeltCrock11
   newA(II,J-SILL_WIDTH+JJ,KK)=MeltCrock11
   Temp(II,J-SILL_WIDTH+JJ,KK)=MeltCrock11
   MeltFracCrockN1(II,J-SILL_WIDTH+JJ,KK)=1.0
  S_VOLUME=S_VOLUME+deltaX*deltaY*deltaZ
  INTRUSION_VOLUME=INTRUSION_VOLUME+deltaX*deltaY*deltaZ
  INTRUSION_ENTHALPY=INTRUSION_ENTHALPY+rho_melt_basalt*deltaX*deltaY*deltaZ*(cp_melt_basalt*MeltCrock11+LatentCrock)
END IF

    END DO !SILL_WIDTH

   END IF !KK
  END IF !II
 END DO !II
END DO ! KK

END IF !K CHECK
END IF !I CHECK
END IF !J>

END IF ! INTRUSION

!Report here intrusion_volume
write(99997122,300) INTRUSION_VOLUME
write(99997123,'(I10,2ES16.7)') ZZ,INTRUSION_VOLUME,INTRUSION_ENTHALPY

L=L+1   !CHECKPOINT 11_17
END DO  ! END OF RANDOM
!DIKING------------------------------------------------------!
!-----------------------------------------------------------------------------------!




! formats used in this routine
300 FORMAT(1F40.15)
END SUBROUTINE intrude_dikes_sills
