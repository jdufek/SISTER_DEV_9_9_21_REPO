!----------------------------------------------------------------------------!
! eruption: Eruption check and melt removal
! Moved verbatim from Sisters_BIN_2.f90 lines 3110-3488 (commit 3a8d90d).
!----------------------------------------------------------------------------!
SUBROUTINE eruption
USE run
USE utilities
IMPLICIT NONE
INTEGER::EF_J   ! (2026-12-18) top row of the effusive deposit in a column
!-------9_8_23-------------------------------!
!Region of code for eruption ----------------!

!Determine whether to tranport melt

DZ=(WIDTHZ/REAL(BASE_Z))
DY=(HEIGHT/REAL(BASE_Y))
DX=(WIDTH/REAL(BASE_X))
TOTAL_MELT_LC=0.0

IF (mod(ZZ,INT(FREQUENCY_ERUPT_CHECK))==0) THEN

IF (ZZ .NE. INTRUSION_TIME .and. ZZ .NE. INTRUSION_TIME-1) THEN

write(999870,200) ZZ
ERUPT_DIKE_MELT=0.0
ERUPT_CROCK_MELT=0.0
ERUPT_CELLS=0.0
ERUPT_REMOVED_MELT=0.0
ERUPT_REMOVED_HEAT=0.0
ERUPT_MELT_ENTHALPY=0.0

DO I=(BASE_X/2)-InjectZone/2,(BASE_X/2)+InjectZone/2
 DO J=JSURF-MAXVAL(JLOFF)+INT(HT_MOHO_ERUPT/DY)-INT(BASE_CRUST/DY),MAXVAL(JSRF)-INT(2000.0/DY)  !Avoiding erupting material in the upper 2 km (needed for effusive cases)
!Currently upper 10 km above moho
  DO K=(BASE_Z/2)-InjectZoneZ/2,(BASE_Z/2)+InjectZoneZ/2
!(2026-12-18) window of this column: from HT_MOHO_ERUPT above its Moho (layer reference row JSURF-JLOFF) to 2 km
!below its own ground (topography; the loop bounds above cover all columns)
IF (J<JSURF-JLOFF(I,K)+INT(HT_MOHO_ERUPT/DY)-INT(BASE_CRUST/DY) .OR. J>JSRF(I,K)-INT(2000.0/DY)) CYCLE

IF (MeltFracDikeN1(I,J,K)>CRITICAL_MELT .or. MeltFracCrockN1(I,J,K)>CRITICAL_MELT) THEN
   TOTAL_MELT_LC=TOTAL_MELT_LC+MeltFracDikeN1(I,J,K)*DX*DY*DZ
   TOTAL_MELT_LC=TOTAL_MELT_LC+MeltFracCrockN1(I,J,K)*DX*DY*DZ
   ERUPT_DIKE_MELT=ERUPT_DIKE_MELT+MeltFracDikeN1(I,J,K)*DX*DY*DZ
   ERUPT_CROCK_MELT=ERUPT_CROCK_MELT+MeltFracCrockN1(I,J,K)*DX*DY*DZ
END IF

END DO
END DO
END DO


write(999871,300) TOTAL_MELT_LC


Delta_Temp_Erupt_Sum=0.0
Delta_Temp_Counter=0.0
Temp_Erupt_Avg=0.0

DO I=(BASE_X/2)-InjectZone/2,(BASE_X/2)+InjectZone/2
 DO J=JSURF-MAXVAL(JLOFF)+INT(HT_MOHO_ERUPT/DY)-INT(BASE_CRUST/DY),MAXVAL(JSRF)
!Currently upper 10 km above moho
  DO K=(BASE_Z/2)-InjectZoneZ/2,(BASE_Z/2)+InjectZoneZ/2
IF (J<JSURF-JLOFF(I,K)+INT(HT_MOHO_ERUPT/DY)-INT(BASE_CRUST/DY) .OR. J>JSRF(I,K)) CYCLE   ! this column (2026-12-18)


!Reset at extraction condition ---will need adjusted
IF (MaterialSwitch(I,J,K)==2 .and. TOTAL_MELT_LC>MIN_ERUPT_VOLUME) THEN
 IF (MeltFracDikeN1(I,J,K)>CRITICAL_MELT) THEN 

!Determine eruptive residual temperature
!First determine nearest pressure

PRESSURE_1=LITHO_P(I,J,K)   ! lithostatic pressure of the cell, pressure.f90 (2026-12-18)
PRESSURE_2=PRESSURE_1/(1000.0*1e5) !Converts to kbar
PRESSURE_3=int(PRESSURE_2)
II=INT(CRITICAL_MELT/.05)
IF (II<2) II=3
IF (PRESSURE_3<1) PRESSURE_3=1

!ERUPT_RESIDUAL_TEMP=TEMPERATURE_TABLE_2(PRESSURE_3,II-2) !Modify later to make '12' adaptable to critical melt fraction 
ERUPT_RESIDUAL_TEMP=ERUPT_TRES_DIKE   !from the solver's melting curve, in equilibrium with the residue (2026-12-15)


!Melt and heat removed from this cell (sensible to the residual temperature, latent to the residual melt fraction)
ERUPT_CELLS=ERUPT_CELLS+1.0
ERUPT_DF=MeltFracDikeN1(I,J,K)-(CRITICAL_MELT-.1)
!Melt removed: the part above the residual melt fraction, (f-fres) of the cell; the other 1-(f-fres)
!stays as residue at fres (2026-12-15: was (f-fres)/(1-fres), which left nothing of a fully molten cell)
ERUPT_REMOVED_MELT=ERUPT_REMOVED_MELT+ERUPT_DF*DX*DY*DZ
ERUPT_REMOVED_HEAT=ERUPT_REMOVED_HEAT+density(I,J,K)*DX*DY*DZ*(cp(I,J,K)*(newA(I,J,K)-ERUPT_RESIDUAL_TEMP)&
   +Latentdike*ERUPT_DF)
!thermal energy carried out by the erupted melt, relative to 0 C, same basis as INTRUSION_ENERGY (2026-12-15)
ERUPT_MELT_ENTHALPY=ERUPT_MELT_ENTHALPY+rho_melt_basalt*ERUPT_DF*DX*DY*DZ*(cp_melt_basalt*newA(I,J,K)+Latentdike)
IF (ERUPT_COMPACTION>0) THEN
 ERUPT_MARK(I,J,K)=.TRUE.
 ERUPT_COLLAPSE(I,K)=ERUPT_COLLAPSE(I,K)+ERUPT_DF*DY
END IF

WRITE(7813311,*) ZZ,J,"B:"
WRITE(7813311,*) ERUPT_RESIDUAL_TEMP,PRESSURE_3
       
  newA(I,J,K)=ERUPT_RESIDUAL_TEMP
  oldA(I,J,K)=ERUPT_RESIDUAL_TEMP
  Temp(I,J,K)=ERUPT_RESIDUAL_TEMP
  MeltFracDikeN1(I,J,K)=CRITICAL_MELT-.1  
  MeltFracDikeN2(I,J,K)=CRITICAL_MELT-.1
  MeltFracDikeN3(I,J,K)=CRITICAL_MELT-.1  
!write(999970,200) ZZ
 END IF
END IF

IF (MaterialSwitch(I,J,K)==11 .and. TOTAL_MELT_LC>MIN_ERUPT_VOLUME) THEN
 IF (MeltFracCrockN1(I,J,K)>CRITICAL_MELT) THEN


!Determine eruptive residual temperature
!First determine nearest pressure

PRESSURE_1=LITHO_P(I,J,K)   ! lithostatic pressure of the cell, pressure.f90 (2026-12-18)
PRESSURE_2=PRESSURE_1/(1000.0*1e5) !Converts to kbar
PRESSURE_3=int(PRESSURE_2)
II=INT(CRITICAL_MELT/.05)
IF (II<2) II=3
IF (PRESSURE_3<1) PRESSURE_3=1

!ERUPT_RESIDUAL_TEMP=TEMPERATURE_TABLE_11(PRESSURE_3,II-2) !Modify later to make '12' adaptable to critical melt fraction
ERUPT_RESIDUAL_TEMP=ERUPT_TRES_CROCK(11)   !from the solver's melting curve (2026-12-15)

!Delta Temp
Delta_Temp_Erupt_Sum=newA(I,J,K)-ERUPT_RESIDUAL_TEMP

!Delta Temp counter
Delta_Temp_Counter=Delta_Temp_Counter+1.0


!Melt and heat removed from this cell (sensible to the residual temperature, latent to the residual melt fraction)
ERUPT_CELLS=ERUPT_CELLS+1.0
ERUPT_DF=MeltFracCrockN1(I,J,K)-(CRITICAL_MELT-.1)
!Melt removed: the part above the residual melt fraction, (f-fres) of the cell; the other 1-(f-fres)
!stays as residue at fres (2026-12-15: was (f-fres)/(1-fres), which left nothing of a fully molten cell)
ERUPT_REMOVED_MELT=ERUPT_REMOVED_MELT+ERUPT_DF*DX*DY*DZ
ERUPT_REMOVED_HEAT=ERUPT_REMOVED_HEAT+density(I,J,K)*DX*DY*DZ*(cp(I,J,K)*(newA(I,J,K)-ERUPT_RESIDUAL_TEMP)&
   +LatentCrock*ERUPT_DF)
ERUPT_MELT_ENTHALPY=ERUPT_MELT_ENTHALPY+rho_melt_basalt*ERUPT_DF*DX*DY*DZ*(cp_melt_basalt*newA(I,J,K)+LatentCrock)
IF (ERUPT_COMPACTION>0) THEN
 ERUPT_MARK(I,J,K)=.TRUE.
 ERUPT_COLLAPSE(I,K)=ERUPT_COLLAPSE(I,K)+ERUPT_DF*DY
END IF

WRITE(7813311,*) ZZ,J,"S:"
WRITE(7813311,*) ERUPT_RESIDUAL_TEMP,PRESSURE_3

  newA(I,J,K)=ERUPT_RESIDUAL_TEMP    !JD TEST
  oldA(I,J,K)=ERUPT_RESIDUAL_TEMP
  Temp(I,J,K)=ERUPT_RESIDUAL_TEMP !ERUPT_RESIDUAL_TEMP
  MeltFracCrockN1(I,J,K)=CRITICAL_MELT-.1   
  MeltFracCrockN2(I,J,K)=CRITICAL_MELT-.1
  MeltFracCrockN3(I,J,K)=CRITICAL_MELT-.1
!write(999970,200) ZZ
 END IF


END IF




!Melted crust erupts too (added 2026-12-14): it counted toward the trigger but was never removed.
!Same treatment as the sill cells, with the residual temperature from the cell's own melting line.
IF ((MaterialSwitch(I,J,K)==1 .or. (MaterialSwitch(I,J,K)>=3 .and. MaterialSwitch(I,J,K)<=6)) .and. TOTAL_MELT_LC>MIN_ERUPT_VOLUME) THEN
 IF (MeltFracCrockN1(I,J,K)>CRITICAL_MELT) THEN
PRESSURE_1=LITHO_P(I,J,K)   ! lithostatic pressure of the cell, pressure.f90 (2026-12-18)
PRESSURE_2=PRESSURE_1/(1000.0*1e5) !Converts to kbar
PRESSURE_3=int(PRESSURE_2)
II=INT(CRITICAL_MELT/.05)
IF (II<2) II=3
IF (PRESSURE_3<1) PRESSURE_3=1
ERUPT_RESIDUAL_TEMP=ERUPT_TRES_CROCK(MaterialSwitch(I,J,K))   !solver's melting line for this material (2026-12-15)
ERUPT_CELLS=ERUPT_CELLS+1.0
ERUPT_DF=MeltFracCrockN1(I,J,K)-(CRITICAL_MELT-.1)
!Melt removed: the part above the residual melt fraction, (f-fres) of the cell; the other 1-(f-fres)
!stays as residue at fres (2026-12-15: was (f-fres)/(1-fres), which left nothing of a fully molten cell)
ERUPT_REMOVED_MELT=ERUPT_REMOVED_MELT+ERUPT_DF*DX*DY*DZ
ERUPT_REMOVED_HEAT=ERUPT_REMOVED_HEAT+density(I,J,K)*DX*DY*DZ*(cp(I,J,K)*(newA(I,J,K)-ERUPT_RESIDUAL_TEMP)&
   +LatentCrock*ERUPT_DF)
ERUPT_MELT_ENTHALPY=ERUPT_MELT_ENTHALPY+rho_melt_basalt*ERUPT_DF*DX*DY*DZ*(cp_melt_basalt*newA(I,J,K)+LatentCrock)
IF (ERUPT_COMPACTION>0) THEN
 ERUPT_MARK(I,J,K)=.TRUE.
 ERUPT_COLLAPSE(I,K)=ERUPT_COLLAPSE(I,K)+ERUPT_DF*DY
END IF
  newA(I,J,K)=ERUPT_RESIDUAL_TEMP
  oldA(I,J,K)=ERUPT_RESIDUAL_TEMP
  Temp(I,J,K)=ERUPT_RESIDUAL_TEMP
  MeltFracCrockN1(I,J,K)=CRITICAL_MELT-.1
  MeltFracCrockN2(I,J,K)=CRITICAL_MELT-.1
  MeltFracCrockN3(I,J,K)=CRITICAL_MELT-.1
 END IF
END IF

!  IF (TOTAL_MELT_LC>MIN_ERUPT_VOLUME) THEN
!write(999970,200) ZZ
!END IF





END DO
  END DO
END DO


IF (TOTAL_MELT_LC>MIN_ERUPT_VOLUME) THEN

Temp_Erupt_Avg=ERUPT_RESIDUAL_TEMP+(Delta_Temp_Erupt_Sum/Delta_Temp_Counter)
!Find nearest temperature in TEMPERATURE_TABLE_11

II=20
DO I=1,19
 IF (Temp_Erupt_Avg>TEMPERATURE_TABLE_11(3,I) .and. Temp_Erupt_Avg<=TEMPERATURE_TABLE_11(3,I+1)) THEN
       II=I
  END IF
END DO

II=II+1

IF (II>=19) II=20

Erupt_Avg_MF=REAL(II)/20.0

!END IF

!write(999871,300) TOTAL_MELT_LC

  IF (TOTAL_MELT_LC>MIN_ERUPT_VOLUME) THEN
write(999970,200) ZZ
!Compaction after the eruption (added 2026-12-14). Each column of the eruption zone accumulates the
!thickness of melt removed (ERUPT_COLLAPSE); each whole cell of it removes one erupted cell from the column.
!ERUPT_COMPACTION=1 (floor up): the lowest erupted cells go and the column below moves up, the bottom row
!refilling the base (reverse of the sill accommodation, which pushes the column below a sill down).
!ERUPT_COMPACTION=2 (roof down): the highest erupted cells go and the column above moves down, the top row
!refilling the surface. ERUPT_SHIFT keeps each column's total shift (m): Moho rise or surface subsidence.
IF (ERUPT_COMPACTION>0) THEN
ERUPT_NREMOVED=0.0
DO ICMP=(BASE_X/2)-InjectZone/2,(BASE_X/2)+InjectZone/2
 DO KCMP=(BASE_Z/2)-InjectZoneZ/2,(BASE_Z/2)+InjectZoneZ/2
  NCMP=INT(ERUPT_COLLAPSE(ICMP,KCMP)/DY)
  IF (NCMP>0) THEN
   CMP_DEL=.FALSE.
   JDEL=0
   IF (ERUPT_COMPACTION==1) THEN
    DO JCMP=1,BASE_Y
     IF (ERUPT_MARK(ICMP,JCMP,KCMP) .and. JDEL<NCMP) THEN
      CMP_DEL(JCMP)=.TRUE.
      JDEL=JDEL+1
      JEND=JCMP
     END IF
    END DO
   ELSE
    DO JCMP=BASE_Y,1,-1
     IF (ERUPT_MARK(ICMP,JCMP,KCMP) .and. JDEL<NCMP) THEN
      CMP_DEL(JCMP)=.TRUE.
      JDEL=JDEL+1
      JEND=JCMP
     END IF
    END DO
   END IF
   ERUPT_COLLAPSE(ICMP,KCMP)=ERUPT_COLLAPSE(ICMP,KCMP)-REAL(JDEL)*DY
   ERUPT_SHIFT(ICMP,KCMP)=ERUPT_SHIFT(ICMP,KCMP)+REAL(JDEL)*DY
   ERUPT_NREMOVED=ERUPT_NREMOVED+REAL(JDEL)
   DO JCMP=1,BASE_Y
    CMP_SRC(JCMP)=JCMP
   END DO
   IF (ERUPT_COMPACTION==1) THEN
    JSRC=JEND
    DO JCMP=JEND,1,-1
     DO WHILE (JSRC>=1)
      IF (.NOT. CMP_DEL(JSRC)) EXIT
      JSRC=JSRC-1
     END DO
     IF (JSRC>=1) THEN
      CMP_SRC(JCMP)=JSRC
      JSRC=JSRC-1
     ELSE
      CMP_SRC(JCMP)=1
     END IF
    END DO
   ELSE
    JSRC=JEND
    DO JCMP=JEND,BASE_Y
     DO WHILE (JSRC<=BASE_Y)
      IF (.NOT. CMP_DEL(JSRC)) EXIT
      JSRC=JSRC+1
     END DO
     IF (JSRC<=BASE_Y) THEN
      CMP_SRC(JCMP)=JSRC
      JSRC=JSRC+1
     ELSE
      CMP_SRC(JCMP)=BASE_Y
     END IF
    END DO
   END IF
   CALL shift_column(ICMP,KCMP,CMP_SRC)   ! the same arrays as before, now in shift.f90 (2026-12-18)
  END IF
  ERUPT_MARK(ICMP,:,KCMP)=.FALSE.
 END DO
END DO
END IF
write(999973,'(I10,9ES16.7)') ZZ,TOTAL_MELT_LC,ERUPT_DIKE_MELT,ERUPT_CROCK_MELT,ERUPT_CELLS,ERUPT_REMOVED_MELT,ERUPT_REMOVED_HEAT,&
   ERUPT_NREMOVED,MAXVAL(ERUPT_SHIFT),ERUPT_MELT_ENTHALPY
END IF

!Check to see if eruption volume is large enough
IF (TOTAL_MELT_LC>MIN_ERUPT_VOLUME) THEN
!ERUPTION_VOLUME now records the melt volume removed (changed 2026-12-14); it was TOTAL_MELT_LC, which
!counts all melt in cells above CRITICAL_MELT, crust included. TOTAL_MELT_LC is still in ERUPTION_REMOVED.
write(999971,300) ERUPT_REMOVED_MELT
WIDTH_LC=sqrt(TOTAL_MELT_LC/SILL_THICKNESS)
ELSE
WIDTH_LC=0
END IF
!write(7681,*) ZZ,TOTAL_MELT_LC,WIDTH_LC

write(99987,*) WIDTH_LC

IF (WIDTH_LC>DX) THEN

!JD
!IF (WIDTH_LC>SILL_LENGTH) THEN
! WIDTH_LC=SILL_LENGTH
!END IF

write(99987,*) 2
write(99987,*) WIDTH_LC


SILL_P2=int(WIDTH_LC/DX)

IF (SILL_P2<=PDIKE) SILL_P2=PDIKE+1
!IF (MeltFracDikeN1(BASE_X/2,BASE_Y-INT(MID_CRUST/DY))>0.05) THEN
INT_TEMP=MeltCrock11
!newA(BASE_X/2,BASE_Y-INT(50000.0)/INT(HEIGHT/BASE_Y),BASE_Z/2)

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
     randomL=INT((ZSURF-(10000.0*ran2(random_input)))/DY)


DIKE_LENGTH=randomL-INT((ZSURF-50000.)/(HEIGHT/BASE_Y))
write(99987,*) DIKE_LENGTH


!write(121212,*)ZZ,randomL,DIKE_LENGTH
!write(121212,*)int((HEIGHT-10000.)/REAL(HEIGHT/BASE_Y))
!write(121212,*)BASE_Y-randomL


!Check to see if intersecting melt pocket

randomL=0  !CHanged 9_8_23
randomM=randomL

DO J=int((ZSURF-BASE_CRUST)/REAL(HEIGHT/BASE_Y))+200,(JSURF-randomL)
 Bterm=1.0-((BASE_Y-1.0)/(basestart-baseend))*basestart
 Mterm=((BASE_Y-1.0)/(basestart-baseend))
 I=int(((REAL(J)-(Bterm))/Mterm))

BtermZ=1.0-((BASE_Z-1.0)/(basestartZ-baseendZ))*basestartZ
 MtermZ=((BASE_Z-1.0)/(basestartZ-baseendZ))
 K=int(((REAL(J)-(BtermZ))/MtermZ))



IF (MeltFracCrockN1(I,J,K)>CRITICAL_MELT) THEN
 randomM=JSURF-J
 !write(8211,*) 2,randomM,randomL
 !write(8211,*) MeltFracCrockN1(I,J,K)
 EXIT
END IF


IF (MeltFracDikeN1(I,J,K)>CRITICAL_MELT) THEN
 randomM=JSURF-J
 !write(8211,*)3,randomM,randomL
 !write(8211,*) MeltFracDikeN1(I,J,K)
 EXIT
END IF


END DO !J

IF ((JSURF-randomM)<(JSURF-randomL)) THEN
  randomL=randomM
 ! write(8211,*) 4
END IF


!!!!!!!!!!


randomL=0 !Modified 9_8_23

DO J=int((ZSURF-BASE_CRUST)/REAL(HEIGHT/BASE_Y))+1,(JSURF-randomL)
 Bterm=1.0-((BASE_Y-1.0)/(basestart-baseend))*basestart
 Mterm=((BASE_Y-1.0)/(basestart-baseend))
 I=int(((REAL(J)-(Bterm))/Mterm))

 BtermZ=1.0-((BASE_Z-1.0)/(basestartZ-baseendZ))*basestartZ
 MtermZ=((BASE_Z-1.0)/(basestartZ-baseendZ))
 K=int(((REAL(J)-(BtermZ))/MtermZ))

END DO





J=JSURF-1 ! To keep just below the boundary! -Random_l  !modified this for all to surface...check
write(99987,*) 3
write(99987,*) BASE_Y

!DO J=50000,BASE_Y-5 !int((HEIGHT-50000.)/REAL(HEIGHT/BASE_Y)),BASE_Y-randomL
!!DUFEK4_19
 Bterm=1.0-((BASE_Y-1.0)/(basestart-baseend))*basestart
 Mterm=((BASE_Y-1.0)/(basestart-baseend))

 I=int(((REAL(J)-(Bterm))/Mterm))

BtermZ=1.0-((BASE_Z-1.0)/(basestartZ-baseendZ))*basestartZ
MtermZ=((BASE_Z-1.0)/(basestartZ-baseendZ))

 K=BASE_Z/2 !int(((REAL(J)-(BtermZ))/MtermZ))



rand4=rand4-1
random_input=rand4
randomX=int(ran2(random_input)*REAL(SILL_P2))
write(99987,*) 4, ZZ

write(99987,*) '..',randomX,REAL(SILL_P2)
write(99987,*) '...',PDIKE

DO WHILE(randomX<PDIKE)
rand4=rand4-1
random_input=rand4
randomX=int(ran2(random_input)*REAL(SILL_P2))
END DO

write(99987,*) 5,randomX
write(99987,*) 6, ZZ

rand4=rand4-1
random_input=rand4
randomZ=int(ran2(random_input)*REAL(SILL_P2))

DO WHILE(randomZ<PDIKE)
rand4=rand4-1
random_input=rand4
randomZ=int(ran2(random_input)*REAL(SILL_P2))
END DO

write(99987,*) 7,randomZ
write(99987,*) 8, ZZ

write(99987,*) 9, K-randomZ+1
write(99987,*) 10, K+randomZ
write(99987,*) 11, I-randomX+1
write(99987,*) 12, I+randomX

IF (EFF_EXP==1) THEN
DO KK=K-randomZ+1,K+randomZ
DO II=I-randomX+1,I+randomX
IF (II>1) THEN
IF (KK>1) THEN
EF_J=MIN(J,JSRF(II,KK)-1)   ! (2026-12-18) just below the ground of this column (topography)
DO JJ=1,SILL_WIDTH
! IF (J>JJ) THEN
   MaterialSwitch(II,EF_J-SILL_WIDTH+JJ,KK)=11
   MaterialSwitch_B(II,EF_J-SILL_WIDTH+JJ,KK)=11
   oldA(II,EF_J-SILL_WIDTH+JJ,KK)=Temp_Erupt_Avg !DikeTemp
  newA(II,EF_J-SILL_WIDTH+JJ,KK)=Temp_Erupt_Avg !DikeTemp
   Temp(II,EF_J-SILL_WIDTH+JJ,KK)=Temp_Erupt_Avg !DikeTemp
   MeltFracCrockN1(II,EF_J-SILL_WIDTH+JJ,KK)=Erupt_Avg_MF
S_VOLUME=S_VOLUME+deltaX*deltaY*deltaZ
!END IF

END DO !JJ
END IF !KK
END IF !II

 END DO !II
END DO !KK

END IF !EFF_EXP

END IF !WIDTH_LC


write(999972,202) REAL(ZZ), TOTAL_MELT_LC, Temp_Erupt_Avg, Erupt_Avg_MF

!END IF
!END DO

END IF !Eruption Volume

END IF !EXCLUSION OF INTRUSION_TIME

END IF !FREQUENCY_ERUPT_CHECK




!-------- END Erupt  

! formats used in this routine
200 FORMAT(I8)
202 FORMAT(4F40.14)
300 FORMAT(1F40.15)
END SUBROUTINE eruption
