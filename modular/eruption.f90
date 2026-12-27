!----------------------------------------------------------------------------!
! eruption: Eruption check and melt removal
! Moved verbatim from Sisters_BIN_2.f90 lines 3110-3488 (commit 3a8d90d).
!----------------------------------------------------------------------------!
SUBROUTINE eruption
USE run
USE melt_curve, ONLY: mc_temp,mc_frac,mc_cp,mc_dlat,mc_lavg,mc_rho   ! table melting curves; MELTS cp and latent heat (2026-12-19)
USE utilities
IMPLICIT NONE
INTEGER::ER_M,ER_NF,ER_NR,ER_NS,ER_T,ER_C,ER_LIST(BASE_Y),ER_SRCX(BASE_X)   ! (2026-12-18) eruption room
DOUBLE PRECISION::ER_DR,ER_DF,ER_DS
LOGICAL::ER_FLAG(BASE_Y),ER_FLAG2(BASE_Y)
INTEGER::ED_I1,ED_I2,ED_K1,ED_K2,ED_N,ED_JG   ! (2026-12-18) effusive deposit
DOUBLE PRECISION::ED_H
LOGICAL::CH_ANY_L,CH_CAL_L   ! (2026-12-21) CHAMBER_MODE 1: some eruption, some caldera this step
LOGICAL::ER_CHK,ER_SKIP   ! (2026-12-24) old rule: a check is due this step; the intrusion-step skip applies
INTEGER::ER_CMODE
!-------9_8_23-------------------------------!
!Region of code for eruption ----------------!

!Determine whether to tranport melt

DZ=(WIDTHZ/REAL(BASE_Z))
DY=(HEIGHT/REAL(BASE_Y))
DX=(WIDTH/REAL(BASE_X))
TOTAL_MELT_LC=0.0

!(2026-12-21) CHAMBER_MODE 1: bodies with an overpressure budget decide every step (chamber.f90); the closure is the
!same, per column for ordinary eruptions and as a roof block (COLLAPSE_MODE 1) when one is caldera-forming
IF (CHAMBER_MODE==1) THEN
 ERUPT_DIKE_MELT=0.0; ERUPT_CROCK_MELT=0.0; ERUPT_CELLS=0.0; ERUPT_REMOVED_MELT=0.0; ERUPT_REMOVED_HEAT=0.0
 ERUPT_MELT_ENTHALPY=0.0; ERUPT_NREMOVED=0.0
 CALL chamber_step(CH_ANY_L,CH_CAL_L)
 IF (CH_ANY_L .AND. ERUPT_CLOSE) THEN
  ER_CMODE=COLLAPSE_MODE
  IF (.NOT. CH_CAL_L) COLLAPSE_MODE=0
  CALL erupt_closure
  COLLAPSE_MODE=ER_CMODE
 END IF
 ERUPT_MARK=.FALSE.
 IF (CH_ANY_L) THEN
  write(999973,'(I10,9ES16.7)') ZZ,ERUPT_REMOVED_MELT,ERUPT_DIKE_MELT,ERUPT_CROCK_MELT,ERUPT_CELLS,ERUPT_REMOVED_MELT, &
     ERUPT_REMOVED_HEAT,ERUPT_NREMOVED,MAXVAL(ERUPT_SHIFT),ERUPT_MELT_ENTHALPY
  write(999970,200) ZZ
  write(999971,300) ERUPT_REMOVED_MELT
 END IF
 RETURN
END IF

!(2026-12-24) Check timing (ERUPT_CHECK_MODE, run_mod.f90). 0: every FREQUENCY_ERUPT_CHECK steps, as before.
!1: random, probability 1/FREQUENCY_ERUPT_CHECK per step (mean interval FREQUENCY_ERUPT_CHECK steps; an external
!trigger arriving at random); a draw that lands on a skipped step is kept pending to the next allowed step, so the
!rate is exact. The draw is made every step whatever happens, so the check sequence does not depend on the run.
ER_SKIP=.NOT.((ZZ .NE. INTRUSION_TIME .and. ZZ .NE. INTRUSION_TIME-1) .OR. FREQUENCY<=2)
IF (ERUPT_CHECK_MODE==1) THEN
 ERUPT_RSTATE=MOD(16807_8*ERUPT_RSTATE,2147483647_8)            ! Park-Miller, its own state (ran2 left alone)
 IF (REAL(ERUPT_RSTATE,8)/2147483647.0D0<1.0D0/REAL(FREQUENCY_ERUPT_CHECK,8)) ERUPT_CHK_PEND=.TRUE.
 ER_CHK=ERUPT_CHK_PEND
 IF (ER_CHK .AND. .NOT.ER_SKIP) ERUPT_CHK_PEND=.FALSE.
ELSE
 ER_CHK=(mod(ZZ,INT(FREQUENCY_ERUPT_CHECK))==0)
END IF

!IF (mod(ZZ,INT(FREQUENCY_ERUPT_CHECK))==0) THEN
IF (ER_CHK) THEN

!(2026-12-24) The check is skipped on a step with an intrusion. With a mean interval of 2 steps or less
!(FREQUENCY<=2) nearly every step has a sill, so the check never ran; the skip now applies only for FREQUENCY>2
!(the cube suite, FREQUENCY 10-30, is unchanged). Original line:
!IF (ZZ .NE. INTRUSION_TIME .and. ZZ .NE. INTRUSION_TIME-1) THEN
!IF ((ZZ .NE. INTRUSION_TIME .and. ZZ .NE. INTRUSION_TIME-1) .OR. FREQUENCY<=2) THEN
IF (.NOT.ER_SKIP) THEN

write(999870,200) ZZ
ERUPT_DIKE_MELT=0.0
ERUPT_CROCK_MELT=0.0
ERUPT_CELLS=0.0
ERUPT_REMOVED_MELT=0.0
ERUPT_REMOVED_HEAT=0.0
ERUPT_MELT_ENTHALPY=0.0

!(2026-12-27) loop bounds kept in the domain (as collapse_block's): with InjectZone(Z) as wide as the domain the
!range began at 0, outside the arrays (found with bounds checking; the closure then moved cells outside the grid)
DO I=MAX(1,INT((BASE_X/2)-InjectZone/2)),MIN(BASE_X,INT((BASE_X/2)+InjectZone/2))
 DO J=MAX(1,MINVAL(JMOHO)+INT(HT_MOHO_ERUPT/DY)),MAXVAL(JSRF)-INT(2000.0/DY)  !Avoiding erupting material in the upper 2 km (needed for effusive cases)
!Currently upper 10 km above moho
  DO K=MAX(1,INT((BASE_Z/2)-InjectZoneZ/2)),MIN(BASE_Z,INT((BASE_Z/2)+InjectZoneZ/2))
!(2026-12-18) window of this column: from HT_MOHO_ERUPT above its Moho (layer reference row JSURF-JLOFF) to 2 km
!below its own ground (topography; the loop bounds above cover all columns)
IF (J<JMOHO(I,K)+INT(HT_MOHO_ERUPT/DY) .OR. J>JSRF(I,K)-INT(2000.0/DY)) CYCLE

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

!(2026-12-27) loop bounds kept in the domain (as collapse_block's): with InjectZone(Z) as wide as the domain the
!range began at 0, outside the arrays (found with bounds checking; the closure then moved cells outside the grid)
DO I=MAX(1,INT((BASE_X/2)-InjectZone/2)),MIN(BASE_X,INT((BASE_X/2)+InjectZone/2))
 DO J=MAX(1,MINVAL(JMOHO)+INT(HT_MOHO_ERUPT/DY)),MAXVAL(JSRF)
!Currently upper 10 km above moho
  DO K=MAX(1,INT((BASE_Z/2)-InjectZoneZ/2)),MIN(BASE_Z,INT((BASE_Z/2)+InjectZoneZ/2))
!(2026-12-18, step 6) the same window as the trigger above: not the upper 2 km (the removal ran to the ground, so
!melt in the upper 2 km, such as a fresh effusive deposit, was erupted although it never triggered)
IF (J<JMOHO(I,K)+INT(HT_MOHO_ERUPT/DY) .OR. J>JSRF(I,K)-INT(2000.0/DY)) CYCLE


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
IF (MELT_LINEAR==0) ERUPT_RESIDUAL_TEMP=mc_temp(MaterialSwitch(I,J,K),PRESSURE_2,CRITICAL_MELT-.1)   ! table curve at this pressure (2026-12-19)


!Melt and heat removed from this cell (sensible to the residual temperature, latent to the residual melt fraction)
ERUPT_CELLS=ERUPT_CELLS+1.0
ERUPT_DF=MeltFracDikeN1(I,J,K)-(CRITICAL_MELT-.1)
Delta_Temp_Erupt_Sum=Delta_Temp_Erupt_Sum+ERUPT_DF*newA(I,J,K)   ! melt-weighted (2026-12-18)
Delta_Temp_Counter=Delta_Temp_Counter+ERUPT_DF
!Melt removed: the part above the residual melt fraction, (f-fres) of the cell; the other 1-(f-fres)
!stays as residue at fres (2026-12-15: was (f-fres)/(1-fres), which left nothing of a fully molten cell)
ERUPT_REMOVED_MELT=ERUPT_REMOVED_MELT+ERUPT_DF*DX*DY*DZ
ERUPT_REMOVED_HEAT=ERUPT_REMOVED_HEAT+density(I,J,K)*DX*DY*DZ*(cp(I,J,K)*(newA(I,J,K)-ERUPT_RESIDUAL_TEMP)&
   +mc_dlat(MaterialSwitch(I,J,K),PRESSURE_2,MeltFracDikeN1(I,J,K),CRITICAL_MELT-.1,Latentdike))   ! (2026-12-19) MELTS latent heat
!thermal energy carried out by the erupted melt, relative to 0 C, same basis as INTRUSION_ENERGY (2026-12-15)
ERUPT_MELT_ENTHALPY=ERUPT_MELT_ENTHALPY+mc_rho(MaterialSwitch(I,J,K),PRESSURE_2,1.0D0,rho_melt_basalt)*ERUPT_DF*DX*DY*DZ*(mc_cp(MaterialSwitch(I,J,K),PRESSURE_2,1.0D0,newA(I,J,K), &
   cp_melt_basalt)*newA(I,J,K)+mc_lavg(MaterialSwitch(I,J,K),PRESSURE_2,MeltFracDikeN1(I,J,K),CRITICAL_MELT-.1,Latentdike))
IF (ERUPT_CLOSE) THEN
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
IF (MELT_LINEAR==0) ERUPT_RESIDUAL_TEMP=mc_temp(11,PRESSURE_2,CRITICAL_MELT-.1)   ! table curve at this pressure (2026-12-19)

!Delta Temp (2026-12-18: now the melt-weighted temperature of all erupted cells, accumulated below where
!ERUPT_DF is set in each branch; this was Delta_Temp_Erupt_Sum=newA-ERUPT_RESIDUAL_TEMP, the last sill cell
!only, and counted sill cells only, so an eruption of mush or crust alone gave Temp_Erupt_Avg=0/0=NaN)


!Melt and heat removed from this cell (sensible to the residual temperature, latent to the residual melt fraction)
ERUPT_CELLS=ERUPT_CELLS+1.0
ERUPT_DF=MeltFracCrockN1(I,J,K)-(CRITICAL_MELT-.1)
Delta_Temp_Erupt_Sum=Delta_Temp_Erupt_Sum+ERUPT_DF*newA(I,J,K)   ! melt-weighted (2026-12-18)
Delta_Temp_Counter=Delta_Temp_Counter+ERUPT_DF
!Melt removed: the part above the residual melt fraction, (f-fres) of the cell; the other 1-(f-fres)
!stays as residue at fres (2026-12-15: was (f-fres)/(1-fres), which left nothing of a fully molten cell)
ERUPT_REMOVED_MELT=ERUPT_REMOVED_MELT+ERUPT_DF*DX*DY*DZ
ERUPT_REMOVED_HEAT=ERUPT_REMOVED_HEAT+density(I,J,K)*DX*DY*DZ*(cp(I,J,K)*(newA(I,J,K)-ERUPT_RESIDUAL_TEMP)&
   +mc_dlat(MaterialSwitch(I,J,K),PRESSURE_2,MeltFracCrockN1(I,J,K),CRITICAL_MELT-.1,LatentCrock))   ! (2026-12-19) MELTS latent heat
ERUPT_MELT_ENTHALPY=ERUPT_MELT_ENTHALPY+mc_rho(MaterialSwitch(I,J,K),PRESSURE_2,1.0D0,rho_melt_basalt)*ERUPT_DF*DX*DY*DZ*(mc_cp(MaterialSwitch(I,J,K),PRESSURE_2,1.0D0,newA(I,J,K), &
   cp_melt_basalt)*newA(I,J,K)+mc_lavg(MaterialSwitch(I,J,K),PRESSURE_2,MeltFracCrockN1(I,J,K),CRITICAL_MELT-.1,LatentCrock))
IF (ERUPT_CLOSE) THEN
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
IF (MELT_LINEAR==0) ERUPT_RESIDUAL_TEMP=mc_temp(MaterialSwitch(I,J,K),PRESSURE_2,CRITICAL_MELT-.1)   ! table curve at this pressure (2026-12-19)
ERUPT_CELLS=ERUPT_CELLS+1.0
ERUPT_DF=MeltFracCrockN1(I,J,K)-(CRITICAL_MELT-.1)
Delta_Temp_Erupt_Sum=Delta_Temp_Erupt_Sum+ERUPT_DF*newA(I,J,K)   ! melt-weighted (2026-12-18)
Delta_Temp_Counter=Delta_Temp_Counter+ERUPT_DF
!Melt removed: the part above the residual melt fraction, (f-fres) of the cell; the other 1-(f-fres)
!stays as residue at fres (2026-12-15: was (f-fres)/(1-fres), which left nothing of a fully molten cell)
ERUPT_REMOVED_MELT=ERUPT_REMOVED_MELT+ERUPT_DF*DX*DY*DZ
ERUPT_REMOVED_HEAT=ERUPT_REMOVED_HEAT+density(I,J,K)*DX*DY*DZ*(cp(I,J,K)*(newA(I,J,K)-ERUPT_RESIDUAL_TEMP)&
   +mc_dlat(MaterialSwitch(I,J,K),PRESSURE_2,MeltFracCrockN1(I,J,K),CRITICAL_MELT-.1,LatentCrock))   ! (2026-12-19) MELTS latent heat
ERUPT_MELT_ENTHALPY=ERUPT_MELT_ENTHALPY+mc_rho(MaterialSwitch(I,J,K),PRESSURE_2,1.0D0,rho_melt_basalt)*ERUPT_DF*DX*DY*DZ*(mc_cp(MaterialSwitch(I,J,K),PRESSURE_2,1.0D0,newA(I,J,K), &
   cp_melt_basalt)*newA(I,J,K)+mc_lavg(MaterialSwitch(I,J,K),PRESSURE_2,MeltFracCrockN1(I,J,K),CRITICAL_MELT-.1,LatentCrock))
IF (ERUPT_CLOSE) THEN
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

!(2026-12-18) melt-weighted mean temperature of the erupted cells (was ERUPT_RESIDUAL_TEMP+sum/count)
IF (Delta_Temp_Counter>0.0) THEN
 Temp_Erupt_Avg=Delta_Temp_Erupt_Sum/Delta_Temp_Counter
ELSE
 Temp_Erupt_Avg=ERUPT_RESIDUAL_TEMP
END IF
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
!(2026-12-19) MELT_LINEAR=0: melt fraction of the erupted mush (material 11) at its temperature, from the table
!curve at the ground (lowest pressure column), where the deposit is placed
IF (MELT_LINEAR==0) Erupt_Avg_MF=mc_frac(11,0.0D0,Temp_Erupt_Avg)

!END IF

!write(999871,300) TOTAL_MELT_LC

  IF (TOTAL_MELT_LC>MIN_ERUPT_VOLUME) THEN
write(999970,200) ZZ
!Compaction after the eruption (added 2026-12-14). Each column of the eruption zone accumulates the
!thickness of melt removed (ERUPT_COLLAPSE); each whole cell of it removes one erupted cell from the column.
!(2026-12-18, step 6) The cells are closed by the INPUT weights ERUPT_ROOM (accommodation.f90):
! floor up  (the old ERUPT_COMPACTION=1): the lowest erupted cells go and the column below moves up, the bottom
!           row refilling the base;
! roof down (the old ERUPT_COMPACTION=2, now the default): the highest erupted cells go and the column above
!           moves down, the top row refilling (air: the ground subsides);
! sides in: erupted cells between those go and their x-row closes inward from both sides toward the domain
!           center, the x boundary cells refilling the edges; a row with air anywhere is closed from the roof.
!Each removed cell takes the share furthest behind its weight in that column (whole run), so zero-weight
!shares are never used and every column follows the weights to within one cell.
!ERUPT_SHIFT keeps each column's total (m) of cells removed.
CALL erupt_closure   ! (2026-12-21) the closure below, now a contained routine (also used by CHAMBER_MODE 1)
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

!(2026-12-18, step 6) effusive eruptions always place their deposit (SILL_P2 is at least PDIKE+1 below); before,
!an eruption with WIDTH_LC<=DX placed nothing and its volume was lost
IF (WIDTH_LC>DX .OR. EFF_EXP==1) THEN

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
!(2026-12-18, step 6) Effusive deposit: the erupted melt volume (ERUPT_REMOVED_MELT) is added on top of the
!ground of each column of the footprint (I-randomX+1..I+randomX, K-randomZ+1..K+randomZ, inside the grid), the
!same thickness in each (a fraction of a cell is carried to the next eruption in DEP_ACC), as material 11 at the
!eruption temperature and melt fraction. It builds topography into the air; cells that would pass the top of the
!grid are counted in EROOM_DEP_LOST. (Before: SILL_WIDTH rows just below the ground were overwritten.)
!At least one cell each side of the vent: with a dike narrower than a cell, PDIKE=0 and the draw can give
!randomX=0, an empty footprint (I+1..I)
ED_I1=MAX(2,I-MAX(1,randomX)+1)
ED_I2=MIN(BASE_X,I+MAX(1,randomX))
ED_K1=MAX(2,K-MAX(1,randomZ)+1)
ED_K2=MIN(BASE_Z,K+MAX(1,randomZ))
IF (ED_I1<=ED_I2 .AND. ED_K1<=ED_K2) THEN
ED_H=ERUPT_REMOVED_MELT/(REAL((ED_I2-ED_I1+1)*(ED_K2-ED_K1+1))*deltaX*deltaY*deltaZ)   ! cells per column
DO KK=ED_K1,ED_K2
DO II=ED_I1,ED_I2
 DEP_ACC(II,KK)=DEP_ACC(II,KK)+ED_H
 ED_N=INT(DEP_ACC(II,KK)+1.0D-9)
 DEP_ACC(II,KK)=DEP_ACC(II,KK)-REAL(ED_N)
 ED_JG=1                                   ! current ground of the column (after any roof-down closure)
 DO JJ=BASE_Y,1,-1
  IF (MaterialSwitch(II,JJ,KK)/=AIR_MAT) THEN
   ED_JG=JJ
   EXIT
  END IF
 END DO
 IF (ED_JG+ED_N>BASE_Y) THEN
  EROOM_DEP_LOST=EROOM_DEP_LOST+ED_JG+ED_N-BASE_Y
  ED_N=BASE_Y-ED_JG
 END IF
 DO JJ=ED_JG+1,ED_JG+ED_N
   MaterialSwitch(II,JJ,KK)=11
   oldA(II,JJ,KK)=Temp_Erupt_Avg
   newA(II,JJ,KK)=Temp_Erupt_Avg
   Temp(II,JJ,KK)=Temp_Erupt_Avg
   MAXTEMP(II,JJ,KK)=Temp_Erupt_Avg
   MeltFracCrockN1(II,JJ,KK)=Erupt_Avg_MF
   MeltFracCrockN2(II,JJ,KK)=Erupt_Avg_MF
   MeltFracCrockN3(II,JJ,KK)=Erupt_Avg_MF
   MeltFracDikeN1(II,JJ,KK)=0.0
   MeltFracDikeN2(II,JJ,KK)=0.0
   MeltFracDikeN3(II,JJ,KK)=0.0
   S_VOLUME=S_VOLUME+deltaX*deltaY*deltaZ
 END DO
 EROOM_DEP_MAP(II,KK)=EROOM_DEP_MAP(II,KK)+ED_N
END DO
END DO
END IF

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
CONTAINS
!----------------------------------------------------------------------------!
! erupt_closure (2026-12-21): close the erupted cells (ERUPT_MARK, ERUPT_COLLAPSE) by the ERUPT_ROOM weights; moved
! verbatim from the body of eruption so that chamber.f90 eruptions use the same closure
!----------------------------------------------------------------------------!
SUBROUTINE erupt_closure
IF (ERUPT_CLOSE) THEN
ERUPT_NREMOVED=0.0
IF (COLLAPSE_MODE==1) CALL collapse_block   ! (2026-12-20) the roof subsides as one block
!(2026-12-27) loop bounds kept in the domain (as collapse_block's): with InjectZone(Z) as wide as the domain the
!range began at 0, outside the arrays (found with bounds checking; the closure then moved cells outside the grid)
DO ICMP=MAX(1,INT((BASE_X/2)-InjectZone/2)),MIN(BASE_X,INT((BASE_X/2)+InjectZone/2))
 DO KCMP=MAX(1,INT((BASE_Z/2)-InjectZoneZ/2)),MIN(BASE_Z,INT((BASE_Z/2)+InjectZoneZ/2))
  NCMP=INT(ERUPT_COLLAPSE(ICMP,KCMP)/DY)
  ER_FLAG=.FALSE.
  IF (NCMP>0) THEN
   ER_M=0                                   ! erupted cells of the column, bottom to top
   DO JCMP=1,BASE_Y
    IF (ERUPT_MARK(ICMP,JCMP,KCMP)) THEN
     ER_M=ER_M+1
     ER_LIST(ER_M)=JCMP
    END IF
   END DO
   JDEL=MIN(NCMP,ER_M)
   ER_NF=0
   ER_NR=0
   ER_NS=0
   DO JCMP=1,JDEL                           ! share of each removed cell: the one furthest behind its weight
    ER_T=EROOM_F_MAP(ICMP,KCMP)+EROOM_R_MAP(ICMP,KCMP)+EROOM_S_MAP(ICMP,KCMP)+ER_NF+ER_NR+ER_NS+1
    ER_DR=EROOM_ROOF*REAL(ER_T)-REAL(EROOM_R_MAP(ICMP,KCMP)+ER_NR)
    ER_DF=EROOM_FLOOR*REAL(ER_T)-REAL(EROOM_F_MAP(ICMP,KCMP)+ER_NF)
    ER_DS=EROOM_SIDE*REAL(ER_T)-REAL(EROOM_S_MAP(ICMP,KCMP)+ER_NS)
    IF (ER_DR>=ER_DF .AND. ER_DR>=ER_DS) THEN
     ER_NR=ER_NR+1
    ELSE IF (ER_DF>=ER_DS) THEN
     ER_NF=ER_NF+1
    ELSE
     ER_NS=ER_NS+1
    END IF
   END DO
   !floor: the lowest ER_NF erupted cells; roof: the highest ER_NR; sides: the ER_NS above the floor cells
   CMP_DEL=.FALSE.
   DO JCMP=1,ER_NF
    CMP_DEL(ER_LIST(JCMP))=.TRUE.
   END DO
   DO JCMP=ER_M-ER_NR+1,ER_M
    CMP_DEL(ER_LIST(JCMP))=.TRUE.
   END DO
   DO JCMP=ER_NF+1,ER_NF+ER_NS
    ER_FLAG(ER_LIST(JCMP))=.TRUE.
   END DO
   ERUPT_COLLAPSE(ICMP,KCMP)=ERUPT_COLLAPSE(ICMP,KCMP)-REAL(JDEL)*DY
   ERUPT_SHIFT(ICMP,KCMP)=ERUPT_SHIFT(ICMP,KCMP)+REAL(JDEL)*DY
   ERUPT_NREMOVED=ERUPT_NREMOVED+REAL(JDEL)
   EROOM_F_MAP(ICMP,KCMP)=EROOM_F_MAP(ICMP,KCMP)+ER_NF
   EROOM_R_MAP(ICMP,KCMP)=EROOM_R_MAP(ICMP,KCMP)+ER_NR
   EROOM_S_MAP(ICMP,KCMP)=EROOM_S_MAP(ICMP,KCMP)+ER_NS
   !floor and roof together: ER_NF copies of the bottom row, the kept rows in order, ER_NR copies of the top row
   IF (ER_NF+ER_NR>0) THEN
    JSRC=0
    DO JCMP=1,ER_NF
     JSRC=JSRC+1
     CMP_SRC(JSRC)=1
    END DO
    DO JCMP=1,BASE_Y
     IF (.NOT. CMP_DEL(JCMP)) THEN
      JSRC=JSRC+1
      CMP_SRC(JSRC)=JCMP
     END IF
    END DO
    DO JCMP=JSRC+1,BASE_Y
     CMP_SRC(JCMP)=BASE_Y
    END DO
    CALL shift_column(ICMP,KCMP,CMP_SRC)   ! the same arrays as before, now in shift.f90 (2026-12-18)
    ER_FLAG2=ER_FLAG
    DO JCMP=1,BASE_Y
     ER_FLAG(JCMP)=ER_FLAG2(CMP_SRC(JCMP))   ! side cells move with the column (refilled rows are never side cells)
    END DO
   END IF
  END IF
  ERUPT_MARK(ICMP,:,KCMP)=ER_FLAG          ! from here on: the cells to close sideways
 END DO
END DO
!sides in: each x-row closes inward toward the domain center over its side cells. Rows are done from the top
!down and their marks cleared, so a roof closure (air in the row) only moves rows already done.
IF (EROOM_SIDE>0.0) THEN
!(2026-12-27) loop bounds kept in the domain (as collapse_block's): with InjectZone(Z) as wide as the domain the
!range began at 0, outside the arrays (found with bounds checking; the closure then moved cells outside the grid)
DO KCMP=MAX(1,INT((BASE_Z/2)-InjectZoneZ/2)),MIN(BASE_Z,INT((BASE_Z/2)+InjectZoneZ/2))
 DO JCMP=BASE_Y,1,-1
  IF (.NOT. ANY(ERUPT_MARK(:,JCMP,KCMP))) CYCLE
  IF (ANY(MaterialSwitch(:,JCMP,KCMP)==AIR_MAT)) THEN
   !air in the row: close these cells from the roof instead (column above moves down one row)
   DO ICMP=1,BASE_X
    IF (.NOT. ERUPT_MARK(ICMP,JCMP,KCMP)) CYCLE
    DO JSRC=1,BASE_Y
     CMP_SRC(JSRC)=JSRC
    END DO
    DO JSRC=JCMP,BASE_Y-1
     CMP_SRC(JSRC)=JSRC+1
    END DO
    CMP_SRC(BASE_Y)=BASE_Y
    CALL shift_column(ICMP,KCMP,CMP_SRC)
    EROOM_S_MAP(ICMP,KCMP)=EROOM_S_MAP(ICMP,KCMP)-1
    EROOM_R_MAP(ICMP,KCMP)=EROOM_R_MAP(ICMP,KCMP)+1
    EROOM_SIDE_LOST=EROOM_SIDE_LOST+1
   END DO
   ERUPT_MARK(:,JCMP,KCMP)=.FALSE.
   CYCLE
  END IF
  ER_C=BASE_X/2
  JSRC=0                                    ! west half: edge copies, then the kept cells, ending at ER_C
  DO ICMP=1,ER_C
   IF (ERUPT_MARK(ICMP,JCMP,KCMP)) THEN
    JSRC=JSRC+1
    ER_SRCX(JSRC)=1
   END IF
  END DO
  DO ICMP=1,ER_C
   IF (.NOT. ERUPT_MARK(ICMP,JCMP,KCMP)) THEN
    JSRC=JSRC+1
    ER_SRCX(JSRC)=ICMP
   END IF
  END DO
  DO ICMP=ER_C+1,BASE_X                     ! east half: the kept cells from ER_C+1, then edge copies
   IF (.NOT. ERUPT_MARK(ICMP,JCMP,KCMP)) THEN
    JSRC=JSRC+1
    ER_SRCX(JSRC)=ICMP
   END IF
  END DO
  DO ICMP=JSRC+1,BASE_X
   ER_SRCX(ICMP)=BASE_X
  END DO
  CALL shift_row(JCMP,KCMP,ER_SRCX)
  ERUPT_MARK(:,JCMP,KCMP)=.FALSE.
 END DO
END DO
END IF
ERUPT_MARK=.FALSE.
END IF
END SUBROUTINE erupt_closure
END SUBROUTINE eruption



!----------------------------------------------------------------------------!
! collapse_block (added 2026-12-20; COLLAPSE_MODE 1, the default): the roof over an erupting chamber subsides as one
! block, so the caldera floor stays level instead of following the melt erupted from each column (which left spires
! of hundreds of meters to kilometers over columns that erupted little).
!  - block: the columns of the eruption zone with erupted cells in this eruption or that have collapsed before
!    (ERUPT_SHIFT > 0: the caldera, bounded by its ring fault, subsides as a whole in every later eruption), plus zone
!    columns with at least 3 of their 4 x-z neighbors in it (two passes: holes in the footprint close);
!  - the collapse owed by the block's columns (ERUPT_COLLAPSE, m: this eruption's melt and their earlier remainders)
!    is pooled and shared equally among them, so the total is unchanged (columns outside the block keep theirs: their
!    remainders, under one cell each, would otherwise pile onto a small block);
!  - a block column owed more whole cells than it has erupted cells closes the rest at the chamber's mean erupted
!    level (marked as erupted, from that row down; never air or mantle): the void spreads sideways through the
!    chamber, a cell there goes and the column above moves down with the block. Sediment cells are never marked.
! The closure that follows (roof down, floor up, sides in) is unchanged.
!----------------------------------------------------------------------------!
SUBROUTINE collapse_block
USE run
IMPLICIT NONE
INTEGER::cI,cK,cJ,c_i1,c_i2,c_k1,c_k2,c_nb,c_pass,c_nn,c_need,c_have,c_jm,c_n
LOGICAL::c_b(BASE_X,BASE_Z),c_add(BASE_X,BASE_Z)
DOUBLE PRECISION::c_pool,c_js
c_i1=MAX(1,INT((BASE_X/2)-InjectZone/2)); c_i2=MIN(BASE_X,INT((BASE_X/2)+InjectZone/2))   ! the closure loop's bounds
c_k1=MAX(1,INT((BASE_Z/2)-InjectZoneZ/2)); c_k2=MIN(BASE_Z,INT((BASE_Z/2)+InjectZoneZ/2))
c_b=.FALSE.; c_nb=0; c_js=0.0; c_n=0
DO cK=c_k1,c_k2
 DO cI=c_i1,c_i2
  IF (ERUPT_SHIFT(cI,cK)>0.0) c_b(cI,cK)=.TRUE.
  DO cJ=1,BASE_Y
   IF (ERUPT_MARK(cI,cJ,cK)) THEN
    c_b(cI,cK)=.TRUE.; c_js=c_js+REAL(cJ); c_n=c_n+1
   END IF
  END DO
 END DO
END DO
IF (c_n==0) RETURN
c_jm=NINT(c_js/REAL(c_n))
DO c_pass=1,2
 c_add=.FALSE.
 DO cK=c_k1,c_k2
  DO cI=c_i1,c_i2
   IF (c_b(cI,cK)) CYCLE
   c_nn=0
   IF (cI>1) THEN
    IF (c_b(cI-1,cK)) c_nn=c_nn+1
   END IF
   IF (cI<BASE_X) THEN
    IF (c_b(cI+1,cK)) c_nn=c_nn+1
   END IF
   IF (cK>1) THEN
    IF (c_b(cI,cK-1)) c_nn=c_nn+1
   END IF
   IF (cK<BASE_Z) THEN
    IF (c_b(cI,cK+1)) c_nn=c_nn+1
   END IF
   IF (c_nn>=3) c_add(cI,cK)=.TRUE.
  END DO
 END DO
 c_b=c_b .OR. c_add
END DO
c_pool=0.0; c_nb=0
DO cK=c_k1,c_k2
 DO cI=c_i1,c_i2
  IF (.NOT. c_b(cI,cK)) CYCLE
  c_pool=c_pool+ERUPT_COLLAPSE(cI,cK)
  c_nb=c_nb+1
 END DO
END DO
DO cK=c_k1,c_k2
 DO cI=c_i1,c_i2
  IF (.NOT. c_b(cI,cK)) CYCLE
  ERUPT_COLLAPSE(cI,cK)=c_pool/REAL(c_nb)
  c_need=INT(ERUPT_COLLAPSE(cI,cK)/DY)
  c_have=0
  DO cJ=1,BASE_Y
   IF (ERUPT_MARK(cI,cJ,cK)) c_have=c_have+1
  END DO
  cJ=MIN(c_jm,JSRF(cI,cK))
  DO WHILE (c_have<c_need .AND. cJ>JMOHO(cI,cK))
   IF (.NOT. ERUPT_MARK(cI,cJ,cK) .AND. MaterialSwitch(cI,cJ,cK)/=AIR_MAT .AND. MaterialSwitch(cI,cJ,cK)/=MANTLE_MAT &
       .AND. SEDMARK(cI,cJ,cK)/=1) THEN
    ERUPT_MARK(cI,cJ,cK)=.TRUE.
    c_have=c_have+1
   END IF
   cJ=cJ-1
  END DO
 END DO
END DO
END SUBROUTINE collapse_block
