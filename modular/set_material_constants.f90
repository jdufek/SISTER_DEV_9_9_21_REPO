!----------------------------------------------------------------------------!
! set_material_constants: Thermal constants, grid spacing and melting-curve parameters
! Moved verbatim from Sisters_BIN_2.f90 lines 1394-1620 (commit 3a8d90d).
!----------------------------------------------------------------------------!
SUBROUTINE set_material_constants
USE run
IMPLICIT NONE
!Initialize threshhold for change detection
TotalMelt11Record=0.0
ChangeThreshhold=0.0


S_VOLUME=0.0
M_VOLUME=0.0

FLUX=0.0

!NEW 8_9_21

IF (RANDOM_RUN .eqv. .TRUE.) THEN
CALL RANDOM_SEED
CALL RANDOM_NUMBER(R2)
END IF

write(100001,*) 'R2 2:',R2

!JJ1 - for static tests
!R2=.5

random_seed1=random_seed1-int(100.*R2)

rand1=random_seed1-43
rand2=random_seed1-11
rand3=random_seed1-23
rand4=random_seed1-54
rand5=random_seed1-23
rand6=random_seed1-rand3
rand7=random_seed1-rand1


!write(10001,*)ran2(rand1),ran2(rand2),ran2(rand3)


! dry basalt
relax=1.0
relax1=1.0
DikeWidth=10
DikeTemp=1238.0

IterationCount=0
kdike=2.2
cpdike=1100

kCrock=3.6
cpCrock=1100

kCrock2=3.0
cpCrock2=1100


!spatial configuration
deltaX=Width/REAL(BASE_X)
deltaY=Height/REAL(BASE_Y)
deltaZ=WidthZ/REAL(BASE_Z)
! (2026-12-18) DX, DY, DZ were first set in eruption, so they were 0 during set-up (the starting melt
! fraction of material 11 used 0 pressure) and in sphere runs, which never call eruption. Same values as there.
DX=(WIDTH/REAL(BASE_X))
DY=(HEIGHT/REAL(BASE_Y))
DZ=(WIDTHZ/REAL(BASE_Z))
area1=deltaX*deltaZ
area2=deltaY*deltaZ
area3=deltaX*deltaY


ratio1= (deltaX*BASE_CRUST/2.0)/((deltaX*BASE_CRUST/2.0)+(REAL(SILL_P1)*REAL(SILL_WIDTH)*deltaX*deltaY))
ratio2= (REAL(SILL_P1)*REAL(SILL_WIDTH)*deltaX*deltaY)/((deltaX*BASE_CRUST/2.0)+(REAL(SILL_P1)*REAL(SILL_WIDTH)*deltaX*deltaY))
flux1= (((REAL(SILL_P1)*REAL(SILL_WIDTH))+(((BASE_CRUST-INJECT_HEIGHT)/deltaY)*1.0))*(deltaX*deltaY))*(REAL(TIMESTEPS)&
     /(REAL(FREQUENCY)))/((REAL(TIMESTEPS)*DELTATIME/(86400.0*365.))*INJECT_WIDTH)


WRITE(1100,300) (deltaX*BASE_CRUST/2.0)/(REAL(SILL_P1)*REAL(SILL_WIDTH)*deltaX*deltaY)   !extension_thickening
WRITE(1101,300) flux1


WRITE(20001,300) ratio1*flux1
    
WRITE(20002,300) ratio2*flux1


!melting properties of both materials
Latentdike=4.0e5
LatentCrock=4.0e5


! basalt 1.5% water
FreezeDikeC=650.0
MeltDikeC=1167.0
FreezeDike=650.
MeltDike=1167.
DikeTemp=1300. !MeltDike

IF (TEMPERATURE_TABLE_2(3,20)>800.) MeltDike=TEMPERATURE_TABLE_2(3,20)
IF (TEMPERATURE_TABLE_2(3,1)>500.) FreezeDike=TEMPERATURE_TABLE_2(3,1)
IF (TEMPERATURE_TABLE_2(3,20)>800.) MeltDikeC=TEMPERATURE_TABLE_2(3,20)
IF (TEMPERATURE_TABLE_2(3,1)>500.) FreezeDikeC=TEMPERATURE_TABLE_2(3,1)
! Liquidus intrusion (2026-12-14, branch liquidus-intrusion): sills (material 2) enter at
! their liquidus, the top of the melting range the heat sweeps use for material 2 in the
! crust (MeltDikeC, from TEMPERATURE_TABLE_2), instead of the fixed 1300 C above
DikeTemp=MeltDikeC
write(1000011,*) 'DikeTemp (liquidus)',DikeTemp



!! basalt 5.6% water
!FreezeDikeC=623.0
!MeltDikeC=1393.
!FreezeDike=623.
!MeltDike=1393.



! Lower Crust- Amphibolite layer
FreezeCrock1=820.0 !2000. !820.0!825.0
MeltCrock1=1220. !1100. !4000. !1220.0

IF (TEMPERATURE_TABLE_1(3,20)>800.) MeltCrock1=TEMPERATURE_TABLE_1(3,20)
IF (TEMPERATURE_TABLE_1(3,1)>500.) FreezeCrock1=TEMPERATURE_TABLE_1(3,1)

FSLOPECROCKER1=1.0/(MeltCrock1-FreezeCrock1)

write(1000011,*) 'MeltCrock1',MeltCrock1
write(1000011,*) 'FreezeCrock1',FreezeCrock1


!FSLOPEDIKER=1.00/(1275.0-1075.0)

!Material Switch 3
MeltCrock3=1280. !1010.0
FreezeCrock3=1080. !920.0    

IF (TEMPERATURE_TABLE_3(3,20)>800.) MeltCrock3=TEMPERATURE_TABLE_3(3,20)
IF (TEMPERATURE_TABLE_3(3,1)>500.) FreezeCrock3=TEMPERATURE_TABLE_3(3,1)

write(1000011,*) 'MeltCrock3',MeltCrock3
write(1000011,*) 'FreezeCrock3',FreezeCrock3

FSLOPECROCKER3=1./(MeltCrock3-FreezeCrock3)


!Material Switch 4
MeltCrock4=1245. !1010.0
FreezeCrock4=1136. !920.0

IF (TEMPERATURE_TABLE_4(3,20)>800.) MeltCrock4=TEMPERATURE_TABLE_4(3,20)
IF (TEMPERATURE_TABLE_4(3,1)>500.) FreezeCrock4=TEMPERATURE_TABLE_4(3,1)
    
write(1000011,*) 'MeltCrock4',MeltCrock4
write(1000011,*) 'FreezeCrock4',FreezeCrock4

FSLOPECROCKER4=1./(MeltCrock4-FreezeCrock4)


!Material Switch 5
MeltCrock5=1280. !1010.0
FreezeCrock5=1080. !920.0 

IF (TEMPERATURE_TABLE_5(3,20)>800.) MeltCrock5=TEMPERATURE_TABLE_5(3,20)
IF (TEMPERATURE_TABLE_5(3,1)>500.) FreezeCrock5=TEMPERATURE_TABLE_5(3,1)
   
write(1000011,*) 'MeltCrock5',MeltCrock5
write(1000011,*) 'FreezeCrock5',FreezeCrock5

FSLOPECROCKER5=1./(MeltCrock5-FreezeCrock5)

!Material Switch 6
MeltCrock6=1175. !1280. !1010.0
FreezeCrock6=950. !1080. !920.0

IF (TEMPERATURE_TABLE_6(3,20)>800.) MeltCrock6=TEMPERATURE_TABLE_6(3,20)
IF (TEMPERATURE_TABLE_6(3,1)>500.) FreezeCrock6=TEMPERATURE_TABLE_6(3,1)
    
write(1000011,*) 'MeltCrock6',MeltCrock6
write(1000011,*) 'FreezeCrock6',FreezeCrock6

FSLOPECROCKER6=1./(MeltCrock6-FreezeCrock6)

!Material Switch 11
MeltCrock11=1152.
FreezeCrock11=760.

IF (TEMPERATURE_TABLE_11(3,20)>800.) MeltCrock11=TEMPERATURE_TABLE_11(3,20)
IF (TEMPERATURE_TABLE_11(3,1)>500.) FreezeCrock11=TEMPERATURE_TABLE_11(3,1)
II=INT(CRITICAL_MELT/.05)
IF (II<2) II=2
!This is based on 3 kbar...
ERUPT_RESIDUAL_TEMP=TEMPERATURE_TABLE_11(3,II-1) !Modify later to make '12' adaptable to critical melt fraction


write(1000011,*) 'MeltCrock11',MeltCrock11

write(1000011,*) 'FreezeCrock11',FreezeCrock11
FSLOPECROCKER11=1./(MeltCrock11-FreezeCrock11)




DO I=1,BASE_X
 DO J=1,BASE_Y
  DO K=1,BASE_Z
  MeltFracDikeN1(I,J,K)=0.0
  MeltFracDikeN2(I,J,K)=0.0
  MeltFracDikeN3(I,J,K)=0.0
  MeltFracCrockN1(I,J,K)=0.0
  MeltFracCrockN2(I,J,K)=0.0
  MeltFracCrockN3(I,J,K)=0.0
  END DO
 END DO
END DO



!T=650-700
fslopedike(1)=0.0028
DikeInterv(1)=650.
DikeMF(1)=0.0


!T=700-980
fslopedike(2)=0.000830681
DikeInterv(2)=700.
DikeMF(2)=0.142

!T=980-1100
fslopedike(3)=0.0045920635
DikeInterv(3)=980
DikeMF(3)=.411

!T=1100-1167
fslopedike(4)=0.00115169
DikeInterv(4)=1100
DikeMF(4)=.923
DikeInterv(5)=MeltDikeC
DikeMF(5)=1.0
NSEGD=4

!Sill melting curve from the MELTS table (added 2026-12-15). The curve above was fixed (an older
!basalt) and only cut to the table's solidus and liquidus, so sills jumped in melt fraction at both
!ends (felsic: 0 -> 0.17 at the solidus, 0.88 -> 1 at the liquidus). Now: piecewise linear through
!TEMPERATURE_TABLE_2(3,n) at melt fraction 0.05*n (n=1..20; pressure index 3, the pressure already
!used for the solidus and liquidus), with melt fraction 0 at T(0.05)-(T(0.10)-T(0.05)). Points less
!than 1 C above the previous one are merged (slope at most 0.05 per C). fslopedike(n) is the slope
!of segment n (DikeInterv(n),DikeMF(n)) to (DikeInterv(n+1),DikeMF(n+1)), used by the heat sweeps.
IF (TEMPERATURE_TABLE_2(3,20)>800. .and. TEMPERATURE_TABLE_2(3,1)>500.) THEN
 DikeInterv=0.0
 DikeMF=0.0
 fslopedike=0.0
 DikeInterv(1)=TEMPERATURE_TABLE_2(3,1)-MAX(TEMPERATURE_TABLE_2(3,2)-TEMPERATURE_TABLE_2(3,1),1.0)
 DikeMF(1)=0.0
 NSEGD=1
 DO ITRES=1,20
  IF (TEMPERATURE_TABLE_2(3,ITRES)>=DikeInterv(NSEGD)+1.0) THEN
   NSEGD=NSEGD+1
   DikeInterv(NSEGD)=TEMPERATURE_TABLE_2(3,ITRES)
   DikeMF(NSEGD)=0.05*REAL(ITRES)
  ELSE IF (ITRES==20) THEN
   DikeMF(NSEGD)=1.0
  END IF
 END DO
 NSEGD=NSEGD-1
 DO ITRES=1,NSEGD
  fslopedike(ITRES)=(DikeMF(ITRES+1)-DikeMF(ITRES))/(DikeInterv(ITRES+1)-DikeInterv(ITRES))
 END DO
 fslopedike(NSEGD+1)=fslopedike(NSEGD)
 FreezeDikeC=DikeInterv(1)
 MeltDikeC=DikeInterv(NSEGD+1)
 FreezeDike=FreezeDikeC
 MeltDike=MeltDikeC
 DikeTemp=MeltDikeC
END IF
write(1000011,*) 'Sill melting curve: segments',NSEGD,' solidus',FreezeDikeC,' liquidus',MeltDikeC
DO ITRES=1,NSEGD+1
 write(1000011,'(A,I3,F10.2,F8.4,ES14.5)') '  point T f slope',ITRES,DikeInterv(ITRES),DikeMF(ITRES),fslopedike(ITRES)
END DO

!Residue temperature after an eruption (added 2026-12-15): the temperature at which the solver's own
!melting curve gives the residual melt fraction CRITICAL_MELT-.1, so the residue is in equilibrium.
!(It was read from TEMPERATURE_TABLE_m at the cell's pressure, where these curves gave ~0.95 melt.)
!Sills: the inverse of the sill melting curve above at the residual melt fraction.
ERUPT_TRES_DIKE=MeltDikeC
DO ITRES=1,NSEGD
 IF (CRITICAL_MELT-.1<DikeMF(ITRES+1)) THEN
  ERUPT_TRES_DIKE=DikeInterv(ITRES)+(CRITICAL_MELT-.1-DikeMF(ITRES))/fslopedike(ITRES)
  EXIT
 END IF
END DO
!Crust and mush: straight lines between solidus and liquidus
ERUPT_TRES_CROCK=0.0
ERUPT_TRES_CROCK(1)=FreezeCrock1+(CRITICAL_MELT-.1)*(MeltCrock1-FreezeCrock1)
ERUPT_TRES_CROCK(3)=FreezeCrock3+(CRITICAL_MELT-.1)*(MeltCrock3-FreezeCrock3)
ERUPT_TRES_CROCK(4)=FreezeCrock4+(CRITICAL_MELT-.1)*(MeltCrock4-FreezeCrock4)
ERUPT_TRES_CROCK(5)=FreezeCrock5+(CRITICAL_MELT-.1)*(MeltCrock5-FreezeCrock5)
ERUPT_TRES_CROCK(6)=FreezeCrock6+(CRITICAL_MELT-.1)*(MeltCrock6-FreezeCrock6)
ERUPT_TRES_CROCK(11)=FreezeCrock11+(CRITICAL_MELT-.1)*(MeltCrock11-FreezeCrock11)
write(1000011,*) 'Eruption residue T: sill',ERUPT_TRES_DIKE,' crust 1,3-6,11',ERUPT_TRES_CROCK(1),ERUPT_TRES_CROCK(3),&
   ERUPT_TRES_CROCK(4),ERUPT_TRES_CROCK(5),ERUPT_TRES_CROCK(6),ERUPT_TRES_CROCK(11)




! formats used in this routine
300 FORMAT(1F40.15)
END SUBROUTINE set_material_constants
