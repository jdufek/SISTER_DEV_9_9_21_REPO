!----------------------------------------------------------------------------!
! intrude_dikes_sills: Random diking routine: place dikes and sills
! Moved verbatim from Sisters_BIN_2.f90 lines 2407-2793 (commit 3a8d90d).
!----------------------------------------------------------------------------!
SUBROUTINE intrude_dikes_sills
USE run
USE melt_curve, ONLY: mc_temp,mc_frac,mc_cp,mc_lavg,mc_rho   ! table melting curves; MELTS cp and latent heat (2026-12-19)
USE utilities
IMPLICIT NONE
DOUBLE PRECISION::sup_u   ! (2026-12-31) SUPPLY_FLUX
DOUBLE PRECISION::IN_TLIQ,IN_TSILL   ! mush sill and sill temperatures (2026-12-19)
INTEGER::SH_SRC(BASE_Y)   ! (2026-12-18) source row of each row, for shift_column
INTEGER::SILL_ROW_TOP,SILL_ROW_N   ! (2026-12-18) sill depth draw
INTEGER::DK_I0,DK_K0,DK_J0,DK_JTOP,DK_JCOL   ! (2026-12-18) dike start column and row, sill top row, sill row of a column
INTEGER::RM_I1,RM_I2,RM_K1,RM_K2,RM_NS,RM_NW,RM_NE,RM_M,RM_NUP,RM_NDN,RM_PLANE,RM_SB   ! (2026-12-18) sill room
INTEGER::RM_SRCX(BASE_X),RM_JLO
LOGICAL::RM_OK
INTEGER::RM_SRCZ(BASE_Z),RM_NSX,RM_NSZ,RM_NSS,RM_NSN   ! (2026-12-30) side rows along x / z; cells south / north
LOGICAL::RM_OKX,RM_OKZ
INTEGER::Icen,Kcen,Jsill,leanX,leanZ
INTEGER::FD_NZ,FD_SEED   ! (2026-12-20) feeder dike z length (cells) and its random seed
!(2026-12-25, S3) dike path (DIKE_PATH 1): column of each row, sill top row, ending, drawn depth and its form
INTEGER::DK_PI(BASE_Y),DK_PK(BASE_Y),DK_JE,DK_END,DK_RL0,DK_MODE,DK_IS,DK_KS
DOUBLE PRECISION::DK_DPT,DK_N3(3),DK_LEN
LOGICAL::DK_VENT   ! (2026-12-25) the dike path reached the ground (SILL_DEPTH_MODE 1): a vent, no sill
!(2026-12-26) mush steering (MUSH_STEER 1): DK_USEP the dike follows DK_PI, DK_PK (a stress path or a steered line)
LOGICAL::DK_USEP,MS_GO
INTEGER::MS_IS,MS_KS,MS_JT0,MS_JT,MS_EI,MS_EK,MS_NX,MS_NZ,MS_SEED,MS_NRX,MS_NRZ,MS_ID,MS_KD,MS_II,MS_KK,MS_BI,MS_BJ,MS_BK
DOUBLE PRECISION::MS_RR,MS_D2,MS_BD2,MS_FM,MS_FR
!----------------Start of random diking routine---------------------------!
!--------------------------------------------------------------------------!


IF (ZZ==1) THEN
 IF (FLAG_MUSH==1) THEN


write(124323,*) 'I',int((START_WIDTH)/(WIDTH/BASE_X)),int((START_WIDTH+INTRUSION_WIDTH)/(WIDTH/BASE_X))
write(124323,*) 'J',int((ZSURF-START_DEPTH-INTRUSION_DEPTH)/(HEIGHT/BASE_Y)),int((ZSURF-START_DEPTH)/(HEIGHT/BASE_Y))
write(124323,*) 'K',int((START_WIDTHZ)/(WIDTHZ/BASE_Z)),int((START_WIDTHZ+INTRUSION_WIDTHZ)/(WIDTHZ/BASE_Z))
write(124323,*) 'T:',INTRUSION_TEMPERATURE
write(124323,*) 'MF:',(INTRUSION_TEMPERATURE-FreezeCrock11)/(MeltCrock11-FreezeCrock11)

!Initial Temperature anomaly
IF (FLAG_TEMPCONT==1) THEN


DO I=int((START_WIDTH)/(WIDTH/BASE_X)),int((START_WIDTH+INTRUSION_WIDTH)/(WIDTH/BASE_X))
 DO J=int((ZSURF-START_DEPTH-INTRUSION_DEPTH)/(HEIGHT/BASE_Y))-JBOXOFF,int((ZSURF-START_DEPTH)/(HEIGHT/BASE_Y))-JBOXOFF   ! JBOXOFF: topography (2026-12-18)
  DO K=int((START_WIDTHZ)/(WIDTHZ/BASE_Z)),int((START_WIDTHZ+INTRUSION_WIDTHZ)/(WIDTHZ/BASE_Z))
   oldA(I,J,K)=INTRUSION_TEMPERATURE
   Temp(I,J,K)=INTRUSION_TEMPERATURE
   newA(I,J,K)=INTRUSION_TEMPERATURE
MaterialSwitch(I,J,K)=11
!Initial Estimate of melt fraction
   MeltFracCrockN1(I,J,K)=(INTRUSION_TEMPERATURE-FreezeCrock11)/(MeltCrock11-FreezeCrock11)
IF (MeltFracCrockN1(I,J,K)>1.0) MeltFracCrockN1(I,J,K)=1.0
IF (MeltFracCrockN1(I,J,K)<0.0) MeltFracCrockN1(I,J,K)=0.0
IF (MELT_LINEAR==0) MeltFracCrockN1(I,J,K)=mc_frac(11,LITHO_P(I,J,K)/1.0e8,INTRUSION_TEMPERATURE)   ! table curve (2026-12-19)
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


IF (SUPPLY_FLUX>0.0) THEN
 !(2026-12-31) SUPPLY_FLUX: the next sill 0..2 tau years after this one, whatever the time step (fastrun.f90); a sill
 !still due within this step keeps FREQUENCYADJUST=ZZ, so the DO WHILE places it in this step too. Own generator:
 !ran2 is reseeded 22 apart for each sill in a step, and those draws are correlated (short intervals cluster)
 CALL sup_rand(sup_u)
 SUP_NEXT=SUP_NEXT+2.0D0*sup_u*SUP_TAU
 FREQUENCYADJUST=MAX(ZZ,CEILING(SUP_NEXT/(DeltaTime/(86400.0D0*365.0D0))-1.0D-9))
ELSE
FREQUENCYADJUST=FREQUENCYADJUST+FREQUENCYADJUST1
END IF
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
randomL=JSURF+1-Jsill
DK_RL0=Jsill; DK_MODE=2   ! (2026-12-25) the drawn sill row, for a dike path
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
!Sill depth (changed 2026-12-18). randomL is the depth of the sill top in rows below the ground surface (row
!JSURF-randomL). It is drawn uniformly over the rows between the Moho and the surface, excluding only the top
!INJECT_HEIGHT (INPUT, "distance from surface where magma is excluded"; 0 lets sills reach the top rock row).
!The old draw, INT(crust_rows*ran2)+mantle_rows, added the number of mantle rows to every depth, so no sill
!went above that depth (10 km with 10 km of mantle) and draws below the Moho placed no sill.
!The dike loop below leaves J one row above its last row, so the sill top is row JSURF-randomL+1: randomL=1
!puts it in the top rock row (JSURF), and randomL=JSURF-(Moho row) in the row just above the Moho.
!The top of the sill top row is (randomL-1)*deltaY below the surface; it is kept at INJECT_HEIGHT or deeper.
CALL dike_start_column
SILL_ROW_TOP=CEILING(INJECT_HEIGHT/deltaY-1.0d-6)+1                ! smallest randomL (shallowest sill top)
SILL_ROW_N=JSRF(DK_I0,DK_K0)-(SILL_ROW_TOP-1)-(JMOHO(DK_I0,DK_K0)+SILL_WIDTH-1)   ! number of allowed sill-top rows (dike
!start column): the whole sill lies above the Moho (2026-12-18)
IF (SILL_ROW_N<1) THEN
 WRITE(*,*) 'intrude_dikes_sills: no crust rows between INJECT_HEIGHT and the Moho',INJECT_HEIGHT,BASE_CRUST
 STOP 1
END IF
randomL=SILL_ROW_TOP+MIN(SILL_ROW_N-1,INT(REAL(SILL_ROW_N)*ran2(random_input)))
DK_RL0=randomL; DK_MODE=1   ! (2026-12-25) the drawn depth below the local ground, for a dike path
!(2026-12-18) randomL is a depth below the local ground. Walk up the dike line from the Moho and stop at the
!first row whose depth below the ground of its own column is randomL or less, never above that ground; randomL
!then becomes JSURF+1-(that row), the form the dike loops below use. Flat surface: the same randomL.
DK_JTOP=JSURF+1-randomL
DO J=DK_J0,BASE_Y
 I=MAX(1,MIN(BASE_X,int(((REAL(J)-(Bterm))/Mterm))))
 K=MAX(1,MIN(BASE_Z,int(((REAL(J)-(BtermZ))/MtermZ))))
 IF (JSRF(I,K)+1-J<=randomL) THEN
  DK_JTOP=MIN(J,JSRF(I,K))
  EXIT
 END IF
END DO
randomL=JSURF+1-DK_JTOP

END IF !FLAG_MUSH_INTRUSION placement
IF (FLAG_MUSH_INTRUSION==1) CALL dike_start_column   ! (2026-12-18)

!(2026-12-25, S3) DIKE_PATH 1: the dike follows the stress from its start on the dike line at the Moho row DK_J0
!(st_dike_path, stress.f90) instead of the straight line; the same random numbers are drawn as before. The path
!gives the column of each dike row and the sill row (randomL); the melt capture is done along the path. With
!SILL_DEPTH_MODE 1 the sill depth comes from the path (stall, stress rotation, capture) instead of the draw.
!The default and the user's choice for now (2026-12-25) is SILL_DEPTH_MODE 0: the sill depth is the random draw in
!its region, the stress only bends the trajectory, and a dike that meets a magma body ends at that body. In the mush
!box the path starts at the Moho below the drawn center (Icen, Kcen), so with no stress it reaches the drawn sill.
DK_VENT=.FALSE.
IF (DIKE_PATH==1) THEN
 DK_IS=MAX(1,MIN(BASE_X,int(((REAL(DK_J0)-(Bterm))/Mterm))))
 DK_KS=MAX(1,MIN(BASE_Z,int(((REAL(DK_J0)-(BtermZ))/MtermZ))))
 IF (FLAG_MUSH_INTRUSION==1) THEN   ! mush box: start below the drawn sill center, so an undisturbed dike reaches it
  DK_IS=Icen; DK_KS=Kcen
  DK_J0=MAX(1,JMOHO(DK_IS,DK_KS))
 END IF
 CALL st_dike_path(DK_IS,DK_J0,DK_KS,DK_MODE,DK_RL0,DK_PI,DK_PK,DK_JE,DK_END,DK_DPT,DK_N3,DK_LEN)
 randomL=JSURF+1-DK_JE
 DK_VENT=(SILL_DEPTH_MODE==1 .AND. DK_END==1)
 WRITE(987716,'(I8,7I6,F10.1,I4,F10.3,3F8.4,3F9.3)') ZZ,DK_IS,DK_J0,DK_KS,DK_PI(DK_JE),DK_JE,DK_PK(DK_JE), &
   JSRF(DK_PI(DK_JE),DK_PK(DK_JE))-DK_JE,(REAL(JSRF(DK_PI(DK_JE),DK_PK(DK_JE))-DK_JE,8)+0.5D0)*deltaY,DK_END, &
   DK_DPT/1.0D6,DK_N3,DK_LEN/1.0D3,(DK_PI(DK_JE)-DK_IS)*deltaX/1.0D3,(DK_PK(DK_JE)-DK_KS)*deltaZ/1.0D3
 CALL FLUSH(987716)
 IF (DK_END==2) THEN   ! (2026-12-25) captured: the cell below the sill top row
  WRITE(987719,'(I8,3I6,2F9.4,I6,I3)') ZZ,DK_PI(DK_JE),DK_JE-1,DK_PK(DK_JE),MeltFracCrockN1(DK_PI(DK_JE),DK_JE-1,DK_PK(DK_JE)), &
    MeltFracDikeN1(DK_PI(DK_JE),DK_JE-1,DK_PK(DK_JE)),DK_JE,1
  CALL FLUSH(987719)
 END IF
END IF


!Check to see if the dike will intersect a pocket of high melt fraction melt, if
!so, adjust randomL


randomM=randomL

!write(997,*) 2

IF (DIKE_PATH==0) THEN   ! (2026-12-25) a dike path did the capture already
DO J=DK_J0+15,(JSURF-randomL)   ! DK_J0: Moho row of the dike's start column (2026-12-18)
 Bterm=1.0-((BASE_Y-1.0)/(basestart-baseend))*basestart
 Mterm=((BASE_Y-1.0)/(basestart-baseend))
 I=int(((REAL(J)-(Bterm))/Mterm))

 BtermZ=1.0-((BASE_Z-1.0)/(basestartZ-baseendZ))*basestartZ
 MtermZ=((BASE_Z-1.0)/(basestartZ-baseendZ))
 K=int(((REAL(J)-(BtermZ))/MtermZ))

!(2026-12-27) the straight path can leave the domain near its edges (I or K below 1 or above BASE_X, BASE_Z): it
!read cells outside the arrays (found with bounds checking; the value read could change from run to run). Kept in
!the domain, as the start column of a dike path (DIKE_PATH 1) is.
I=MAX(1,MIN(BASE_X,I))
K=MAX(1,MIN(BASE_Z,K))
IF (CAP_DMAX>0.0D0) THEN   ! (2026-12-28) CAPTURE_DEPTH: melt deeper than this is crossed
 IF ((REAL(JSRF(I,K)-J,8)+0.5D0)*deltaY>CAP_DMAX) CYCLE
END IF

!write(997,*)3,Bterm,Mterm
!write(997,*)4,I,K
!write(997,*)5,BtermZ,MtermZ


IF (MeltFracCrockN1(I,J,K)>CAPTURE_F) THEN   ! (2026-12-25) CAPTURE_F: CRITICAL_MELT unless CAPTURE_MELT is set
 randomM=JSURF-J
! write(8211,*) 2,randomM,randomL
! write(8211,*) MeltFracCrockN1(I,J,K)
 EXIT
END IF


IF (MeltFracDikeN1(I,J,K)>CAPTURE_F) THEN
 randomM=JSURF-J
 !write(8211,*)3,randomM,randomL
 !write(8211,*) MeltFracDikeN1(I,J,K)
 EXIT
END IF


END DO !J loop

IF ((JSURF-randomM)<(JSURF-randomL)) THEN
  randomL=randomM
  !write(8211,*) 4
  WRITE(987719,'(I8,3I6,2F9.4,I6,I3)') ZZ,I,J,K,MeltFracCrockN1(I,J,K),MeltFracDikeN1(I,J,K),J+1,0   ! (2026-12-25)
  CALL FLUSH(987719)
END IF
END IF !DIKE_PATH==0

!(2026-12-26) Mush steering (MUSH_STEER 1; DESIGN_stress.md 1.10). After the drawn depth and any capture, the dike
!looks for warm mush, non-air cells with melt fraction above STEER_MELT (MS_F), within the reach MS_RR of its own
!column (STEER_R, 2 km by default; with STEER_R <= 0 half the longer horizontal length of the sill it will place), in the rows from
!15 above its start (the capture rule) to the row below its sill top, and inside a 45 degree cone from its start. It
!joins the mush cell nearest its column (ties: the lower cell): the dike runs straight from its start to that column
!and the sill top goes one row above that cell (the capture placement). No mush in reach: nothing changes. With
!STEER_P < 1 a dike steers with that chance. Steering never sends a dike above its drawn (or captured) sill.
DK_USEP=(DIKE_PATH==1)
IF (MUSH_STEER==1) THEN
 !the dike line, as in the dike loop below
 Bterm=1.0-((BASE_Y-1.0)/(basestart-baseend))*basestart
 Mterm=((BASE_Y-1.0)/(basestart-baseend))
 BtermZ=1.0-((BASE_Y-1.0)/(basestartZ-baseendZ))*basestartZ
 MtermZ=((BASE_Y-1.0)/(basestartZ-baseendZ))
 MS_JT0=JSURF+1-randomL   ! sill top row without steering
 IF (DIKE_PATH==1) THEN
  MS_IS=DK_IS; MS_KS=DK_KS
  MS_EI=DK_PI(MS_JT0); MS_EK=DK_PK(MS_JT0)
 ELSE
  MS_IS=DK_I0; MS_KS=DK_K0
  MS_EI=MAX(1,MIN(BASE_X,int(((REAL(MS_JT0)-(Bterm))/Mterm))))
  MS_EK=MAX(1,MIN(BASE_Z,int(((REAL(MS_JT0)-(BtermZ))/MtermZ))))
 END IF
 !the sill's sizes, drawn as below (ran2 restarts from each negative seed: no other random number changes)
 MS_SEED=rand4-1
 MS_NX=MAX(1,NINT((DIKE_WIDTH+ran2(MS_SEED)*(SILL_LENGTH-DIKE_WIDTH))/deltaX))
 MS_SEED=rand4-2
 MS_NZ=MAX(1,NINT((DIKE_WIDTH+ran2(MS_SEED)*(SILL_LENGTH-DIKE_WIDTH))/deltaZ))
 IF (FLAG_MUSH_INTRUSION==1) THEN
  MS_NX=MIN(MS_NX,INTRUDE_I2-INTRUDE_I1+1)
  MS_NZ=MIN(MS_NZ,INTRUDE_K2-INTRUDE_K1+1)
 END IF
 MS_RR=MS_R
 IF (MS_RR<=0.0D0) MS_RR=0.5D0*MAX(REAL(MS_NX,8)*deltaX,REAL(MS_NZ,8)*deltaZ)
 MS_GO=.TRUE.
 IF (MS_P<1.0D0) THEN
  MS_SEED=-ABS(rand6)-11
  MS_GO=(ran2(MS_SEED)<MS_P)
 END IF
 MS_BD2=-1.0D0
 IF (MS_GO) THEN
  MS_NRX=INT(MS_RR/deltaX); MS_NRZ=INT(MS_RR/deltaZ)
  DO J=DK_J0+15,MS_JT0-1
   IF (DIKE_PATH==1) THEN
    MS_ID=DK_PI(J); MS_KD=DK_PK(J)
   ELSE
    MS_ID=MAX(1,MIN(BASE_X,int(((REAL(J)-(Bterm))/Mterm))))
    MS_KD=MAX(1,MIN(BASE_Z,int(((REAL(J)-(BtermZ))/MtermZ))))
   END IF
   DO MS_KK=MAX(1,MS_KD-MS_NRZ),MIN(BASE_Z,MS_KD+MS_NRZ)
    DO MS_II=MAX(1,MS_ID-MS_NRX),MIN(BASE_X,MS_ID+MS_NRX)
     MS_D2=(REAL(MS_II-MS_ID,8)*deltaX)**2+(REAL(MS_KK-MS_KD,8)*deltaZ)**2
     IF (MS_D2>MS_RR**2) CYCLE
     IF (MS_BD2>=0.0D0 .AND. MS_D2>=MS_BD2) CYCLE   ! keep the nearest; on a tie the lower row (rows go up)
     IF ((REAL(MS_II-MS_IS,8)*deltaX)**2+(REAL(MS_KK-MS_KS,8)*deltaZ)**2>(REAL(J+1-DK_J0,8)*deltaY)**2) CYCLE
     IF (MaterialSwitch(MS_II,J,MS_KK)==AIR_MAT) CYCLE
     IF (CAP_DMAX>0.0D0) THEN   ! (2026-12-28) CAPTURE_DEPTH: no steering to mush deeper than this
      IF ((REAL(JSRF(MS_II,MS_KK)-J,8)+0.5D0)*deltaY>CAP_DMAX) CYCLE
     END IF
     MS_FM=MAX(MeltFracCrockN1(MS_II,J,MS_KK),MeltFracDikeN1(MS_II,J,MS_KK))
     IF (MS_FM<=MS_F) CYCLE
     MS_BD2=MS_D2; MS_BI=MS_II; MS_BJ=J; MS_BK=MS_KK
    END DO
   END DO
  END DO
 END IF
 IF (MS_BD2>=0.0D0) THEN   ! steered: a straight dike from the start to the mush column
  MS_JT=MS_BJ+1
  DO J=DK_J0,MS_JT
   MS_FR=REAL(J-DK_J0,8)/REAL(MS_JT-DK_J0,8)
   DK_PI(J)=NINT(REAL(MS_IS,8)+MS_FR*REAL(MS_BI-MS_IS,8))
   DK_PK(J)=NINT(REAL(MS_KS,8)+MS_FR*REAL(MS_BK-MS_KS,8))
  END DO
  WRITE(987720,'(I8,9I6,2F9.4,I6,3F9.3)') ZZ,MS_IS,DK_J0,MS_KS,MS_EI,MS_EK,MS_JT0,MS_BI,MS_BJ,MS_BK, &
    MeltFracCrockN1(MS_BI,MS_BJ,MS_BK),MeltFracDikeN1(MS_BI,MS_BJ,MS_BK),MS_JT,SQRT(MS_BD2)/1.0D3, &
    SQRT((REAL(MS_BI-MS_IS,8)*deltaX)**2+(REAL(MS_BK-MS_KS,8)*deltaZ)**2)/1.0D3,MS_RR/1.0D3
  CALL FLUSH(987720)
  randomL=JSURF+1-MS_JT
  DK_USEP=.TRUE.; DK_VENT=.FALSE.
 END IF
END IF !MUSH_STEER


!write(10001,*)randomL
DIKE_LENGTH=randomL-INT((ZSURF-BASE_CRUST)/(HEIGHT/BASE_Y))
!write(10001,*)basestart,baseend,randomL,DIKE_LENGTH


INTRUSION=1

!(2026-12-20) Feeder dike (FEEDER_DIKE=1, resolved grids only, setup_intrusion_schedule): its z length is FEEDER_ZFRAC
!of the z length of this intrusion's sill (at least one cell). The sill's draw below is repeated here: ran2 restarts
!from each negative seed, so this changes no other random number.
FD_NZ=0
IF (FEEDER_ON) THEN
 FD_SEED=rand4-2
 FD_NZ=MAX(1,NINT((DIKE_WIDTH+ran2(FD_SEED)*(SILL_LENGTH-DIKE_WIDTH))/deltaZ))   ! the sill's SILL_NZ
 IF (FLAG_MUSH_INTRUSION==1) FD_NZ=MIN(FD_NZ,INTRUDE_K2-INTRUDE_K1+1)
 FD_NZ=MAX(1,NINT(FEEDER_ZFRAC*REAL(FD_NZ)))
END IF



IF (INTRUSION==1) THEN
!write(10002,*)int((ZSURF-BASE_CRUST)/REAL(HEIGHT/BASE_Y)),randomL

DO J=DK_J0,JSURF-randomL !DUFEK4_19   (DK_J0: Moho row of the dike's start column, 2026-12-18)
 Bterm=1.0-((BASE_Y-1.0)/(basestart-baseend))*basestart
 Mterm=((BASE_Y-1.0)/(basestart-baseend))
 
 I=int(((REAL(J)-(Bterm))/Mterm))

 BtermZ=1.0-((BASE_Y-1.0)/(basestartZ-baseendZ))*basestartZ
 MtermZ=((BASE_Y-1.0)/(basestartZ-baseendZ))

 K=int(((REAL(J)-(BtermZ))/MtermZ))
 IF (DK_USEP) THEN   ! (2026-12-25) the column of the dike path in this row (or steered line, 2026-12-26)
  I=DK_PI(J); K=DK_PK(J)
 END IF

!write(997,*)6,I,K

!write(10002,*)Mterm,Bterm,I,J

 IF (I==0) THEN
  I=1
 END IF
 IF (MELT_SNAP>0) WRITE(987722,'(I8,3I5)') ZZ,J,I,K   ! (2026-12-26) dike cells, output only


!-----Now "Draw in ELEMENTS"
!-------------------------------randomL is subtracted from the length, keep at 0 if you want dikes to pass all
!---------------------------------the way through.



SILL_HEIGHT=J+1

IF (J<SILL_HEIGHT) THEN




!(2026-12-15) The full-grid copy into the C backups that stood here ran for every row J of the
!dike (~190 copies of 11 arrays per intrusion, ~90% of the run time). Nothing reads the backups
!before the copy under 'put in sills' below refreshes them, so it was removed (results unchanged).

!EXTENSION: Shift things away from dike
random_input=rand3
random_switch=ran2(rand3)
rand3=rand3-1
!tracker

dikeshift=PDIKE/2

!(2026-12-20) feeder dike: this row of the dike (see feeder_row)
IF (FEEDER_ON) CALL feeder_row(J,I,K)

END IF  !SILL_HEIGHT
END DO  !J 

!(2026-12-20) the feeder also fills the sill's row on the dike line (the sill sits on it, with no gap of rock)
IF (FEEDER_ON .AND. .NOT. DK_USEP) CALL feeder_row(J,int(((REAL(J)-(Bterm))/Mterm)),int(((REAL(J)-(BtermZ))/MtermZ)))
IF (FEEDER_ON .AND. DK_USEP) CALL feeder_row(J,DK_PI(J),DK_PK(J))   ! (2026-12-25; DK_USEP 2026-12-26)


!put in sills

!(2026-12-18) no whole-domain copy here: each sill column is shifted by shift_column (shift.f90)

!J=BASE_Y-randomL
!!!CHECK1   J=randomL
!J is from last element in dike loop

I=int(((REAL(J)-(Bterm))/Mterm))
K=int(((REAL(J)-(BtermZ))/MtermZ))
IF (DK_USEP) THEN   ! (2026-12-25) the sill sits where the dike path (or steered line, 2026-12-26) ends
 I=DK_PI(J); K=DK_PK(J)
END IF

IF (J>=SILL_WIDTH) THEN   ! (2026-12-18) every sill is placed: each footprint column keeps it above its own Moho (below)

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
!(2026-12-25, S3) a dike path that reached the ground vents (DESIGN_stress.md 1.4b, ending 1): the sill's volume
!leaves at the surface (DIKE_VENTS; not erupted as lava yet), no sill is placed; its sizes are still drawn above, so
!the random numbers of later sills are unchanged
IF (DK_VENT) THEN
 WRITE(987717,'(I8,2I6,ES14.6)') ZZ,I,K,REAL(SILL_NX*SILL_NZ*SILL_WIDTH,8)*deltaX*deltaY*deltaZ/1.0D9
 CALL FLUSH(987717)
END IF
IF (I>3 .and. I<BASE_X-3 .and. .NOT. DK_VENT) THEN
IF (K>3 .and. K<BASE_Z-3) THEN
!write(10005,*)J,SILL_HEIGHT,randomL,randomX,I,SILL_WIDTH

!(2026-12-18, step 5) Room for the sill: SILL_ROOM weights up / down / side (see accommodation.f90).
!Footprint columns RM_I1..RM_I2, RM_K1..RM_K2 (the original loop skipped column 1 in x and z; the upper
!limits are new: a sill near the east or north edge wrote past the arrays).
RM_I1=MAX(2,ISL1)
RM_I2=MIN(BASE_X,ISL1+SILL_NX-1)
RM_K1=MAX(2,KSL1)
RM_K2=MIN(BASE_Z,KSL1+SILL_NZ-1)
!Side share: the same number of rows RM_NS in every column of the sill (remainder carried in ROOM_SIDE_ACC).
!The rock in rows J-RM_NS+1..J is pushed along x out of the footprint, RM_NW cells west and RM_NE east,
!leaving through the x boundaries. Only if those rows are below the ground across each whole x-row.
RM_NS=0
RM_JLO=0   ! lowest sill top row that keeps the sill above the Moho in every footprint column
DO KK=RM_K1,RM_K2
 DO II=RM_I1,RM_I2
  RM_JLO=MAX(RM_JLO,JMOHO(II,KK)+SILL_WIDTH)
 END DO
END DO
IF (ROOM_SIDE>0.0 .AND. RM_I1<=RM_I2 .AND. RM_K1<=RM_K2) THEN
 ROOM_SIDE_ACC=ROOM_SIDE_ACC+ROOM_SIDE*REAL(SILL_WIDTH)
 RM_NS=MIN(SILL_WIDTH,INT(ROOM_SIDE_ACC+1.0D-9))
 ROOM_SIDE_ACC=ROOM_SIDE_ACC-REAL(RM_NS)
 RM_OK=(J-RM_NS+1>=1 .AND. J>=RM_JLO)   ! side rows: one band, above the Moho of the whole footprint
!(2026-12-30) x and z judged apart: x needs the band below the ground across each x-row of the footprint, z across
!each z-row. A share ROOM_SIDE_Z of the side rows goes along z (remainder carried in ROOM_SIDEZ_ACC); with
!ROOM_SIDE_Z > 0, rows that one direction cannot take go the other way; rows neither can take are made up/down.
! DO KK=RM_K1,RM_K2
!  IF (J>MINVAL(JSRF(:,KK))) RM_OK=.FALSE.
! END DO
! IF (RM_NS>0 .AND. .NOT. RM_OK) THEN
!  ROOM_SIDE_LOST=ROOM_SIDE_LOST+RM_NS
!  RM_NS=0
! END IF
 RM_OKX=RM_OK
 DO KK=RM_K1,RM_K2
  IF (J>MINVAL(JSRF(:,KK))) RM_OKX=.FALSE.
 END DO
 RM_OKZ=RM_OK .AND. ROOM_SIDE_Z>0.0
 DO II=RM_I1,RM_I2
  IF (J>MINVAL(JSRF(II,:))) RM_OKZ=.FALSE.
 END DO
 RM_NSZ=0
 IF (ROOM_SIDE_Z>0.0 .AND. RM_NS>0) THEN
  ROOM_SIDEZ_ACC=ROOM_SIDEZ_ACC+ROOM_SIDE_Z*REAL(RM_NS)
  RM_NSZ=MIN(RM_NS,INT(ROOM_SIDEZ_ACC+1.0D-9))
  ROOM_SIDEZ_ACC=ROOM_SIDEZ_ACC-REAL(RM_NSZ)
 END IF
 IF (RM_NS>0 .AND. .NOT. RM_OKX .AND. .NOT. RM_OKZ) THEN
  ROOM_SIDE_LOST=ROOM_SIDE_LOST+RM_NS
  RM_NS=0
  RM_NSZ=0
 ELSE IF (.NOT. RM_OKZ) THEN
  ROOM_SIDEZ_MOVED=ROOM_SIDEZ_MOVED+RM_NSZ
  RM_NSZ=0
 ELSE IF (.NOT. RM_OKX) THEN
  RM_NSZ=RM_NS
 END IF
 RM_NSX=RM_NS-RM_NSZ
 ROOM_SIDEZ_N=ROOM_SIDEZ_N+RM_NSZ
 !z rows: the lower RM_NSZ rows of the band, J-RM_NS+1..J-RM_NSX, pushed RM_NSS cells south and RM_NSN north out
 !of the footprint, leaving through the z boundaries (as the x rows below)
 IF (RM_NSZ>0) THEN
  RM_NSS=(RM_K2-RM_K1+1)/2
  RM_NSN=(RM_K2-RM_K1+1)-RM_NSS
  DO KK=1,BASE_Z
   RM_SRCZ(KK)=KK
  END DO
  DO KK=1,RM_K1-1
   RM_SRCZ(KK)=KK+RM_NSS         ! south of the sill: everything moves RM_NSS cells south
  END DO
  DO KK=RM_K2+1,BASE_Z
   RM_SRCZ(KK)=KK-RM_NSN         ! north of the sill: RM_NSN cells north
  END DO
  DO II=RM_I1,RM_I2
   DO JJ=J-RM_NS+1,J-RM_NSX
    CALL shift_zrow(II,JJ,RM_SRCZ)
   END DO
  END DO
 END IF
 !x rows: the upper RM_NSX rows of the band, J-RM_NSX+1..J (all RM_NS rows before 2026-12-30)
 IF (RM_NSX>0) THEN
  RM_NW=(RM_I2-RM_I1+1)/2
  RM_NE=(RM_I2-RM_I1+1)-RM_NW
  DO II=1,BASE_X
   RM_SRCX(II)=II
  END DO
  DO II=1,RM_I1-1
   RM_SRCX(II)=II+RM_NW          ! west of the sill: everything moves RM_NW cells west
  END DO
  DO II=RM_I2+1,BASE_X
   RM_SRCX(II)=II-RM_NE          ! east of the sill: RM_NE cells east
  END DO
  DO KK=RM_K1,RM_K2
   ! DO JJ=J-RM_NS+1,J
   DO JJ=J-RM_NSX+1,J   ! (2026-12-30) the x rows only
    CALL shift_row(JJ,KK,RM_SRCX)
   END DO
  END DO
 END IF
END IF

DO KK=RM_K1,RM_K2
DO II=RM_I1,RM_I2
!(2026-12-18) the sill top in this column is kept at or below its ground (topography; flat: DK_JCOL=J)
DK_JCOL=MIN(J,JSRF(II,KK))
!(2026-12-20) mush mode: the sill top is kept at or below the top of the mush (material 11) left in this column. The
!sill rows are drawn in the INPUT box, fixed rows; a roof-down eruption closes the chamber from the top (the roof
!moves down into the rows the erupted mush held), so a box row can come to lie in the collapsed roof or in the
!caldera fill above it, and a sill there pushed the roof and the fill down (stacks of fill and sills ~20 km deep in
!the caldera tests). Recharge goes into the reservoir instead. A column with no mush left keeps the rule above.
IF (FLAG_MUSH_INTRUSION==1) THEN
 DO JJ=DK_JCOL,1,-1
  IF (MaterialSwitch(II,JJ,KK)==11) THEN
   DK_JCOL=JJ
   EXIT
  END IF
 END DO
END IF
!(2026-12-18) the sill stays entirely in the crust: where this column's Moho is higher than the sill bottom,
!the sill is lifted to sit just above it; a column whose crust is thinner than the sill takes none
IF (DK_JCOL-SILL_WIDTH+1<=JMOHO(II,KK)) DK_JCOL=JMOHO(II,KK)+SILL_WIDTH
IF (DK_JCOL>JSRF(II,KK)) THEN
 ROOM_COL_SKIP=ROOM_COL_SKIP+1
 CYCLE
END IF
!Up / down shares of the remaining RM_M rows in this column (remainder carried in ROOM_ACC). Up rows that
!would lift the ground past the top of the grid are made down instead. ((2026-12-30) now: the top rock rows leave the
!grid; only rows that would put the sill itself above the top row are made down.)
RM_M=SILL_WIDTH-RM_NS
RM_NUP=0
IF (ROOM_UP>0.0 .AND. RM_M>0) THEN
 IF (ROOM_DOWN>0.0) THEN
  ROOM_ACC(II,KK)=ROOM_ACC(II,KK)+ROOM_UP/(ROOM_UP+ROOM_DOWN)*REAL(RM_M)
  RM_NUP=MIN(RM_M,INT(ROOM_ACC(II,KK)+1.0D-9))
  ROOM_ACC(II,KK)=ROOM_ACC(II,KK)-REAL(RM_NUP)
 ELSE
  RM_NUP=RM_M
 END IF
!(2026-12-30) the ground is no longer capped at the grid top: rock pushed past the top row leaves the grid, as rock
!pushed past the base does (counted in ROOM_TOP_OUT). Only a sill that would itself reach above the top row has its up
!rows made down (ROOM_UP_LOST). Before, every up cell that would lift the ground past the top was made down:
! IF (JSRF(II,KK)+RM_NUP>BASE_Y) THEN
!  ROOM_UP_LOST=ROOM_UP_LOST+JSRF(II,KK)+RM_NUP-BASE_Y
!  RM_NUP=BASE_Y-JSRF(II,KK)
! END IF
 IF (DK_JCOL+RM_NUP>BASE_Y) THEN
  ROOM_UP_LOST=ROOM_UP_LOST+DK_JCOL+RM_NUP-BASE_Y
  RM_NUP=BASE_Y-DK_JCOL
 END IF
 IF (JSRF(II,KK)+RM_NUP>BASE_Y) ROOM_TOP_OUT=ROOM_TOP_OUT+JSRF(II,KK)+RM_NUP-BASE_Y   ! rock rows of BASE_Y-RM_NUP+1..BASE_Y
END IF
RM_NDN=RM_M-RM_NUP
!Rows 1..RM_PLANE are pushed down by RM_NDN (the lowest rows leave the domain), rows above RM_PLANE up by
!RM_NUP (the top air rows leave the grid). The sill fills rows RM_SB..RM_SB+SILL_WIDTH-1: the down rows,
!the up rows, then the side rows (rows RM_PLANE+1.. hold the side rows before the up shift).
!Push down only (the original): RM_PLANE=DK_JCOL, rows 1..DK_JCOL take rows 1+SILL_WIDTH..DK_JCOL+SILL_WIDTH.
RM_PLANE=DK_JCOL-RM_NS
RM_SB=RM_PLANE-RM_NDN+1
 DO JJ=1,BASE_Y
  SH_SRC(JJ)=JJ
 END DO
 DO JJ=1,RM_PLANE
  SH_SRC(JJ)=MIN(JJ+RM_NDN,BASE_Y)   ! the cap keeps a sill at the top of the grid inside the array
 END DO
 DO JJ=RM_PLANE+RM_NUP+1,BASE_Y
  SH_SRC(JJ)=JJ-RM_NUP
 END DO
 CALL shift_column(II,KK,SH_SRC)
ROOM_UP_MAP(II,KK)=ROOM_UP_MAP(II,KK)+RM_NUP
ROOM_DOWN_MAP(II,KK)=ROOM_DOWN_MAP(II,KK)+RM_NDN
ROOM_SIDE_MAP(II,KK)=ROOM_SIDE_MAP(II,KK)+RM_NS



   DO JJ=1,SILL_WIDTH
! IF (J>JJ) THEN
   !(2026-12-19) sills come in molten at the liquidus: DikeTemp (the 3 kbar liquidus of the sill table), or with
   !MELT_LINEAR=0 the liquidus of the material 2 table at the pressure of the cell, so a deep sill is not below
   !its own liquidus with melt fraction 1
   IN_TSILL=DikeTemp
   IF (MELT_LINEAR==0) IN_TSILL=mc_temp(2,LITHO_P(II,RM_SB-1+JJ,KK)/1.0e8,1.0D0)
   MaterialSwitch(II,RM_SB-1+JJ,KK)=2
   oldA(II,RM_SB-1+JJ,KK)=IN_TSILL
   newA(II,RM_SB-1+JJ,KK)=IN_TSILL
   Temp(II,RM_SB-1+JJ,KK)=IN_TSILL
   MeltFracDikeN1(II,RM_SB-1+JJ,KK)=1.0
   MeltFracDikeN2(II,RM_SB-1+JJ,KK)=1.0   !N2, N3 too (2026-12-14)
   MeltFracDikeN3(II,RM_SB-1+JJ,KK)=1.0
   IF (CHAMBER_MODE==1) THEN   ! (2026-12-21) recharge cell with its bulk water (chamber.f90)
    CHNEW(II,RM_SB-1+JJ,KK)=.TRUE.; CHW(II,RM_SB-1+JJ,KK)=CH_W0; CHC(II,RM_SB-1+JJ,KK)=CH_C0; CHSV(II,RM_SB-1+JJ,KK)=0.0
   END IF
IF (FLAG_MUSH_INTRUSION/=1 .or. MUSH_SILL_MATERIAL==2) THEN  !each sill cell counted once (2026-12-12)
  M_VOLUME=M_VOLUME+deltaX*deltaY*deltaZ
  INTRUSION_VOLUME=INTRUSION_VOLUME+deltaX*deltaY*deltaZ
  !thermal energy brought in, relative to 0 C: fully molten at DikeTemp (added 2026-12-15)
  INTRUSION_ENTHALPY=INTRUSION_ENTHALPY+mc_rho(2,LITHO_P(II,RM_SB-1+JJ,KK)/1.0e8,1.0D0,rho_melt_basalt)*deltaX*deltaY*deltaZ*(mc_cp(2,LITHO_P(II,RM_SB-1+JJ,KK)/1.0e8, &
     1.0D0,IN_TSILL,cp_melt_basalt)*IN_TSILL+mc_lavg(2,LITHO_P(II,RM_SB-1+JJ,KK)/1.0e8,1.0D0,0.0D0,Latentdike))   ! MELTS cp, latent (2026-12-19)
END IF
!END IF

IF (FLAG_MUSH_INTRUSION==1 .and. MUSH_SILL_MATERIAL==11) THEN
   !(2026-12-19) mush sills come in at the liquidus: MeltCrock11, or with MELT_LINEAR=0 the liquidus of the
   !material 11 table at the pressure of the cell
   IN_TLIQ=MeltCrock11
   IF (MELT_LINEAR==0) IN_TLIQ=mc_temp(11,LITHO_P(II,RM_SB-1+JJ,KK)/1.0e8,1.0D0)
   MaterialSwitch(II,RM_SB-1+JJ,KK)=11
   oldA(II,RM_SB-1+JJ,KK)=IN_TLIQ
   newA(II,RM_SB-1+JJ,KK)=IN_TLIQ
   Temp(II,RM_SB-1+JJ,KK)=IN_TLIQ
   MeltFracCrockN1(II,RM_SB-1+JJ,KK)=1.0
  S_VOLUME=S_VOLUME+deltaX*deltaY*deltaZ
  INTRUSION_VOLUME=INTRUSION_VOLUME+deltaX*deltaY*deltaZ
  INTRUSION_ENTHALPY=INTRUSION_ENTHALPY+mc_rho(11,LITHO_P(II,RM_SB-1+JJ,KK)/1.0e8,1.0D0,rho_melt_basalt)*deltaX*deltaY*deltaZ*(mc_cp(11,LITHO_P(II,RM_SB-1+JJ,KK)/1.0e8, &
     1.0D0,IN_TLIQ,cp_melt_basalt)*IN_TLIQ+mc_lavg(11,LITHO_P(II,RM_SB-1+JJ,KK)/1.0e8,1.0D0,0.0D0,LatentCrock))   ! MELTS cp, latent (2026-12-19)
END IF

    END DO !SILL_WIDTH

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
CONTAINS
!(2026-12-20) One row fJ of the feeder dike at the dike line (fI,fK), as the old (commented) dike loop did in 2-D:
!EXTENSION: the rock of the row moves away from the dike along x, FEEDER_NX/2 cells west and the rest east (the edge
!cells leave through the x sides, as for the sill side room), then FEEDER_NX cells are drawn in at the
!sill temperature (the liquidus at the cell pressure), molten. In 3-D the dike is a sheet: this is done in every
!z row KK of its strike length FD_NZ (FEEDER_ZFRAC of the sill's) centered on fK. No room is made in a z row where the dike row reaches above
!the ground somewhere along x (FEEDER_NOROOM; the dike replaces the rock there); mantle and air cells take no dike.
SUBROUTINE feeder_row(fJ,fI,fK)
 INTEGER,INTENT(IN)::fJ,fI,fK
 INTEGER::fI1,fI2,fK1,fK2,fNW,fNE,fII,fKK
 INTEGER::fSRC(BASE_X)
 DOUBLE PRECISION::fT
 IF (fJ<1 .OR. fJ>BASE_Y) RETURN
 fI1=MAX(1,MIN(BASE_X-FEEDER_NX+1,fI-FEEDER_NX/2))   ! dike cells fI1..fI2 (x)
 fI2=fI1+FEEDER_NX-1
 fK1=MAX(1,MIN(BASE_Z-FD_NZ+1,fK-FD_NZ/2))      ! strike fK1..fK2 (z)
 fK2=MIN(BASE_Z,fK1+FD_NZ-1)
 fNW=FEEDER_NX/2
 fNE=FEEDER_NX-fNW
 DO fII=1,BASE_X
  fSRC(fII)=fII
 END DO
 DO fII=1,fI1-1
  fSRC(fII)=fII+fNW              ! west of the dike: the rock moves fNW cells west
 END DO
 DO fII=fI2+1,BASE_X
  fSRC(fII)=fII-fNE              ! east of the dike: fNE cells east
 END DO
 DO fKK=fK1,fK2
  IF (fJ<=MINVAL(JSRF(:,fKK))) THEN
   CALL shift_row(fJ,fKK,fSRC)
   IF (RADIOGENIC==1) HRAD(:,fJ,fKK)=HRAD(fSRC,fJ,fKK)
  ELSE
   FEEDER_NOROOM=FEEDER_NOROOM+1
  END IF
  DO fII=fI1,fI2
   IF (MaterialSwitch(fII,fJ,fKK)==MANTLE_MAT .OR. MaterialSwitch(fII,fJ,fKK)==AIR_MAT .OR. fJ>JSRF(fII,fKK)) THEN
    FEEDER_SKIP=FEEDER_SKIP+1
    CYCLE
   END IF
   fT=DikeTemp
   IF (MELT_LINEAR==0) fT=mc_temp(2,LITHO_P(fII,fJ,fKK)/1.0e8,1.0D0)
   MaterialSwitch(fII,fJ,fKK)=2
   oldA(fII,fJ,fKK)=fT
   newA(fII,fJ,fKK)=fT
   Temp(fII,fJ,fKK)=fT
   MeltFracDikeN1(fII,fJ,fKK)=1.0
   MeltFracDikeN2(fII,fJ,fKK)=1.0
   MeltFracDikeN3(fII,fJ,fKK)=1.0
   IF (CHAMBER_MODE==1) THEN   ! (2026-12-21) recharge cell with its bulk water (chamber.f90)
    CHNEW(fII,fJ,fKK)=.TRUE.; CHW(fII,fJ,fKK)=CH_W0; CHC(fII,fJ,fKK)=CH_C0; CHSV(fII,fJ,fKK)=0.0
   END IF
   M_VOLUME=M_VOLUME+deltaX*deltaY*deltaZ
   INTRUSION_VOLUME=INTRUSION_VOLUME+deltaX*deltaY*deltaZ
   INTRUSION_ENTHALPY=INTRUSION_ENTHALPY+mc_rho(2,LITHO_P(fII,fJ,fKK)/1.0e8,1.0D0,rho_melt_basalt)*deltaX*deltaY*deltaZ* &
      (mc_cp(2,LITHO_P(fII,fJ,fKK)/1.0e8,1.0D0,fT,cp_melt_basalt)*fT+mc_lavg(2,LITHO_P(fII,fJ,fKK)/1.0e8,1.0D0,0.0D0,Latentdike))
   FEEDER_CELLS=FEEDER_CELLS+1
  END DO
 END DO
END SUBROUTINE feeder_row
!(2026-12-18) the dike line (Bterm..MtermZ, the form of the dike loop) and its column at the Moho row of the
!highest ground: DK_I0, DK_K0, clamped into the grid; DK_J0 is the Moho row of that column, where the dike starts.
SUBROUTINE dike_start_column
 Bterm=1.0-((BASE_Y-1.0)/(basestart-baseend))*basestart
 Mterm=((BASE_Y-1.0)/(basestart-baseend))
 BtermZ=1.0-((BASE_Y-1.0)/(basestartZ-baseendZ))*basestartZ
 MtermZ=((BASE_Y-1.0)/(basestartZ-baseendZ))
 DK_J0=int((ZSURF-BASE_CRUST)/REAL(HEIGHT/BASE_Y))
 DK_I0=MAX(1,MIN(BASE_X,int(((REAL(DK_J0)-(Bterm))/Mterm))))
 DK_K0=MAX(1,MIN(BASE_Z,int(((REAL(DK_J0)-(BtermZ))/MtermZ))))
 DK_J0=MAX(1,JMOHO(DK_I0,DK_K0))   ! Moho row of that column (moves with the material; 2026-12-18)
END SUBROUTINE dike_start_column
END SUBROUTINE intrude_dikes_sills
