!----------------------------------------------------------------------------!
! DikeWriter: not called by the model; kept for reference.
! Moved verbatim from Sisters_BIN_2.f90 lines 7393-7586 (commit 3a8d90d).
!----------------------------------------------------------------------------!







Subroutine DikeWriter(rand1,rand2,rand3,rand4,BASE,DikeWidth,DikeTemp,oldA,newA,Temp,MaterialSwitch)

INTEGER::DikeWidth,rand1,rand2,rand3,rand4,BASE
REAL::DikeTemp
REAL::oldA(1:BASE,1:BASE),newA(1:BASE,1:BASE),Temp(1:BASE,1:BASE)
INTEGER:: MaterialSwitch(1:BASE,1:BASE)

!
!

INTEGER::basestart,baseelement,edgestart,edge,elementstarter
INTEGER::edgeelement, Widther,I,J,RandomL,X1,X2,Y1,Y2

REAL:: SLOPE,Yintercept


rand1=rand1-3
rand2=rand2-2
rand3=rand3-2
rand4=rand4-101

basestart=ran2(rand1)
baseelement=int(Base*basestart)

!Pick another Edge Randomly
edgestart=ran2(rand2)
edgestart=(Base*edgestart-1)
edge=int(edgestart/33)
!Pick element on the edge
elementstarter=ran2(rand3)
edgeelement=int(Base*elementstarter)
!determine slope
Y1=baseelement
X1=1

 If (edge==0) Then  !this corresponds to left hand side
   Y2=1
   X2=edgeelement
 ElSE IF (edge==1) Then   !this corresponds to the top
   Y2=edgeelement
   X2=Base
 ELSE IF (edge==2) Then   !this corresponds to right hand side
   Y2=Base
   X2=edgeelement
 END IF


SLOPE=(REAL(X2)-REAL(X1))/(REAL(Y2)-REAL(Y1))

Yintercept=X1-SLOPE*Y1
!Now "Draw in ELEMENTS"
randomL=0

 IF (abs(SLOPE)>=1) THEN
  !randomL=X2*ran2(rand4)
  DO J=X1,X2-randomL
  MaterialSwitch(int((J-Yintercept)/SLOPE),J)=2
  oldA(int((J-Yintercept)/SLOPE),J)=DikeTemp
  newA(int((J-Yintercept)/SLOPE),J)=DikeTemp
  Temp(int((J-Yintercept)/SLOPE),J)=DikeTemp
  DO Widther=1,DikeWidth
   IF (int((J-Yintercept)/SLOPE)-(Widther-1)>0)Then
    MaterialSwitch(int((J-Yintercept)/SLOPE)-(Widther-1),J)=2
    oldA(int((J-Yintercept)/SLOPE)-(Widther-1),J)=DikeTemp
    newA(int((J-Yintercept)/SLOPE)-(Widther-1),J)=DikeTemp
    Temp(int((J-Yintercept)/SLOPE)-(Widther-1),J)=DikeTemp
   END If
   IF (int((J-Yintercept)/SLOPE)+(Widther-1)<Base) Then
    MaterialSwitch(int((J-Yintercept)/SLOPE)+(Widther-1),J)=2
    oldA(int((J-Yintercept)/SLOPE)+(Widther-1),J)=DikeTemp
    newA(int((J-Yintercept)/SLOPE)+(Widther-1),J)=DikeTemp
    Temp(int((J-Yintercept)/SLOPE)+(Widther-1),J)=DikeTemp
   END IF
 END DO
 END DO
 ELSE IF(abs(SLOPE)<1) THEN
  IF (Y2>=Y1) THEN
   randomL=0
  ! randomL=int((Y2-Y1)*ran2(rand1))
   DO I=Y1,Y2-randomL
    MaterialSwitch(I,int((SLOPE*I)+Yintercept))=2
    oldA(I,int((SLOPE*I)+Yintercept))=DikeTemp
    newA(I,int((SLOPE*I)+Yintercept))=DikeTemp
    Temp(I,int((SLOPE*I)+Yintercept))=DikeTemp
   DO Widther=1,DikeWidth
    IF (int((SLOPE*I)+Yintercept-(Widther-1))>0) Then
      MaterialSwitch(I,int((SLOPE*I)+Yintercept-(Widther-1)))=2
      oldA(I,int((SLOPE*I)+Yintercept-(Widther-1)))=DikeTemp
      newA(I,int((SLOPE*I)+Yintercept-(Widther-1)))=DikeTemp
      Temp(I,int((SLOPE*I)+Yintercept-(Widther-1)))=DikeTemp
    END IF
    IF (int((SLOPE*I)+Yintercept+(Widther-1))<Base) Then
      MaterialSwitch(I,int((SLOPE*I)+Yintercept+(Widther-1)))=2
      oldA(I,int((SLOPE*I)+Yintercept+(Widther-1)))=DikeTemp
      newA(I,int((SLOPE*I)+Yintercept+(Widther-1)))=DikeTemp
      Temp(I,int((SLOPE*I)+Yintercept+(Widther-1)))=DikeTemp
    END IF
   END DO
   END DO
 ELSE IF (Y1>Y2) THEN
 ! randomL=int((Y1-Y2)*ran2(rand2))
  DO I=Y1,Y2-randomL,-1
  MaterialSwitch(I,int((SLOPE*I)+Yintercept))=2
   oldA(I,int((SLOPE*I)+Yintercept))=DikeTemp
   newA(I,int((SLOPE*I)+Yintercept))=DikeTemp
   Temp(I,int((SLOPE*I)+Yintercept))=DikeTemp
  Do Widther=1,DikeWidth
    IF (int((SLOPE*I)+Yintercept-(Widther-1))>0) THEN
    MaterialSwitch(I,int((SLOPE*I)+Yintercept-(Widther-1)))=2
    oldA(I,int((SLOPE*I)+Yintercept-(Widther-1)))=DikeTemp
    newA(I,int((SLOPE*I)+Yintercept-(Widther-1)))=DikeTemp
    Temp(I,int((SLOPE*I)+Yintercept-(Widther-1)))=DikeTemp
    END IF
    IF (int((SLOPE*I)+Yintercept+(Widther-1))<Base) THEN
    MaterialSwitch(I,int((SLOPE*I)+Yintercept+(Widther-1)))=2
    oldA(I,int((SLOPE*I)+Yintercept+(Widther-1)))=DikeTemp
    newA(I,int((SLOPE*I)+Yintercept+(Widther-1)))=DikeTemp
    Temp(I,int((SLOPE*I)+Yintercept+(Widther-1)))=DikeTemp
   END IF
   END DO
   END DO
 END IF
END IF

CONTAINS

FUNCTION ran2(idum)
INTEGER:: idum, IM1,IM2,IMM1,IA1,IA2,IQ1,IQ2,IR1,IR2,NDIV,NTAB
REAL:: ran2, AM,EPS,RNMX
PARAMETER (IM1=2147483563, IM2=2147483399, AM=1./IM1,IMM1=IM1-1,IA1=40014, IA2=40692, IQ1=53668, IQ2=52774,IR1=12211,IR2=3791)
PARAMETER ( NTAB=32,NDIV=1+IMM1/NTAB,EPS=1.2e-7,RNMX=1.-EPS)

INTEGER::idum2,j,k,iv(NTAB),iy
SAVE iv,iy,idum2
DATA idum2/123456789/,iv/NTAB*0/,iy/0/

!Long period (>2e18) random number generator of L'Ecuyer with Bays-Durham
!shuffle and added safeguards.  Returns a uniform deviate between 0 and 1
!(exclusive of the endpoint values)  Call with iduma negative integer to initi$!thereafter do not alter
!idum between successive deviates in a sequence. RNMX $!approximate the largest floating value that is
!less than 1.
!


if (idum.le.0) then
  idum=max(-idum,1)
  idum2=idum
 DO j=NTAB+8,1,-1
  k=idum/IQ1
  idum=IA1*(idum-k*IQ1)-k*IR1
  if (idum.lt.0) idum=idum+IM1
  if (j.le.NTAb) iv(j)=idum
 ENDDO
  iy=iv(1)
endif

k=idum/IQ1
idum=IA1*(idum-k*IQ1)-K*IR1
if (idum.lt.0) idum=idum+IM1
k=idum2/IQ2
idum2=IA2*(idum2-k*IQ2)-k*IR2
if (idum2.lt.0) idum2=idum2+IM2
j=1+iy/NDIV
iy=iv(j)-idum2
iv(j)=idum
if(iy.lt.1)iy=iy+IMM1
ran2=min(AM*iy,RNMX)
return
END FUNCTION
















END SUBROUTINE DikeWriter

