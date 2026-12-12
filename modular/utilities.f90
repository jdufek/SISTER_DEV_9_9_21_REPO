!----------------------------------------------------------------------------!
! MODULE utilities: functions shared by the subroutines.
!   ran2      - L'Ecuyer random generator with Bays-Durham shuffle (one shared state,
!               exactly as the internal function of the original program)
!   ZrsatCalc - unused, kept for reference
! Moved verbatim from Sisters_BIN_2.f90 lines 7303-7391 (commit 3a8d90d).
!----------------------------------------------------------------------------!
MODULE utilities
IMPLICIT NONE
CONTAINS

! NOTE (2026-12-11): ZrsatCalc is not called anywhere; the main program computes Zr saturation
! inline (Boehnke et al. 2013 form). Kept for reference only.
REAL FUNCTION ZrsatCalc(MajOx,T) !MajOx = [SiO2, Al2O3, CaO, Na2O, K2O]
    REAL :: MajOx(5), Mmass(5) = (/60.0855, 101.963, 56.078, 61.979, 94.196/), ncat(5) = (/1, 2, 1, 2, 2/), MajOxAt(5),M,t
    REAL:: sumMajOx
    INTEGER:: i
sumMajOx=0.0
    DO i=1,5
     sumMajOx=MajOx(i)/Mmass(i)+SumMajOx
    END DO
!write(210000,*) sumMajOx

    DO i=1,5
    MajOxAt(i) = ((MajOx(i)/MMass(i))*ncat(i)/sumMajOx) !calculate atomic proportions from oxide data
    END DO

!write(210000,*) MajOxAt

! M parameter for saturation calc. M = (2*Ca+Na+K)/(Si*Al)

    M = (2*MajOxAt(3)+MajOxAt(4)+MajOxAt(5))/(MajOxAt(1)*MajOxAt(2))  ! was (Si+Al); fixed 2026-12-11 to match the comment and the main code

!write(210000,*) M

!Zr concentration [ppm] for zircon saturation (Watson and Harrison 1983
    ZrsatCalc = 490000/exp((10108./T)+1.16*(M-1)-1.48)
end FUNCTION ZrsatCalc

FUNCTION ran2(idum)
INTEGER:: idum, IM1,IM2,IMM1,IA1,IA2,IQ1,IQ2,IR1,IR2,NDIV,NTAB
DOUBLE PRECISION:: ran2, AM,EPS,RNMX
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

















END MODULE utilities
