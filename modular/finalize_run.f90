!----------------------------------------------------------------------------!
! finalize_run: Final volume flux, MAXTEMP and elapsed time
! Moved verbatim from Sisters_BIN_2.f90 lines 7266-7291 (commit 3a8d90d).
!----------------------------------------------------------------------------!
SUBROUTINE finalize_run
USE run
IMPLICIT NONE
! end of time loops (ZZ loop)

Volume_flux_avg=Volume/(REAL(TIMESTEPS)*DeltaTime/(86400.*365.))

write(11011,300) Volume_flux_avg
!close(501)
!close(504)
!close(505)
!close(506)


!DO I=1,BASE_X
! DO J=1,BASE_Y
   IF (WRITE_ALL_OUTPUT) write(9999,300) MAXTEMP   !text dump of the 3-D field (2026-12-15)
   write(999974,'(ES14.6)') ERUPT_SHIFT
   CALL write_accommodation   ! SILL_ROOM_MAP and SILL_ROOM_SUMMARY (2026-12-18)
! END DO
!END DO


call date_and_time (date,time2,zone,time_array2)

ELLAPSED_TIME=REAL(time_array2(3)-time_array(3))*24.*60.*60.+REAL(time_array2(5)-time_array(5))*60.*60.+REAL(time_array2(6)-time_array(6))*60.+REAL(time_array2(7)-time_array(7))

WRITE(40000,300) ELLAPSED_TIME




! formats used in this routine
300 FORMAT(1F40.15)
END SUBROUTINE finalize_run
