! ******************************************************************************
!  
! $Id$
!
! Purpose: Snap coordinate to multiple of pi if close enough.
!
! Description: None.
!
! Input: 
!   y 		coordinate, unsnapped
!
! Output: 
!   y		coordinate, possibly snapped
!
! ******************************************************************************

  SUBROUTINE SnapToPi(y)
    
  USE ModGlobal
  
  IMPLICIT NONE
  
  DOUBLE PRECISION, INTENT(INOUT) :: y
              
  IF ( ABS(DBLE(NINT(y/pi))-y/pi) < 1.0D-3 ) THEN 
    y = NINT(y/pi)*pi
    WRITE(*,*) 'WARNING - Value snapped to=',y
  END IF ! ABS
          
  END SUBROUTINE SnapToPi 
  
! ******************************************************************************
! 
! RCS Revision history:
!
!   $Log$
! ******************************************************************************
  