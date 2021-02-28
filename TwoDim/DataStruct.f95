MODULE Data_Structure

  IMPLICIT NONE

! =================================================================================== !
! Type Definitions
! =================================================================================== !

	TYPE t_sub_level
    INTEGER :: nt, nx, ny, nsx, nsy
    REAL :: dt, dx, dy, cflx, cfly, dif
    REAL, POINTER :: exSol(:,:), appSol(:,:)
  END TYPE t_sub_level

  TYPE t_global_level
    TYPE(t_sub_level), ALLOCATABLE :: sl(:)
  END TYPE t_global_level

! =================================================================================== !
! Global Constants
! =================================================================================== !

  REAL, PARAMETER :: Pi = 4.*ATAN(1.), xf = 1., yf = 1., kx = 2.*Pi/xf, ky = 2.*Pi/yf

! =================================================================================== !
! Global Variables
! =================================================================================== !

  REAL :: tf, rt, rx, ry, ax, ay, omega, dsp
  INTEGER :: ngl, nsl, halo, po(15), nc
  CHARACTER(LEN=6) :: study, xySch, tSch, init
  CHARACTER :: refine
  TYPE(t_global_level), ALLOCATABLE, TARGET :: gl(:)

END MODULE Data_Structure
