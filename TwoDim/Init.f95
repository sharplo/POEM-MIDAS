MODULE Initialization

  IMPLICIT NONE

  REAL, PARAMETER :: Pi = 4.*ATAN(1.), xf = 1., yf = 1., dsp = 1.

  REAL :: tf, cflx1, cfly1, dif1, rt, rx, ry, ax, ay, kx, ky, omega
  INTEGER :: halo, nx1, ny1
  CHARACTER(LEN=6) :: study, init

CONTAINS

  SUBROUTINE ReadNameList()

    IMPLICIT NONE

    INTEGER :: ef
		REAL :: aNorm

    NAMELIST /inputs/ tf, nx1, ny1, cflx1, cfly1, dif1, rt, rx, ry, study, init
  
    ! Default namelist
    tf = 2.5; nx1 = 8; ny1 = 8; cflx1 = 0.4; cfly1 = 0.; dif1 = 0.
		rt = 0.5; rx = 0.5; ry = rx; study = "normal"; init = "cos"
  
    OPEN(1, FILE="par.txt", STATUS="old", IOSTAT=ef)
    IF (ef /= 0) THEN
      WRITE(*,*) "Error: Cannot open 'par.txt' !"
      STOP
    END IF
    READ(1, inputs)
    CLOSE(1, IOSTAT=ef)
    IF (ef /= 0) THEN
      WRITE(*,*) "Error: Cannot close 'par.txt' !"
      STOP
    END IF
    WRITE(*, inputs)

    ax = cflx1; ay = cfly1 ! advection speeds are set to cfl so that dx = dt
		aNorm = SQRT(ax*ax + ay*ay)
    kx = (2.*Pi/xf)*(ax/aNorm); ky = (2.*Pi/yf)*(ay/aNorm) ! wave numbers
    omega = (ax*kx + ay*ky)*dsp ! dsp: dispersion
  
  END SUBROUTINE ReadNameList

END MODULE Initialization
