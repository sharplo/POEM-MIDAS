MODULE Initialization

	USE Data_Structure

	PRIVATE
	PUBLIC :: InitStudy

CONTAINS

	SUBROUTINE InitStudy()

		IMPLICIT NONE

		INTEGER :: nx0, ny0
		REAL :: cflx0, cfly0, dif0

		! Read inputs
		CALL ReadNameList(nx0, ny0, cflx0, cfly0, dif0)

		! Initialize variables
    ax = cflx0; ay = cfly0 ! so that dx = dt
    omega = (ax*kx + ay*ky)*dsp ! dsp \= 1: dispersion

		SELECT CASE(study)
		CASE("normal")
			nsl = 1
		CASE("timeOV")
			nsl = 1
			xySch = "time"
			init = "time"
			rx = 1.; ry = 1.
			WRITE(*,*) "The followings are set for 'timeOV':"
			WRITE(*,*) "xySch = init = 'time', rx = ry = 1."
			WRITE(*,"(A)")
		CASE DEFAULT
			WRITE(*,*) "Error: study does not have this option !"
			STOP
		END SELECT

		SELECT CASE(xySch)
		CASE("time")
			halo = 0
		CASE("U1")
			halo = 1
		CASE("U2")
			halo = 2
		CASE DEFAULT
			WRITE(*,*) "Error: xySch does not have this option !"
			STOP
		END SELECT

		! Determine refinement method
		IF (rt /= 1. .AND. rx == 1. .AND. ry == 1.) THEN
			refine = "t"
		ELSE IF (rt == rx .AND. rt == ry) THEN
			refine = "c" ! constant cfl
		ELSE
			WRITE(*,*) "Error: Not written yet !"
			STOP
		END IF

		! Allocate grid levels and scalar variables
		CALL AllocLevels(nx0, ny0, cflx0, cfly0, dif0)
  
	END SUBROUTINE InitStudy

  SUBROUTINE ReadNameList(nx0, ny0, cflx0, cfly0, dif0)

    IMPLICIT NONE

		INTEGER, INTENT(OUT) :: nx0, ny0
		REAL, INTENT(OUT) :: cflx0, cfly0, dif0

    INTEGER :: ef

    NAMELIST /inputs/ nx0, ny0, cflx0, cfly0, dif0, tf, ngl, rt, rx, ry, &
			study, tSch, xySch, init, dsp
  
    ! Default namelist
    nx0 = 8; ny0 = 8; cflx0 = 0.4; cfly0 = 0.; dif0 = 0.
		tf = 2.; ngl = 3; rt = 0.5; rx = 0.5; ry = rx
		study = "normal"; tSch = "RK2"; xySch = "U2"; init = "cos"; dsp = 1.
  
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

  END SUBROUTINE ReadNameList

  SUBROUTINE AllocLevels(nx0, ny0, cflx0, cfly0, dif0)

    IMPLICIT NONE

    INTEGER, INTENT(IN) :: nx0, ny0
		REAL, INTENT(OUT) :: cflx0, cfly0, dif0

    INTEGER :: ef, i, j
		REAL :: rtg, rxg, ryg

    ALLOCATE(gl(ngl), STAT=ef)
    IF (ef /= 0) THEN
      WRITE(*,*) "Error: Cannot allocate gl !"
      STOP
    END IF

		DO i = 1, ngl
  	  ALLOCATE(gl(i)%sl(nsl), STAT=ef)
  	  IF (ef /= 0) THEN
  	    WRITE(*,*) "Error: Cannot allocate gl%sl !"
  	    STOP
  	  END IF
		END DO

		! Refinement ratios for global levels
		SELECT CASE(refine)
		CASE ("c")
			rtg = 0.5
			rxg = 0.5
			ryg = 0.5
		CASE ("t")
			rtg = rt
			rxg = 1.
			ryg = 1.
		CASE DEFAULT
			WRITE(*,*) "Not written yet !"
			STOP
		END SELECT

		! Coarsest level
		gl(1)%sl(1)%cflx = cflx0
		gl(1)%sl(1)%cfly = cfly0
		gl(1)%sl(1)%dif = dif0
		gl(1)%sl(1)%nx = nx0
		gl(1)%sl(1)%ny = ny0
		gl(1)%sl(1)%dx = xf / gl(1)%sl(1)%nx
		gl(1)%sl(1)%dy = yf / gl(1)%sl(1)%ny
		gl(1)%sl(1)%dt = 0.5 * (gl(1)%sl(1)%cflx * gl(1)%sl(1)%dx + &
														gl(1)%sl(1)%cfly * gl(1)%sl(1)%dy) ! bug
		gl(1)%sl(1)%nt = NINT( tf / gl(1)%sl(1)%dt )
		DO j = 2, nsl
			gl(1)%sl(j)%dt = gl(1)%sl(j-1)%dt * rt
			gl(1)%sl(j)%dx = gl(1)%sl(j-1)%dx * rx
			gl(1)%sl(j)%dy = gl(1)%sl(j-1)%dy * ry
			gl(1)%sl(j)%cflx = ax * gl(1)%sl(j)%dt / gl(1)%sl(j)%dx
			gl(1)%sl(j)%cfly = ay * gl(1)%sl(j)%dt / gl(1)%sl(j)%dy
			gl(1)%sl(j)%dif = 0. ! not written yet
			gl(1)%sl(j)%nt = NINT( tf / gl(1)%sl(j)%dt )
			gl(1)%sl(j)%nx = NINT( xf / gl(1)%sl(j)%dx )
			gl(1)%sl(j)%ny = NINT( yf / gl(1)%sl(j)%dy )
		END DO

		! Other levels
		DO i = 2, ngl
			gl(i)%sl(1)%dt = gl(i-1)%sl(1)%dt * rtg
			gl(i)%sl(1)%dx = gl(i-1)%sl(1)%dx * rxg
			gl(i)%sl(1)%dy = gl(i-1)%sl(1)%dy * ryg
			gl(i)%sl(1)%cflx = ax * gl(i)%sl(1)%dt / gl(i)%sl(1)%dx
			gl(i)%sl(1)%cfly = ay * gl(i)%sl(1)%dt / gl(i)%sl(1)%dy
			gl(i)%sl(1)%dif = 0. ! not written yet
			gl(i)%sl(1)%nt = NINT( tf / gl(i)%sl(1)%dt )
			gl(i)%sl(1)%nx = NINT( xf / gl(i)%sl(1)%dx )
			gl(i)%sl(1)%ny = NINT( yf / gl(i)%sl(1)%dy )
			DO j = 2, nsl
				gl(i)%sl(j)%dt = gl(i)%sl(j-1)%dt * rt
				gl(i)%sl(j)%dx = gl(i)%sl(j-1)%dx * rx
				gl(i)%sl(j)%dy = gl(i)%sl(j-1)%dy * ry
				gl(i)%sl(j)%cflx = ax * gl(i)%sl(j)%dt / gl(i)%sl(j)%dx
				gl(i)%sl(j)%cfly = ay * gl(i)%sl(j)%dt / gl(i)%sl(j)%dy
				gl(i)%sl(j)%dif = 0. ! not written yet
				gl(i)%sl(j)%nt = NINT( tf / gl(i)%sl(j)%dt )
				gl(i)%sl(j)%nx = NINT( xf / gl(i)%sl(j)%dx )
				gl(i)%sl(j)%ny = NINT( yf / gl(i)%sl(j)%dy )
			END DO
		END DO

		! For debug
		DO i = 1, ngl
			DO j = 1, nsl
				print*, "i", i, "j", j, &
				"dt", gl(i)%sl(j)%dt, &
				"dx", gl(i)%sl(j)%dx, &
				"dy", gl(i)%sl(j)%dy, &
				"cflx", gl(i)%sl(j)%cflx, &
				"cfly", gl(i)%sl(j)%cfly, &
				"dif", gl(i)%sl(j)%dif, &
				"nt", gl(i)%sl(j)%nt, &
				"nx", gl(i)%sl(j)%nx, &
				"ny", gl(i)%sl(j)%ny
				WRITE(*,"(A)")
			END DO
		END DO

  END SUBROUTINE AllocLevels

END MODULE Initialization
