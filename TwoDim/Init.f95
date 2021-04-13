MODULE Initialization

	USE Data_Structure
	USE Measurements, ONLY: GreatestCommonDivisor

	PRIVATE
	PUBLIC :: InitStudy

CONTAINS

	SUBROUTINE InitStudy(pt, sub)

		IMPLICIT NONE

		INTEGER, INTENT(OUT) :: pt
		CHARACTER(LEN=3), ALLOCATABLE :: sub(:)

		INTEGER :: nx0, ny0, i, ii, ef
		REAL :: cflx0, cfly0, dif0

		! Read inputs
		CALL ReadNameList(nx0, ny0, cflx0, cfly0, dif0, pt)

		! Initialize variables
    ax = cflx0; ay = cfly0 ! so that dx = dy = dt
    omega = (ax*kx + ay*ky)*dsp ! dsp \= 1: dispersion

		! Determine refinement method
		IF (rt /= 1. .AND. rx == 1. .AND. ry == 1.) THEN
			refine = "t"
		ELSE IF (rt == rx .AND. rt == ry) THEN
			refine = "c" ! constant cfl
		ELSE
			WRITE(*,*) "Error: Not written yet !"
			STOP
		END IF

		! Assign number of grid levels
		SELECT CASE(study)
		CASE("timeOV") ! order verification study on time dimension
			IF (refine /= "t" .OR. xySch /= "time" .OR. init /= "time") THEN
				WRITE(*,*) "Error: Choose refine == 't', xySch == init == 'time' !"
				STOP
			END IF

			ngl = pt
			nsl = 1

		CASE("normal")
			ngl = pt
			nsl = 1

		CASE("coeffs", "coefin") ! coefin is bounded refinement
			! Count number of coefficients
			nc = 0
			DO i = 1, SIZE(po), 3
				IF (po(i) >= 0 .AND. po(i+1) >= 0 .AND. po(i+2) >= 0) THEN
					nc = nc +1
				ELSE
					EXIT
				END IF
			END DO

			IF (study == "coeffs" .AND. refine == "c" .AND. rt /= 0.5) THEN
				WRITE(*,*) "Error: 'coeffs' with 'c' admits only r == 0.5 !"
				STOP
			ELSE IF (study == "coefin" .AND. nc /= 2) THEN
				WRITE(*,*) "Error: 'coefin' admits only nc == 2 !"
				STOP
			END IF

			ngl = pt + nc
			nsl = 1

		CASE("interp") ! unbounded refinement
			IF (refine /= "c") THEN
				WRITE(*,*) "Error: 'interp' amits only 'c' !"
				STOP
			END IF

			ngl = pt
			nsl = 3
			nc = 2

		CASE DEFAULT
			WRITE(*,*) "Error: study does not have this option !"
			STOP
		END SELECT

		! Allocate grid levels and scalar variables
		CALL AllocLevels(nx0, ny0, cflx0, cfly0, dif0)
  
		! Write subscript of coefficients
		SELECT CASE(study)
		CASE("coeffs", "interp", "coefin")
			ALLOCATE(sub(nc), STAT=ef)
			IF (ef /= 0) THEN
				WRITE(*,*) "Error: Cannot allocate sub !"
				STOP
			END IF

			DO i = 1, nc
				ii = (i-1)*3
				WRITE(sub(i), "(I0.3)") po(ii+1)*100 + po(ii+2)*10 + po(ii+3)
			END DO

		END SELECT

		! For convenient implementation of boundary conditions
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

	END SUBROUTINE InitStudy

  SUBROUTINE ReadNameList(nx0, ny0, cflx0, cfly0, dif0, pt)

    IMPLICIT NONE

		INTEGER, INTENT(OUT) :: nx0, ny0, pt
		REAL, INTENT(OUT) :: cflx0, cfly0, dif0

    INTEGER :: ef

    NAMELIST /inputs/ nx0, ny0, cflx0, cfly0, dif0, tf, pt, rt, rx, ry, &
			study, tSch, xySch, init, dsp, po
  
    ! Default namelist
    nx0 = 8; ny0 = 8; cflx0 = 0.4; cfly0 = 0.; dif0 = 0.
		tf = 2.; pt = 3; rt = 0.5; rx = 0.5; ry = rx
		study = "normal"; tSch = "RK2"; xySch = "U2"; init = "cos"; dsp = 1.; po(:) = -1
  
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
		WRITE(*,*)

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
		SELECT CASE(study)
		CASE ("interp")
			IF (refine /= "c") THEN
				WRITE(*,*) "Error: 'interp' amits only 'c' !"
				STOP
			END IF
			rtg = 0.5
			rxg = 0.5
			ryg = 0.5
		CASE DEFAULT
			rtg = rt
			rxg = rx
			ryg = ry
		END SELECT

		! Coarsest level
		gl(1)%sl(1)%cflx = cflx0
		gl(1)%sl(1)%cfly = cfly0
		gl(1)%sl(1)%dif = dif0
		gl(1)%sl(1)%nx = nx0
		gl(1)%sl(1)%ny = ny0
		gl(1)%sl(1)%dx = xf / gl(1)%sl(1)%nx
		gl(1)%sl(1)%dy = yf / gl(1)%sl(1)%ny
!!! need to change
		gl(1)%sl(1)%dt = 0.5 * (gl(1)%sl(1)%cflx * gl(1)%sl(1)%dx / ax &
														+ gl(1)%sl(1)%cfly * gl(1)%sl(1)%dy / ay)
		gl(1)%sl(1)%nt = NINT( tf / gl(1)%sl(1)%dt )
		gl(1)%sl(1)%nsx = -1 ! should not access
		gl(1)%sl(1)%nsy = -1 ! should not access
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
			gl(1)%sl(j)%nsx = GreatestCommonDivisor(gl(1)%sl(j-1)%nx, gl(1)%sl(j)%nx)
			gl(1)%sl(j)%nsy = GreatestCommonDivisor(gl(1)%sl(j-1)%ny, gl(1)%sl(j)%ny)
		END DO
	
		! Re-define refinement ratios to have higher accuracy
		IF (nsl > 1 .AND. refine == "c") THEN
			rx = REAL(gl(1)%sl(1)%nx) / REAL(gl(1)%sl(2)%nx)
			ry = rx
			rt = rx
		END IF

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
			gl(i)%sl(1)%nsx = GreatestCommonDivisor(gl(i-1)%sl(1)%nx, gl(i)%sl(1)%nx)
			gl(i)%sl(1)%nsy = GreatestCommonDivisor(gl(i-1)%sl(1)%ny, gl(i)%sl(1)%ny)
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
				gl(i)%sl(j)%nsx = GreatestCommonDivisor(gl(i)%sl(j-1)%nx, gl(i)%sl(j)%nx)
				gl(i)%sl(j)%nsy = GreatestCommonDivisor(gl(i)%sl(j-1)%ny, gl(i)%sl(j)%ny)
			END DO
		END DO

		DO i = 1, ngl
			DO j = 1, nsl
				WRITE(*,"(A,1X,I0.2,A,I1)") "Refinement level:", i, "-", j
				WRITE(*,*) "nt, nx, ny", gl(i)%sl(j)%nt, gl(i)%sl(j)%nx, gl(i)%sl(j)%ny
				WRITE(*,*) "nsx, nsy", gl(i)%sl(j)%nsx, gl(i)%sl(j)%nsy
				WRITE(*,*) "cflx, cfly", gl(i)%sl(j)%cflx, gl(i)%sl(j)%cfly
				WRITE(*,*) "dif", gl(i)%sl(j)%dif
				WRITE(*,*)
			END DO
		END DO

  END SUBROUTINE AllocLevels

END MODULE Initialization
