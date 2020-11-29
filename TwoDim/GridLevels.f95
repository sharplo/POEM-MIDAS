MODULE Grid_Levels

  IMPLICIT NONE

  TYPE t_sub_level
    INTEGER :: nt, nx, ny
    REAL :: dt, dx, dy, cflx, cfly, dif
    REAL, POINTER :: phi(:,:)
  END TYPE t_sub_level

  TYPE t_global_level
    TYPE(t_sub_level), ALLOCATABLE :: sl(:)
  END TYPE t_global_level

  TYPE(t_global_level), ALLOCATABLE :: gl(:)

CONTAINS

  SUBROUTINE AllocLevels(ngl, nsl, refine)

		USE Initialization

    IMPLICIT NONE

    INTEGER, INTENT(IN) :: ngl, nsl
		CHARACTER, INTENT(IN) :: refine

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
		gl(1)%sl(1)%cflx = cflx1
		gl(1)%sl(1)%cfly = cfly1
		gl(1)%sl(1)%dif = dif1
		gl(1)%sl(1)%nx = nx1
		gl(1)%sl(1)%ny = ny1
		gl(1)%sl(1)%dx = xf / gl(1)%sl(1)%nx
		gl(1)%sl(1)%dy = yf / gl(1)%sl(1)%ny
		gl(1)%sl(1)%dt = gl(1)%sl(1)%cflx * gl(1)%sl(1)%dx / ax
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
!		DO i = 1, ngl
!			DO j = 1, nsl
!				print*, "i", i, "j", j, &
!				"dt", gl(i)%sl(j)%dt, &
!				"dx", gl(i)%sl(j)%dx, &
!				"dy", gl(i)%sl(j)%dy, &
!				"cflx", gl(i)%sl(j)%cflx, &
!				"cfly", gl(i)%sl(j)%cfly, &
!				"dif", gl(i)%sl(j)%dif, &
!				"nt", gl(i)%sl(j)%nt, &
!				"nx", gl(i)%sl(j)%nx, &
!				"ny", gl(i)%sl(j)%ny
!			END DO
!		END DO

  END SUBROUTINE AllocLevels

END MODULE Grid_Levels
