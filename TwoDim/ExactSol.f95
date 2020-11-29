MODULE Compute_Exact_Sol

CONTAINS

	SUBROUTINE ExactSolution(igl, isl, time, exSol)
		
		USE Initialization
		USE Grid_Levels, ONLY : gl

		IMPLICIT NONE

		INTEGER, INTENT(IN) :: igl, isl
		REAL, INTENT(IN) :: time
		REAL, ALLOCATABLE, INTENT(OUT) :: exSol(:,:)

		INTEGER :: ef, nx, ny, i, j
		REAL :: dx, dy, x_adv, y_adv

		nx = gl(igl)%sl(isl)%nx
		ny = gl(igl)%sl(isl)%ny
		dx = gl(igl)%sl(isl)%dx
		dy = gl(igl)%sl(isl)%dy

		ALLOCATE(exSol(nx,ny), STAT=ef)
		IF (ef /= 0) THEN
			WRITE(*,*) "Error: Cannot allocate exSol !"
			STOP
		END IF

		SELECT CASE(init)
		CASE ("cos")
			DO j = 1, ny
				DO i = 1, nx
					exSol(i,j) = 2. + COS(kx*dx*REAL(i-1) + ky*dy*REAL(j-1) - omega*time)
				END DO
			END DO
		CASE ("gauss")
			DO j = 1, ny
				y_adv = MODULO(dy*REAL(j-1) - ay*time, yf)
				DO i = 1, nx
					x_adv = MODULO(dx*REAL(i-1) - ax*time, xf)
					exSol(i,j) = 0.25 + 0.25*EXP( -30.*((x_adv - 0.5)**2 + (y_adv - 0.5)**2) )
				END DO
			END DO
		CASE DEFAULT
			WRITE(*,*) "Error: init does not have this option !"
			STOP
		END SELECT

	END SUBROUTINE ExactSolution

END MODULE Compute_Exact_Sol
