MODULE Exact_Solution

		USE Data_Structure

CONTAINS

	SUBROUTINE ExactSolution(igl, isl, time, exSol)
		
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
		CASE ("time")
			exSol(:,:) = 0.2*time**5
		CASE ("cos")
			DO j = 1, ny
				y_adv = MODULO(dy*REAL(j-1) - ay*time, yf)
				DO i = 1, nx
					x_adv = MODULO(dx*REAL(i-1) - ax*time, xf)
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

	REAL FUNCTION SourceAdv(time, x_adv, y_adv)

		IMPLICIT NONE

		REAL, INTENT(IN) :: time, x_adv, y_adv

		SELECT CASE(init)
		CASE("cos")
			SourceAdv = (omega - ax*kx - ay*ky) * SIN(kx*x_adv + ky*y_adv - omega*time)
		CASE("gauss") ! not verified
			SourceAdv = - 15.*( ax*(x_adv - 0.5) + ay*(y_adv - 0.5) ) &
									* EXP( -30.*((x_adv - 0.5)**2 + (y_adv - 0.5)**2) )
		CASE DEFAULT
			WRITE(*,*) "Error: init does not have this option !"
			STOP
		END SELECT

	END FUNCTION SourceAdv

END MODULE Exact_Solution
