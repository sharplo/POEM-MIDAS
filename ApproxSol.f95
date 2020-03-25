MODULE Approx_Solution

	USE Input_Output
	USE Dynamics
	USE Refinement_Tools

CONTAINS

	SUBROUTINE ApproxSolution(init, scheme)

		IMPLICIT NONE

		CHARACTER(LEN=5), INTENT(IN) :: init
		CHARACTER(LEN=1), INTENT(IN) :: scheme
	
		REAL :: x_adv, time
		REAL, ALLOCATABLE :: phi(:), solArr(:,:)
		INTEGER :: errorFlag, i, j
		CHARACTER(LEN=6) :: label(2)
		CHARACTER(LEN=14) :: fileName

		sigma = sigma_i
		nx = nx_i
		dx = length/nx
		dt = sigma*dx/a_adv

		WRITE(*,"(A,1X,I5,1X,A,1X,E12.6,1X,A,1X,E12.6)") &
			"Initially, nx =", nx, "dt =", dt, "sigma =", sigma
		WRITE(*,"(A)")
		IF (sigma > 2.) THEN
			WRITE(*,*) "CFL number greater than 2 will lead to instability!"
			STOP
		END IF

		DO i = 1, pt
			
			WRITE(*,"(A,1X,I2,1X,A,1X,I5,1X,A,1X,E12.6,1X,A,1X,E12.6)") &
				"Refinement level", i, "nx =", nx, "dt =", dt, "sigma =", sigma

			ALLOCATE(phi(nx), solArr(2,nx), STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not allocate phi, solArr!"
				STOP
			END IF

			! Initialize phi at time = 0, phi(x,0)
			IF (TRIM(init) == "cos") THEN
				DO j = 1,nx
					phi(j) = 2. + cos(k*dx*REAL(j-1))
				END DO
			ELSE IF (TRIM(init) == "gauss") THEN
				DO j = 1,nx
					phi(j) = 1./4. + 1./4.*exp(-30.*(dx*REAL(j-1) - 1./2.)**2)
				END DO
			ELSE
				WRITE(*,*) "Error: init can only be 'cos' or 'gauss'!"
				STOP
			END IF

			! Evolve phi in time until t_f
			CALL BeamWarming(phi)

			! Write phi on file
			WRITE(fileName, "(A,I0.2,A)") "phi_app-",  i, ".dat"
			DO j = 1,nx
				solArr(1,j) = REAL(j-1)*dx
				solArr(2,j) = phi(j)
			END DO
			label(1) = "x_i"; label(2) = "appSol"
			CALL PlotFigure(1, fileName, "x", "phi", label, solArr)	
			
			DEALLOCATE(phi, solArr, STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not deallocate phi, solArr!"
				STOP
			END IF

			! Refine grids for loop i+1
			CALL RefineLevel(scheme, "next")
			WRITE(*,"(A)")

		END DO

	END SUBROUTINE ApproxSolution

END MODULE Approx_Solution
