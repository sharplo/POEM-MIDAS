MODULE Approx_Solution

	USE Input_Output
	USE Calculate_Exact
	USE Dynamics
	USE Refinement_Tools

CONTAINS

	SUBROUTINE ApproxSolution()

		IMPLICIT NONE

		REAL, ALLOCATABLE :: phi(:), exSol(:), solArr(:,:)
		INTEGER :: errorFlag, i, j
		CHARACTER(LEN=8) :: label2(2)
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

			ALLOCATE(phi(nx), exSol(nx), solArr(2,nx), STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not allocate phi, exSol, solArr!"
				STOP
			END IF

			! Initialize phi at time = 0, phi(x,0)
			CALL ExactSolution(0., phi)

			! Evolve phi in time until t_f
			IF (numSch == "BW") THEN
				CALL BeamWarming(phi)
			ELSE IF (numSch == "RK") THEN
				CALL RK2_U2(phi)
			ELSE
				WRITE(*,*) "Error: numSch has no this option!"
				STOP
			END IF

			! Write approximate solution on file
			WRITE(fileName, "(A,I0.2,A)") "appSol-",  i, ".dat"
			DO j = 1,nx
				solArr(1,j) = REAL(j-1)*dx
				solArr(2,j) = phi(j)
			END DO
			label2(1) = "x_i"; label2(2) = "appSol"
			CALL PlotFigure(1, fileName, "x", "phi", label2, solArr)	
			
			! Computep exact solution (or manufactured solution) at t_f
			CALL ExactSolution(t_f, exSol)
			
			! Wirte exact solution on file
			WRITE(fileName, "(A,I0.2,A)") "exSol-",  i, ".dat"
			DO j = 1,nx
				solArr(2,j) = exSol(j)
			END DO
			label2(1) = "x_i"; label2(2) = "exSol"
			CALL PlotFigure(2, fileName, "x", "phi", label2, solArr)
			
			DEALLOCATE(phi, exSol, solArr, STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not deallocate phi, exSol, solArr!"
				STOP
			END IF

			! Refine grids for loop i+1
			CALL RefineLevel("next")
			WRITE(*,"(A)")

		END DO

	END SUBROUTINE ApproxSolution

END MODULE Approx_Solution
