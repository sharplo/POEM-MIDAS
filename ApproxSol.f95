MODULE Approx_Solution

	USE Input_Output
	USE Calculate_Exact
	USE Dynamics
	USE Refinement_Tools

CONTAINS

	SUBROUTINE ApproxSolution(sublevel)

		IMPLICIT NONE

		INTEGER, INTENT(IN) :: sublevel

		REAL, ALLOCATABLE :: phi(:), exSol(:), solArr(:,:)
		INTEGER :: errorFlag, i, j, l
		CHARACTER(LEN=10) :: axes(2), label1(1)
		CHARACTER(LEN=20) :: fileName

		sigma = sigma_i
		nx = nx_i
		dx = x_f/nx
		dt = sigma*dx/a_adv

		WRITE(*,"(A,1X,I6,1X,A,1X,E12.6,1X,A,1X,E12.6)") &
			"Initially, nx =", nx, "dt =", dt, "sigma =", sigma
		WRITE(*,"(A)")
		IF (sigma > 2.) THEN
			WRITE(*,*) "CFL number greater than 2 will lead to instability!"
			STOP
		END IF

		DO i = 1, pt
			
			DO l = 1, sublevel

			WRITE(*,"(A,1X,I2,1X,A,1X,I6,1X,A,1X,E12.6,1X,A,1X,E12.6)") &
				"Refinement level", i, "nx =", nx, "dt =", dt, "sigma =", sigma
			WRITE(*,*) "sublevel", l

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
			ELSE IF (numSch == "EU") THEN
				CALL EU_U1(phi)
			ELSE
				WRITE(*,*) "Error: numSch has no this option!"
				STOP
			END IF

			! Write approximate solution on file
			WRITE(fileName, "(A,I0.2,A,I1,A)") "appSol-",  i, "-", l, ".dat"
			DO j = 1,nx
				solArr(1,j) = REAL(j-1)*dx
				solArr(2,j) = phi(j)
			END DO
			axes(1) = "x"; axes(2) = "phi"
			label1(1) = "approx"
			CALL PlotFigure(1, fileName, "", axes, label1, solArr)
			
			! Computep exact solution (or manufactured solution) at t_f
			CALL ExactSolution(t_f, exSol)
			
			! Wirte exact solution on file
			WRITE(fileName, "(A,I0.2,A)") "exSol-",  i, ".dat"
			DO j = 1,nx
				solArr(2,j) = exSol(j)
			END DO
			label1(1) = "exact"
			CALL PlotFigure(2, fileName, "", axes, label1, solArr)
			
			DEALLOCATE(phi, exSol, solArr, STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not deallocate phi, exSol, solArr!"
				STOP
			END IF

			! Refine sublevel
			CALL RefineLevel("next")

			END DO
			
			! Refine sublevel to original
			DO l = 1, sublevel
				CALL RefineLevel("prev")
			END DO

			! Refine grids for loop i+1
			CALL RefineBigLevel("next")
			WRITE(*,"(A)")

		END DO

	END SUBROUTINE ApproxSolution

END MODULE Approx_Solution
