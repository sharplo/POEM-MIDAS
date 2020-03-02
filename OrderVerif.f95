MODULE Order_Verification
	
	USE Input_Output
	USE Measurements
	USE Dynamics

CONTAINS

	SUBROUTINE GridRefinement(scheme)

		IMPLICIT NONE

		CHARACTER(LEN=1), INTENT(IN) :: scheme
	
		REAL :: time, discErr(4)
		REAL, ALLOCATABLE :: manSol(:), phi(:), errArr(:,:), locArr(:,:), solArr(:,:)
		INTEGER :: errorFlag, i, j
		CHARACTER(LEN=6) :: label1(3), label2(4), label3(2)

		sigma = sigma_i
		nx = nx_i
		dx = length/nx
		dt = sigma*dx/a_adv

		WRITE(*,"(A,1X,I5,1X,A,1X,F6.4,1X,A,1X,F18.16)") &
			"Initially, nx=", nx, "dt=", dt, "sigma=", sigma
		WRITE(*,"(A)")
		IF (sigma > 2.) THEN
			WRITE(*,*) "CFL number greater than 2 will lead to instability!"
			STOP
		END IF

		ALLOCATE(errArr(4,pt), locArr(2,pt), STAT=errorFlag)
		IF (errorFlag /= 0) THEN
			WRITE(*,*) "Error: Could not allocate errArr, locArr!"
			STOP
		END IF

		DO i = 1, pt
			
			WRITE(*,"(A,1X,I2,1X,A,1X,I5,1X,A,1X,F6.4,1X,A,1X,F18.16)") &
				"Refinement level", i, "nx=", nx, "dt=", dt, "sigma=", sigma

			ALLOCATE(manSol(nx), phi(nx), solArr(3,nx), STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not allocate manSol, phi, solArr!"
				STOP
			END IF

			! Initialize phi at time = 0, phi(x,0)
			DO j = 1,nx
!				phi(j) = 2. + cos(k*dx*REAL(j-1))
				phi(j) = 1./4. + 1./4.*exp(-30.*(dx*REAL(j-1) - 1./2.)**2)
			END DO

			! Evolve phi in time until t_f (stopped at time)
			CALL BeamWarming(phi, time)

			! Manufactured solution at t_f (precisely time)
			DO j = 1,nx
!				manSol(j) = 2. + cos(k*dx*REAL(j-1) - w*time) ! phi(x,t) = 2 + cos(kx-wt)
				manSol(j) = 1./4. + 1./4.*exp(-30.*(dx*REAL(j-1) - a_adv*time + 1./2.)**2)
			END DO
			
			! Calculate the difference between approximate solution and manufactured solution
			discErr(:) = ErrorNorms(nx, phi, manSol, .TRUE.)
			
			! Visualize approximate solution and manufactured solution
			IF (i == pt_vis) THEN
				DO j = 1,nx
					solArr(1,j) = REAL(j-1)*dx
					solArr(2,j) = manSol(j)
					solArr(3,j) = phi(j)
				END DO
				label1(1) = "x_i"; label1(2) = "manSol"; label1(3) = "appSol"
				CALL PlotFigure(1, "phi.dat", "x", "phi", label1, 3, nx, solArr)	
			END IF

			! Store the error norms for plotting later
			errArr(1,i) = LOG10(dt)
			errArr(2,i) = LOG10(discErr(1))
			errArr(3,i) = LOG10(discErr(2))
			errArr(4,i) = LOG10(discErr(3))
			locArr(1,i) = errArr(1,i)
			locArr(2,i) = (discErr(4)-1.)*dx
			
			DEALLOCATE(manSol, phi, solArr, STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not deallocate manSol, phi, solArr!"
				STOP
			END IF

			! Refine grids for loop i+1
			CALL RefineLevel(scheme, "next")
			WRITE(*,"(A)")

		END DO
	
		label2(1) = "dt"; label2(2) = "L1"; label2(3) = "L2"; label2(4) = "Inf"
		label3(1) = "dt"; label3(2) = "Inf"
		CALL PlotFigure(3, "XErr.dat", "log10(dt)", "log10(error)", label2, 4, pt, errArr)
		CALL PlotFigure(4, "XLoc.dat", "log10(dt)", "x", label3, 2, pt, locArr)
		
	END SUBROUTINE GridRefinement

END MODULE Order_Verification
