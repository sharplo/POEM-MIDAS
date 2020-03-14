MODULE Richardson_Extrapolation
	
	USE Input_Output
	USE Exact_Solution
	USE Refinement_Tools
	USE Measurements
	USE Dynamics

CONTAINS

	SUBROUTINE RichardsonGRS(scheme)

		IMPLICIT NONE
	
		CHARACTER(LEN=1), INTENT(IN) :: scheme
	
		REAL :: x_adv, time, discErr(4)
		REAL, ALLOCATABLE :: phi_1(:), phi_2(:), phi_3(:), phi_es(:), p_es(:), &
			errArr(:,:), locArr(:,:), solArr(:,:), pArr(:,:)
		INTEGER :: errorFlag, i, j
		CHARACTER(LEN=6) :: label1(3), label2(4), label3(2)

		sigma = sigma_i
		nx = nx_i
		dx = length/nx
		dt = sigma*dx/a_adv

		WRITE(*,"(A,1X,I5,1X,A,1X,E13.6,1X,A,1X,E13.6)") &
			"Initially, nx=", nx, "dt=", dt, "sigma=", sigma
		WRITE(*,"(A)")
		IF (sigma > 2.) THEN
			WRITE(*,*) "CFL number greater than 2 will lead to instability!"
			STOP
		END IF

		ALLOCATE(phi_1(nx), phi_es(nx), p_es(nx), errArr(4,pt), locArr(2,pt), STAT=errorFlag)
		IF (errorFlag /= 0) THEN
			WRITE(*,*) "Error: Could not allocate phi_1, errArr, locArr!"
			STOP
		END IF

		! Prepare phi at level 1 and 2	
		! Level 1
		DO j = 1,nx
			phi_1(j) = 1./4. + 1./4.*exp(-30.*(dx*REAL(j-1) - 1./2.)**2)
		END DO
		CALL BeamWarming(phi_1)
	
		! Level 2
		CALL RefineLevel(scheme, "next")	
		ALLOCATE(phi_2(nx), STAT=errorFlag)
		IF (errorFlag /= 0) THEN
			WRITE(*,*) "Error: Could not allocate phi_2!"
			STOP
		END IF
		DO j = 1,nx
			phi_2(j) = 1./4. + 1./4.*exp(-30.*(dx*REAL(j-1) - 1./2.)**2)
		END DO
		CALL BeamWarming(phi_2)
		CALL RefineLevel(scheme, "prev")

		! Main loop
		DO i = 1, pt
			WRITE(*,"(A,1X,I2,1X,A,1X,I5,1X,A,1X,E13.6,1X,A,1X,E13.6)") &
				"Refinement level", i, "nx=", nx, "dt=", dt, "sigma=", sigma

			ALLOCATE(solArr(3,nx), pArr(2,nx), STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not allocate solArr, pArr!"
				STOP
			END IF

			! Level 3
			CALL RefineLevel(scheme, "next")
			CALL RefineLevel(scheme, "next")
			ALLOCATE(phi_3(nx), STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not allocate phi_3!"
				STOP
			END IF
			DO j = 1,nx
				phi_3(j) = 1./4. + 1./4.*exp(-30.*(dx*REAL(j-1) - 1./2.)**2)
			END DO
			CALL BeamWarming(phi_3)
			CALL RefineLevel(scheme, "prev")
			CALL RefineLevel(scheme, "prev")

			! Standard Richardson extrapolation to estimate phi by local order of accuracy p
			CALL Extrapolation(scheme, phi_1, phi_2, phi_3, phi_es, p_es)
			
			! Calculate the difference between approximate and estimated exact solution
			discErr(:) = ErrorNorms(nx, phi_1, phi_es, .FALSE.)
			
			! Visualize approximate and exact solution
			IF (i == pt_vis) THEN
				DO j = 1,nx
					solArr(1,j) = REAL(j-1)*dx
					solArr(2,j) = phi_1(j)
					solArr(3,j) = phi_es(j)
				END DO
				DO j = 1,nx
					pArr(1,j) = REAL(j-1)*dx
					pArr(2,j) = p_es(j)
				END DO
				label1(1) = "x_i"; label1(2) = "phi_1"; label1(3) = "phi_es"
				label3(1) = "x_i"; label3(2) = "p_es"
				CALL PlotFigure(1, "phi.dat", "x", "phi_es", label1, solArr)	
				CALL PlotFigure(2, "p_es.dat", "x", "p_es", label3, pArr)
			END IF

			! Store the error norms for plotting later
			errArr(1,i) = LOG10(dt)
			errArr(2,i) = LOG10(discErr(1))
			errArr(3,i) = LOG10(discErr(2))
			errArr(4,i) = LOG10(discErr(3))
			locArr(1,i) = errArr(1,i)
			locArr(2,i) = (discErr(4)-1.)*dx
			
			DEALLOCATE(phi_1, phi_es, p_es, solArr, pArr, STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not deallocate phi, p_es, solArr, pArr!"
				STOP
			END IF

			! Refine grids for loop i+1
			CALL RefineLevel(scheme, "next")

			! phi_2 -> phi_1, phi_3 -> phi_2
			ALLOCATE(phi_es(nx), STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not allocate phi_es!"
				STOP
			END IF
			
			CALL RefineLevel(scheme, "next")
			ALLOCATE(p_es(nx), STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not allocate p_es!"
				STOP
			END IF
			CALL RefineLevel(scheme, "prev")

			! Temporarily dummy arrays
			phi_es(:) = phi_2(:)
			p_es(:) = phi_3(:)

			DEALLOCATE(phi_2, phi_3, STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not deallocate phi_2,3!"
				STOP
			END IF

			ALLOCATE(phi_1(nx), STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not allocate phi_1!"
				STOP
			END IF
			
			CALL RefineLevel(scheme, "next")
			ALLOCATE(phi_2(nx), STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not allocate phi_2!"
				STOP
			END IF
			CALL RefineLevel(scheme, "prev")

			phi_1(:) = phi_es(:)
			phi_2(:) = p_es(:)
			
			WRITE(*,"(A)")

		END DO
	
		label2(1) = "dt"; label2(2) = "L1"; label2(3) = "L2"; label2(4) = "Inf"
		label3(1) = "dt"; label3(2) = "Inf"
		CALL PlotFigure(3, "XErr.dat", "log10(dt)", "log10(error)", label2, errArr)
		CALL PlotFigure(4, "XLoc.dat", "log10(dt)", "x", label3, locArr)

	END SUBROUTINE RichardsonGRS

END MODULE Richardson_Extrapolation
