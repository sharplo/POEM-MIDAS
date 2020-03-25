MODULE Grid_Refinement_Study
	
	USE Input_Output
	USE Exact_Solution
	USE Measurements
	USE Refinement_Tools

CONTAINS

	SUBROUTINE NormalGRS(init, scheme)

		IMPLICIT NONE

		CHARACTER(LEN=5), INTENT(IN) :: init
		CHARACTER(LEN=1), INTENT(IN) :: scheme
	
		REAL :: x_adv, discErr(4)
		REAL, ALLOCATABLE :: manSol(:), phi(:), errArr(:,:), locArr(:,:), solArr(:,:)
		INTEGER :: errorFlag, i, j
		CHARACTER(LEN=6) :: label2(2), label3(3), label4(4)
		CHARACTER(LEN=14) :: fileName

		sigma = sigma_i
		nx = nx_i
		dx = length/nx
		dt = sigma*dx/a_adv

		ALLOCATE(errArr(4,pt), locArr(2,pt), STAT=errorFlag)
		IF (errorFlag /= 0) THEN
			WRITE(*,*) "Error: Could not allocate errArr, locArr!"
			STOP
		END IF

		DO i = 1, pt
			
			WRITE(*,"(A,1X,I2,1X,A,1X,I5,1X,A,1X,E12.6,1X,A,1X,E12.6)") &
				"Refinement level", i, "nx =", nx, "dt =", dt, "sigma =", sigma

			ALLOCATE(manSol(nx), phi(nx), solArr(3,nx), STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not allocate manSol, phi, solArr!"
				STOP
			END IF

			! Read approximate solution from file
			WRITE(fileName, "(A,I0.2,A)") "phi_app-",  i, ".dat"
			phi(:) = ReadSol(1, fileName, nx)

			! Manufactured solution at t_f
			IF (TRIM(init) == "cos") THEN
				DO j = 1,nx
					manSol(j) = 2. + cos(k*dx*REAL(j-1) - w*t_f)
				END DO
			ELSE IF (TRIM(init) == "gauss") THEN
				DO j = 1,nx
					x_adv = MODULO(dx*REAL(j-1) - a_adv*t_f, length)
					manSol(j) = 1./4. + 1./4.*exp(-30.*(x_adv - 1./2.)**2)
				END DO
			ELSE
				WRITE(*,*) "Error: init can only be 'cos' or 'gauss'!"
				STOP
			END IF
			
			! Calculate the difference between approximate and manufactured solution
			discErr(:) = ErrorNorms(nx, phi, manSol, .FALSE.)

			! Store the error norms for plotting later
			errArr(1,i) = LOG10(dt)
			errArr(2,i) = LOG10(discErr(1))
			errArr(3,i) = LOG10(discErr(2))
			errArr(4,i) = LOG10(discErr(3))
			locArr(1,i) = errArr(1,i)
			locArr(2,i) = (discErr(4)-1.)*dx
		
			WRITE(*,"(3(A,1X,E13.6,1X))") &
				"L1 = ", discErr(1), "L2 = ", discErr(2), "L8 = ", discErr(3)

			! Visualize approximate and manufactured solution
			IF (i == pt_vis) THEN
				DO j = 1,nx
					solArr(1,j) = REAL(j-1)*dx
					solArr(2,j) = manSol(j)
					solArr(3,j) = phi(j)
				END DO
				label3(1) = "x_i"; label3(2) = "manSol"; label3(3) = "appSol"
				CALL PlotFigure(1, "phi.dat", "x", "phi", label3, solArr)	
			END IF
			
			DEALLOCATE(manSol, phi, solArr, STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not deallocate manSol, phi, solArr!"
				STOP
			END IF

			! Refine grids for loop i+1
			CALL RefineLevel(scheme, "next")
			WRITE(*,"(A)")

		END DO
	
		label4(1) = "dt"; label4(2) = "L1"; label4(3) = "L2"; label4(4) = "L8"
		label2(1) = "dt"; label2(2) = "L8"
		CALL PlotFigure(3, "XErr.dat", "log10(dt)", "log10(error)", label4, errArr)
		CALL PlotFigure(4, "XLoc.dat", "log10(dt)", "x", label2, locArr)

	END SUBROUTINE NormalGRS
	
	SUBROUTINE RichGRS(init, scheme)

		IMPLICIT NONE

		CHARACTER(LEN=5), INTENT(IN) :: init
		CHARACTER(LEN=1), INTENT(IN) :: scheme
	
		REAL :: discErr(4)
		REAL, ALLOCATABLE :: phi_1(:), phi_2(:), phi_3(:), phi_es(:), p_es(:), &
			errArr(:,:), locArr(:,:), solArr(:,:), pArr(:,:)
		INTEGER :: errorFlag, i, j
		CHARACTER(LEN=6) :: label2(2), label3(3), label4(4)
		CHARACTER(LEN=14) :: fileName

		sigma = sigma_i
		nx = nx_i
		dx = length/nx
		dt = sigma*dx/a_adv

		ALLOCATE(errArr(4,pt), locArr(2,pt), STAT=errorFlag)
		IF (errorFlag /= 0) THEN
			WRITE(*,*) "Error: Could not allocate errArr, locArr!"
			STOP
		END IF

		DO i = 1, pt
			
			WRITE(*,"(A,1X,I2,1X,A,1X,I5,1X,A,1X,E12.6,1X,A,1X,E12.6)") &
				"Refinement level", i, "nx =", nx, "dt =", dt, "sigma =", sigma

			ALLOCATE(phi_1(nx), phi_es(nx), p_es(nx), solArr(3,nx), pArr(2,nx), &
				STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not allocate phi_1,es, p_es, Arr's!"
				STOP
			END IF

			!! Read approximate solution from file
			! Level 1
			WRITE(fileName, "(A,I0.2,A)") "phi_app-",  i, ".dat"
			phi_1(:) = ReadSol(1, fileName, nx)
		
			! Level 2
			CALL RefineLevel(scheme, "next")
			WRITE(fileName, "(A,I0.2,A)") "phi_app-",  i+1, ".dat"
			ALLOCATE(phi_2(nx), STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not allocate phi_2!"
				STOP
			END IF
			phi_2(:) = ReadSol(2, fileName, nx)

			! Level 3
			CALL RefineLevel(scheme, "next")
			WRITE(fileName, "(A,I0.2,A)") "phi_app-",  i+2, ".dat"
			ALLOCATE(phi_3(nx), STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not allocate phi_3!"
				STOP
			END IF
			phi_3(:) = ReadSol(3, fileName, nx)

			! Step down to the original level
			CALL RefineLevel(scheme, "prev")
			CALL RefineLevel(scheme, "prev")
		
			! Estimate phi by Richardson extrapolation with local order of accuracy p
			CALL Extrapolation(scheme, phi_1, phi_2, phi_3, phi_es, p_es)
			
			! Calculate the difference between approximate and estimated exact solution
			discErr(:) = ErrorNorms(nx, phi_1, phi_es, .FALSE.)

			! Store the error norms for plotting later
			errArr(1,i) = LOG10(dt)
			errArr(2,i) = LOG10(discErr(1))
			errArr(3,i) = LOG10(discErr(2))
			errArr(4,i) = LOG10(discErr(3))
			locArr(1,i) = errArr(1,i)
			locArr(2,i) = (discErr(4)-1.)*dx
		
			WRITE(*,"(3(A,1X,E13.6,1X))") &
				"L1 = ", discErr(1), "L2 = ", discErr(2), "L8 = ", discErr(3)

			! Visualize approximate and estimated exact solution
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
				label3(1) = "x_i"; label3(2) = "phi_1"; label3(3) = "phi_es"
				label2(1) = "x_i"; label2(2) = "p_es"
				CALL PlotFigure(1, "phi.dat", "x", "phi_es", label3, solArr)	
				CALL PlotFigure(2, "p_es.dat", "x", "p_es", label2, pArr)
			END IF
			
			DEALLOCATE(phi_1, phi_2, phi_3, phi_es, p_es, solArr, pArr, STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not deallocate phi's, p_es, Arr's!"
				STOP
			END IF

			! Refine grids for loop i+1
			CALL RefineLevel(scheme, "next")
			WRITE(*,"(A)")

		END DO
	
		label4(1) = "dt"; label4(2) = "L1"; label4(3) = "L2"; label4(4) = "L8"
		label2(1) = "dt"; label2(2) = "L8"
		CALL PlotFigure(3, "XErr.dat", "log10(dt)", "log10(error)", label4, errArr)
		CALL PlotFigure(4, "XLoc.dat", "log10(dt)", "x", label2, locArr)

	END SUBROUTINE RichGRS

	SUBROUTINE CoefGRS(init, scheme)

		IMPLICIT NONE

		CHARACTER(LEN=5), INTENT(IN) :: init
		CHARACTER(LEN=1), INTENT(IN) :: scheme
	
		REAL :: x_adv, discErr(4)
		REAL, ALLOCATABLE :: phi_1(:), phi_2(:), phi_3(:), phi_es(:), exSol(:), &
			coef(:,:), errArr(:,:), locArr(:,:), solArr(:,:), cArr(:,:), difArr(:,:)
		INTEGER :: errorFlag, i, j
		CHARACTER(LEN=6) :: label2(2), label3(3), label4(4)
		CHARACTER(LEN=14) :: fileName

		sigma = sigma_i
		nx = nx_i
		dx = length/nx
		dt = sigma*dx/a_adv

		ALLOCATE(errArr(4,pt), locArr(2,pt), STAT=errorFlag)
		IF (errorFlag /= 0) THEN
			WRITE(*,*) "Error: Could not allocate errArr, locArr!"
			STOP
		END IF

		DO i = 1, pt
			
			WRITE(*,"(A,1X,I2,1X,A,1X,I5,1X,A,1X,E12.6,1X,A,1X,E12.6)") &
				"Refinement level", i, "nx =", nx, "dt =", dt, "sigma =", sigma

			ALLOCATE(phi_1(nx), phi_es(nx), exSol(nx), coef(2,nx), &
				solArr(4,nx), cArr(3,nx), difArr(2,nx), STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not allocate phi_1,es, coef, Arr's!"
				STOP
			END IF

			!! Read approximate solution from file
			! Level 1
			WRITE(fileName, "(A,I0.2,A)") "phi_app-",  i, ".dat"
			phi_1(:) = ReadSol(1, fileName, nx)
		
			! Level 2
			CALL RefineLevel(scheme, "next")
			WRITE(fileName, "(A,I0.2,A)") "phi_app-",  i+1, ".dat"
			ALLOCATE(phi_2(nx), STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not allocate phi_2!"
				STOP
			END IF
			phi_2(:) = ReadSol(2, fileName, nx)

			! Level 3
			CALL RefineLevel(scheme, "next")
			WRITE(fileName, "(A,I0.2,A)") "phi_app-",  i+2, ".dat"
			ALLOCATE(phi_3(nx), STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not allocate phi_3!"
				STOP
			END IF
			phi_3(:) = ReadSol(3, fileName, nx)

			! Step down to the original level
			CALL RefineLevel(scheme, "prev")
			CALL RefineLevel(scheme, "prev")
		
			! Estimate phi by Richardson extrapolation with local order of accuracy p
			CALL LinearSystem(scheme, 1., phi_1, phi_2, phi_3, phi_es, coef)
			
			! Calculate the difference between approximate and estimated exact solution
			discErr(:) = ErrorNorms(nx, phi_1, phi_es, .FALSE.)

			! Store the error norms for plotting later
			errArr(1,i) = LOG10(dt)
			errArr(2,i) = LOG10(discErr(1))
			errArr(3,i) = LOG10(discErr(2))
			errArr(4,i) = LOG10(discErr(3))
			locArr(1,i) = errArr(1,i)
			locArr(2,i) = (discErr(4)-1.)*dx
		
			WRITE(*,"(3(A,1X,E13.6,1X))") &
				"L1 = ", discErr(1), "L2 = ", discErr(2), "L8 = ", discErr(3)

			! Visualize solutions
			IF (i == pt_vis) THEN

				! Exact solution at t_f
				IF (TRIM(init) == "cos") THEN
					DO j = 1,nx
						exSol(j) = 2. + cos(k*dx*REAL(j-1) - w*t_f)
					END DO
				ELSE IF (TRIM(init) == "gauss") THEN
					DO j = 1,nx
						x_adv = MODULO(dx*REAL(j-1) - a_adv*t_f, length)
						exSol(j) = 1./4. + 1./4.*exp(-30.*(x_adv - 1./2.)**2)
					END DO
				ELSE
					WRITE(*,*) "Error: init can only be 'cos' or 'gauss'!"
					STOP
				END IF

				! Write on files for plotting
				DO j = 1,nx
					solArr(1,j) = REAL(j-1)*dx
					solArr(2,j) = phi_1(j)
					solArr(3,j) = phi_es(j)
					solArr(4,j) = exSol(j)
				END DO
				label4(1) = "x_i"; label4(2) = "phi_1"
				label4(3) = "phi_es"; label4(4) = "exSol"
				CALL PlotFigure(1, "phi.dat", "x", "phi", label4, solArr)	
				
				DO j = 1,nx
					cArr(1,j) = REAL(j-1)*dx
					cArr(2,j) = coef(1,j)
					cArr(3,j) = coef(2,j)*dt
				END DO
				label3(1) = "x_i"; label3(2) = "C1"; label3(3) = "C2*dt"
				CALL PlotFigure(2, "coef.dat", "x", "magnitude", label3, cArr)
				
				DO j = 1,nx
					difArr(1,j) = REAL(j-1)*dx
					difArr(2,j) = phi_es(j) - exSol(j)
				END DO
				label2(1) = "x_i"; label2(2) = "es-ex"
				CALL PlotFigure(3, "err.dat", "x", "magnitude", label2, difArr)

			END IF
			
			DEALLOCATE(phi_1, phi_2, phi_3, phi_es, exSol, coef, &
				solArr, cArr, difArr, STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not deallocate phi's, coef, Arr's!"
				STOP
			END IF

			! Refine grids for loop i+1
			CALL RefineLevel(scheme, "next")
			WRITE(*,"(A)")

		END DO
	
		label4(1) = "dt"; label4(2) = "L1"; label4(3) = "L2"; label4(4) = "L8"
		label2(1) = "dt"; label2(2) = "L8"
		CALL PlotFigure(4, "XErr.dat", "log10(dt)", "log10(error)", label4, errArr)
		CALL PlotFigure(7, "XLoc.dat", "log10(dt)", "x", label2, locArr)

	END SUBROUTINE CoefGRS

END MODULE Grid_Refinement_Study
