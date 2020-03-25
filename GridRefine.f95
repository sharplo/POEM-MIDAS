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
	
		REAL :: discErr(4)
		REAL, ALLOCATABLE :: exSol(:), phi(:), errArr(:,:), locArr(:,:)
		INTEGER :: errorFlag, i, j
		CHARACTER(LEN=8) :: label2(2), label4(4)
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

			ALLOCATE(exSol(nx), phi(nx), STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not allocate exSol, phi!"
				STOP
			END IF

			! Read approximate solution from file
			WRITE(fileName, "(A,I0.2,A)") "appSol-",  i, ".dat"
			phi(:) = ReadSol(1, fileName, nx)

			! Read exact solution from file
			WRITE(fileName, "(A,I0.2,A)") "exSol-",  i, ".dat"
			exSol(:) = ReadSol(2, fileName, nx)
			
			! Calculate the difference between approximate and manufactured solution
			discErr(:) = ErrorNorms(nx, phi, exSol, .FALSE.)

			! Store the error norms for plotting later
			errArr(1,i) = LOG10(dt)
			errArr(2,i) = LOG10(discErr(1))
			errArr(3,i) = LOG10(discErr(2))
			errArr(4,i) = LOG10(discErr(3))
			locArr(1,i) = errArr(1,i)
			locArr(2,i) = (discErr(4)-1.)*dx
		
			WRITE(*,"(3(A,1X,E13.6,1X))") &
				"L1 = ", discErr(1), "L2 = ", discErr(2), "L8 = ", discErr(3)

			DEALLOCATE(exSol, phi, STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not deallocate exSol, phi!"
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
			errArr(:,:), locArr(:,:), solArr(:,:)
		INTEGER :: errorFlag, i, j
		CHARACTER(LEN=8) :: label2(2), label4(4)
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

			ALLOCATE(phi_1(nx), phi_es(nx), p_es(nx), solArr(2,nx), STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not allocate phi_1,es, p_es, solArr!"
				STOP
			END IF

			!! Read approximate solution from file
			! Level 1
			WRITE(fileName, "(A,I0.2,A)") "appSol-",  i, ".dat"
			phi_1(:) = ReadSol(1, fileName, nx)
		
			! Level 2
			CALL RefineLevel(scheme, "next")
			WRITE(fileName, "(A,I0.2,A)") "appSol-",  i+1, ".dat"
			ALLOCATE(phi_2(nx), STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not allocate phi_2!"
				STOP
			END IF
			phi_2(:) = ReadSol(2, fileName, nx)

			! Level 3
			CALL RefineLevel(scheme, "next")
			WRITE(fileName, "(A,I0.2,A)") "appSol-",  i+2, ".dat"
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
			
			! Write estimated exact solution on file
			WRITE(fileName, "(A,I0.2,A)") "richSol-",  i, ".dat"
			DO j = 1,nx
				solArr(1,j) = REAL(j-1)*dx
				solArr(2,j) = phi_es(j)
			END DO
			label2(1) = "x_i"; label2(2) = "richSol"
			CALL PlotFigure(4, fileName, "x", "phi", label2, solArr)	
			
			! Write estimated order p on file
			WRITE(fileName, "(A,I0.2,A)") "p_es-",  i, ".dat"
			DO j = 1,nx
				solArr(2,j) = p_es(j)
			END DO
			label2(1) = "x_i"; label2(2) = "p_es"
			CALL PlotFigure(4, fileName, "x", "p_es", label2, solArr)	
			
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

			DEALLOCATE(phi_1, phi_2, phi_3, phi_es, p_es, solArr, STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not deallocate phi's, p_es, solArr!"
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
	
		REAL :: discErr(4), esDif(4)
		REAL, ALLOCATABLE :: phi_1(:), phi_2(:), phi_3(:), phi_es(:), coef(:,:), &
			errArr(:,:), locArr(:,:), solArr(:,:), c1Arr(:,:), c2Arr(:,:), &
			richSol(:), p_es(:), difArr(:,:)
		INTEGER :: errorFlag, i, j
		CHARACTER(LEN=8) :: label2(2), label4(4)
		CHARACTER(LEN=14) :: fileName

		sigma = sigma_i
		nx = nx_i
		dx = length/nx
		dt = sigma*dx/a_adv

		ALLOCATE(errArr(4,pt), locArr(2,pt), c1Arr(2,pt), c2Arr(2,pt), difArr(4,pt), &
			STAT=errorFlag)
		IF (errorFlag /= 0) THEN
			WRITE(*,*) "Error: Could not allocate errArr, locArr, cArr!"
			STOP
		END IF

		DO i = 1, pt
			
			WRITE(*,"(A,1X,I2,1X,A,1X,I5,1X,A,1X,E12.6,1X,A,1X,E12.6)") &
				"Refinement level", i, "nx =", nx, "dt =", dt, "sigma =", sigma

			ALLOCATE(phi_1(nx), phi_es(nx), coef(2,nx), solArr(2,nx), richSol(nx), &
				p_es(nx), STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not allocate phi_1,es, coef, solArr!"
				STOP
			END IF

			!! Read approximate solution from file
			! Level 1
			WRITE(fileName, "(A,I0.2,A)") "appSol-",  i, ".dat"
			phi_1(:) = ReadSol(1, fileName, nx)
		
			! Level 2
			CALL RefineLevel(scheme, "next")
			WRITE(fileName, "(A,I0.2,A)") "appSol-",  i+1, ".dat"
			ALLOCATE(phi_2(nx), STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not allocate phi_2!"
				STOP
			END IF
			phi_2(:) = ReadSol(2, fileName, nx)

			! Level 3
			CALL RefineLevel(scheme, "next")
			WRITE(fileName, "(A,I0.2,A)") "appSol-",  i+2, ".dat"
			ALLOCATE(phi_3(nx), STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not allocate phi_3!"
				STOP
			END IF
			phi_3(:) = ReadSol(3, fileName, nx)

			! Step down to the original level
			CALL RefineLevel(scheme, "prev")
			CALL RefineLevel(scheme, "prev")
		
			! Estimate exact solution using 2 coefficients and specified p
			CALL Coef_2(scheme, 2., phi_1, phi_2, phi_3, phi_es, coef)
			
			! Write estimated exact solution on file
			WRITE(fileName, "(A,I0.2,A)") "coefSol-",  i, ".dat"
			DO j = 1,nx
				solArr(1,j) = REAL(j-1)*dx
				solArr(2,j) = phi_es(j)
			END DO
			label2(1) = "x_i"; label2(2) = "coefSol"
			CALL PlotFigure(4, fileName, "x", "phi", label2, solArr)	
			
			! Write coefficients on file
			WRITE(fileName, "(A,I0.2,A)") "c1-",  i, ".dat"
			DO j = 1,nx
				solArr(2,j) = coef(1,j)
			END DO
			label2(1) = "x_i"; label2(2) = "c1"
			CALL PlotFigure(7, fileName, "x", "coef", label2, solArr)	
			
			WRITE(fileName, "(A,I0.2,A)") "c2-",  i, ".dat"
			DO j = 1,nx
				solArr(2,j) = coef(2,j)*dt
			END DO
			label2(1) = "x_i"; label2(2) = "c2*dt"
			CALL PlotFigure(8, fileName, "x", "coef", label2, solArr)	
			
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

			! Calculate L2-norm of coefficients
			c1Arr(1,i) = LOG10(dt); c2Arr(1,i) = LOG10(dt)
			c1Arr(2,i) = 0; c2Arr(2,i) = 0
			DO j = 1,nx
				c1Arr(2,i) = c1Arr(2,i) + coef(1,j)*coef(1,j)
				c2Arr(2,i) = c2Arr(2,i) + coef(2,j)*coef(2,j)
			END DO
			c1Arr(2,i) = sqrt(c1Arr(2,i)/nx)
			c2Arr(2,i) = sqrt(c2Arr(2,i)/nx)

			! Estimate phi by Richardson extrapolation with local order of accuracy p
			CALL Extrapolation(scheme, phi_1, phi_2, phi_3, richSol, p_es)
		
			esDif(:) = ErrorNorms(nx, richSol, phi_es, .FALSE.)
			difArr(1,i) = LOG10(dt)
			difArr(2,i) = LOG10(esDif(1))
			difArr(3,i) = LOG10(esDif(2))
			difArr(4,i) = LOG10(esDif(3))

			DEALLOCATE(phi_1, phi_2, phi_3, phi_es, coef, solArr, richSol, p_es, &
				STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not deallocate phi's, coef, solArr!"
				STOP
			END IF

			! Refine grids for loop i+1
			CALL RefineLevel(scheme, "next")
			WRITE(*,"(A)")

		END DO
	
		label4(1) = "dt"; label4(2) = "L1"; label4(3) = "L2"; label4(4) = "L8"
		label2(1) = "dt"; label2(2) = "L8"
		CALL PlotFigure(9, "XErr.dat", "log10(dt)", "log10(error)", label4, errArr)
		CALL PlotFigure(10, "XLoc.dat", "log10(dt)", "x", label2, locArr)
		label2(1) = "dt"; label2(2) = "c1"
		CALL PlotFigure(11, "c1norm.dat", "log10(dt)", "L2", label2, c1Arr)
		label2(1) = "dt"; label2(2) = "c2"
		CALL PlotFigure(12, "c2norm.dat", "log10(dt)", "L2", label2, c2Arr)
		CALL PlotFigure(13, "esDif.dat", "log10(dt)", "log10(dif)", label4, difArr)

	END SUBROUTINE CoefGRS

END MODULE Grid_Refinement_Study
