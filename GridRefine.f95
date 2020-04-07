MODULE Grid_Refinement_Study
	
	USE Input_Output
	USE Exact_Solution
	USE Measurements
	USE Refinement_Tools

CONTAINS

	SUBROUTINE NormalGRS()

		IMPLICIT NONE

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
			CALL RefineLevel("next")
			WRITE(*,"(A)")

		END DO
	
		label4(1) = "dt"; label4(2) = "L1"; label4(3) = "L2"; label4(4) = "L8"
		label2(1) = "dt"; label2(2) = "L8"
		CALL PlotFigure(3, "XErr.dat", "log(dt)", "log(error)", label4, errArr)
		CALL PlotFigure(4, "XLoc.dat", "log(dt)", "x", label2, locArr)

	END SUBROUTINE NormalGRS
	
	SUBROUTINE RichGRS()

		IMPLICIT NONE

		REAL :: discErr(4)
		REAL, ALLOCATABLE :: phi_1(:), phi_2(:), phi_3(:), phi_es(:), p_es(:), &
			exSol(:), errArr(:,:), locArr(:,:), solArr(:,:)
		INTEGER :: errorFlag, i, j
		CHARACTER(LEN=8) :: label2(2), label4(4)
		CHARACTER(LEN=20) :: fileName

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

			ALLOCATE(phi_1(nx), phi_es(nx), p_es(nx), exSol(nx), solArr(2,nx), &
				STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not allocate phi_1,es, p_es, solArr!"
				STOP
			END IF

			! Read exact solution from file
			WRITE(fileName, "(A,I0.2,A)") "exSol-",  i, ".dat"
			exSol(:) = ReadSol(2, fileName, nx)
			
			!! Read approximate solution from file
			! Level 1
			WRITE(fileName, "(A,I0.2,A)") "appSol-",  i, ".dat"
			phi_1(:) = ReadSol(1, fileName, nx)
		
			! Level 2
			CALL RefineLevel("next")
			WRITE(fileName, "(A,I0.2,A)") "appSol-",  i+1, ".dat"
			ALLOCATE(phi_2(nx), STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not allocate phi_2!"
				STOP
			END IF
			phi_2(:) = ReadSol(2, fileName, nx)

			! Level 3
			CALL RefineLevel("next")
			WRITE(fileName, "(A,I0.2,A)") "appSol-",  i+2, ".dat"
			ALLOCATE(phi_3(nx), STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not allocate phi_3!"
				STOP
			END IF
			phi_3(:) = ReadSol(3, fileName, nx)

			! Step down to the original level
			CALL RefineLevel("prev")
			CALL RefineLevel("prev")
		
			! Estimate phi by Richardson extrapolation with local order of accuracy p
			CALL Extrapolation(phi_1, phi_2, phi_3, phi_es, p_es)
			
			! Calculate the difference between approximate and estimated exact solution
			discErr(:) = ErrorNorms(nx, phi_1, phi_es, .FALSE.)
!			discErr(:) = ErrorNorms(nx, exSol, phi_es, .FALSE.)

			! Store the error norms for plotting later
			errArr(1,i) = LOG10(dt)
			errArr(2,i) = LOG10(discErr(1))
			errArr(3,i) = LOG10(discErr(2))
			errArr(4,i) = LOG10(discErr(3))
			locArr(1,i) = errArr(1,i)
			locArr(2,i) = (discErr(4)-1.)*dx
		
			WRITE(*,"(3(A,1X,E13.6,1X))") &
				"L1 = ", discErr(1), "L2 = ", discErr(2), "L8 = ", discErr(3)

			! Write estimated exact solution on file
			WRITE(fileName, "(A,I0.2,A)") "richSol-", i, ".dat"
			DO j = 1,nx
				solArr(1,j) = REAL(j-1)*dx
				solArr(2,j) = phi_es(j)
			END DO
			label2(1) = "x_i"; label2(2) = "richSol"
			CALL PlotFigure(4, fileName, "x", "phi", label2, solArr)	
			
			! Write estimated order p on file
			WRITE(fileName, "(A,I0.2,A)") "p_es-", i, ".dat"
			DO j = 1,nx
				solArr(2,j) = p_es(j)
			END DO
			label2(1) = "x_i"; label2(2) = "p_es"
			CALL PlotFigure(4, fileName, "x", "p_es", label2, solArr)	
			
			DEALLOCATE(phi_1, phi_2, phi_3, phi_es, p_es, exSol, solArr, &
				STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not deallocate phi's, p_es, solArr!"
				STOP
			END IF

			! Refine grids for loop i+1
			CALL RefineLevel("next")
			WRITE(*,"(A)")

		END DO
	
!		label4(1) = "dt"; label4(2) = "L1-r"; label4(3) = "L2-r"; label4(4) = "L8-r"
		label4(1) = "dt"; label4(2) = "L1"; label4(3) = "L2"; label4(4) = "L8"
		label2(1) = "dt"; label2(2) = "L8"
		CALL PlotFigure(3, "XErr.dat", "log(dt)", "log(error)", label4, errArr)
		CALL PlotFigure(4, "XLoc.dat", "log(dt)", "x", label2, locArr)

	END SUBROUTINE RichGRS

	SUBROUTINE CoefGRS(p_exp)

		IMPLICIT NONE

		INTEGER, INTENT(IN) :: p_exp
	
		REAL :: discErr(4), esErr(4)
		REAL, ALLOCATABLE :: phi_1(:), phi_2(:), phi_3(:), phi_es(:), exSol(:), &
			coef(:,:), errArr(:,:), locArr(:,:), solArr(:,:), c1Arr(:,:), c2Arr(:,:), &
			esArr(:,:)
		INTEGER :: errorFlag, i, j
		CHARACTER(LEN=8) :: label2(2), label4(4)
		CHARACTER(LEN=20) :: fileName

		sigma = sigma_i
		nx = nx_i
		dx = length/nx
		dt = sigma*dx/a_adv

		ALLOCATE(errArr(4,pt), locArr(2,pt), c1Arr(2,pt), c2Arr(2,pt), esArr(4,pt), &
			STAT=errorFlag)
		IF (errorFlag /= 0) THEN
			WRITE(*,*) "Error: Could not allocate errArr, locArr, cArr!"
			STOP
		END IF

		DO i = 1, pt
			
			WRITE(*,"(A,1X,I2,1X,A,1X,I5,1X,A,1X,E12.6,1X,A,1X,E12.6)") &
				"Refinement level", i, "nx =", nx, "dt =", dt, "sigma =", sigma

			ALLOCATE(phi_1(nx), phi_es(nx), exSol(nx), coef(2,nx), solArr(2,nx), &
				STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not allocate phi_1,es, coef, solArr!"
				STOP
			END IF

			! Read exact solution from file
			WRITE(fileName, "(A,I0.2,A)") "exSol-",  i, ".dat"
			exSol(:) = ReadSol(2, fileName, nx)
			
			!! Read approximate solution from file
			! Level 1
			WRITE(fileName, "(A,I0.2,A)") "appSol-",  i, ".dat"
			phi_1(:) = ReadSol(1, fileName, nx)
		
			! Level 2
			CALL RefineLevel("next")
			WRITE(fileName, "(A,I0.2,A)") "appSol-",  i+1, ".dat"
			ALLOCATE(phi_2(nx), STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not allocate phi_2!"
				STOP
			END IF
			phi_2(:) = ReadSol(2, fileName, nx)

			! Level 3
			CALL RefineLevel("next")
			WRITE(fileName, "(A,I0.2,A)") "appSol-",  i+2, ".dat"
			ALLOCATE(phi_3(nx), STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not allocate phi_3!"
				STOP
			END IF
			phi_3(:) = ReadSol(3, fileName, nx)

			! Step down to the original level
			CALL RefineLevel("prev")
			CALL RefineLevel("prev")
		
			! Estimate exact solution using 2 coefficients and specified p
			CALL Coef_2(p_exp, phi_1, phi_2, phi_3, phi_es, coef)
			
			! Calculate the difference between approximate and estimated exact solution
			discErr(:) = ErrorNorms(nx, phi_1, phi_es, .FALSE.)
			
			! Calculate the difference between estimated and real exact solutions
			esErr(:) = ErrorNorms(nx, phi_es, exSol, .FALSE.)
			
			! Store the error norms for plotting later
			errArr(1,i) = LOG10(dt)
			errArr(2,i) = LOG10(discErr(1))
			errArr(3,i) = LOG10(discErr(2))
			errArr(4,i) = LOG10(discErr(3))
			locArr(1,i) = errArr(1,i)
			locArr(2,i) = (discErr(4)-1.)*dx
		
			esArr(1,i) = LOG10(dt)
			esArr(2,i) = LOG10(esErr(1))
			esArr(3,i) = LOG10(esErr(2))
			esArr(4,i) = LOG10(esErr(3))

			WRITE(*,"(3(A,1X,E13.6,1X))") &
				"L1 = ", discErr(1), "L2 = ", discErr(2), "L8 = ", discErr(3)

			! Write estimated exact solution on file
			WRITE(fileName, "(A,I0.2,A)") "coefSol-", i, ".dat"
			DO j = 1,nx
				solArr(1,j) = REAL(j-1)*dx
				solArr(2,j) = phi_es(j)
			END DO
			label2(1) = "x_i"; label2(2) = "coefSol"
			CALL PlotFigure(4, fileName, "x", "phi", label2, solArr)	
			
			! Write coefficients on file
			WRITE(fileName, "(A,I0.2,A)") "c1-", i, ".dat"
			DO j = 1,nx
				solArr(2,j) = coef(1,j)
			END DO
			label2(1) = "x_i"
			WRITE(label2(2), "(A,I1,A,I1)") "c", p_exp, "*dt^", p_exp
			CALL PlotFigure(7, fileName, "x", "coef", label2, solArr)	
			
			WRITE(fileName, "(A,I0.2,A)") "c2-", i, ".dat"
			DO j = 1,nx
				solArr(2,j) = coef(2,j)
			END DO
			label2(1) = "x_i"
			WRITE(label2(2), "(A,I1,A,I1)") "c", p_exp+1, "*dt^", p_exp+1
			CALL PlotFigure(8, fileName, "x", "coef", label2, solArr)	
			
			! Calculate L2-norm of coefficients
			c1Arr(1,i) = LOG10(dt); c2Arr(1,i) = LOG10(dt)
			c1Arr(2,i) = 0; c2Arr(2,i) = 0
			DO j = 1,nx
				c1Arr(2,i) = c1Arr(2,i) + coef(1,j)*coef(1,j)
				c2Arr(2,i) = c2Arr(2,i) + coef(2,j)*coef(2,j)
			END DO
			c1Arr(2,i) = LOG10(SQRT(c1Arr(2,i)/nx))
			c2Arr(2,i) = LOG10(SQRT(c2Arr(2,i)/nx))

			DEALLOCATE(phi_1, phi_2, phi_3, phi_es, exSol, coef, solArr, &
				STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not deallocate phi's, coef, solArr!"
				STOP
			END IF

			! Refine grids for loop i+1
			CALL RefineLevel("next")
			WRITE(*,"(A)")

		END DO
	
		label4(1) = "dt"; label4(2) = "L1"; label4(3) = "L2"; label4(4) = "L8"
		label2(1) = "dt"; label2(2) = "L8"
		CALL PlotFigure(9, "XErr.dat", "log(dt)", "log(error)", label4, errArr)
		CALL PlotFigure(10, "XLoc.dat", "log(dt)", "x", label2, locArr)
		
		label2(1) = "x_i"; WRITE(label2(2), "(A,I1,A,I1)") "c", p_exp, "*dt^", p_exp
		CALL PlotFigure(11, "c1norm.dat", "log(dt)", "log(L2)", label2, c1Arr)
		label2(1) = "x_i"; WRITE(label2(2), "(A,I1,A,I1)") "c", p_exp+1, "*dt^", p_exp+1
		CALL PlotFigure(12, "c2norm.dat", "log(dt)", "log(L2)", label2, c2Arr)
		label4(1) = "dt"; label4(2) = "L1-c"; label4(3) = "L2-c"; label4(4) = "L8-c"
		CALL PlotFigure(13, "esErr.dat", "log(dt)", "log(error)", label4, esArr)

	END SUBROUTINE CoefGRS

END MODULE Grid_Refinement_Study
