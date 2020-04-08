MODULE Estimated_Exact_Solution
	
	USE Input_Output
	USE Calculate_Exact
	USE Refinement_Tools

CONTAINS

	SUBROUTINE RichSolution()

		IMPLICIT NONE

		REAL, ALLOCATABLE :: phi_es(:), p_es(:), solArr(:,:)
		INTEGER :: errorFlag, i, j
		CHARACTER(LEN=8) :: label2(2), label4(4)
		CHARACTER(LEN=20) :: fileName

		sigma = sigma_i
		nx = nx_i
		dx = length/nx
		dt = sigma*dx/a_adv

		DO i = 1, pt
			
			WRITE(*,"(A,1X,I2,1X,A,1X,I5,1X,A,1X,E12.6,1X,A,1X,E12.6)") &
				"Refinement level", i, "nx =", nx, "dt =", dt, "sigma =", sigma

			ALLOCATE(phi_es(nx), p_es(nx), solArr(2,nx), &
				STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not allocate phi_es, p_es, solArr!"
				STOP
			END IF

			! Estimate phi by Richardson extrapolation with local order of accuracy p
			CALL Extrapolation(i, phi_es, p_es)
			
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
			
			DEALLOCATE(phi_es, p_es, solArr, STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not deallocate phi_es, p_es, solArr!"
				STOP
			END IF

			! Refine grids for loop i+1
			CALL RefineLevel("next")
			WRITE(*,"(A)")

		END DO
	
	END SUBROUTINE RichSolution

	SUBROUTINE CoefSolution(p_exp)

		IMPLICIT NONE

		INTEGER, INTENT(IN) :: p_exp
	
		REAL, ALLOCATABLE :: phi_es(:), coef(:,:), solArr(:,:)
		INTEGER :: errorFlag, i, j
		CHARACTER(LEN=8) :: label2(2)
		CHARACTER(LEN=20) :: fileName

		sigma = sigma_i
		nx = nx_i
		dx = length/nx
		dt = sigma*dx/a_adv

		DO i = 1, pt
			
			WRITE(*,"(A,1X,I2,1X,A,1X,I5,1X,A,1X,E12.6,1X,A,1X,E12.6)") &
				"Refinement level", i, "nx =", nx, "dt =", dt, "sigma =", sigma

			ALLOCATE(phi_es(nx), coef(2,nx), solArr(2,nx), STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not allocate phi_es, coef, solArr!"
				STOP
			END IF

			! Estimate exact solution using 2 coefficients and specified p_exp
			CALL Coef_2(i, p_exp, phi_es, coef)
			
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
			
			DEALLOCATE(phi_es, coef, solArr, STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not deallocate phi_es, coef, solArr!"
				STOP
			END IF

			! Refine grids for loop i+1
			CALL RefineLevel("next")
			WRITE(*,"(A)")

		END DO
	
	END SUBROUTINE CoefSolution

	SUBROUTINE CoefSolution_5()

		IMPLICIT NONE

		REAL, ALLOCATABLE :: coef(:,:), solArr(:,:)
		INTEGER :: errorFlag, i, j
		CHARACTER(LEN=8) :: label2(2)
		CHARACTER(LEN=20) :: fileName

		sigma = sigma_i
		nx = nx_i
		dx = length/nx
		dt = sigma*dx/a_adv

		DO i = 1, pt
			
			WRITE(*,"(A,1X,I2,1X,A,1X,I5,1X,A,1X,E12.6,1X,A,1X,E12.6)") &
				"Refinement level", i, "nx =", nx, "dt =", dt, "sigma =", sigma

			ALLOCATE(coef(6,nx), solArr(2,nx), STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not allocate coef, solArr!"
				STOP
			END IF

			! Estimate exact solution using 5 coefficients and specified p_exp
			CALL Coef_5(i, coef)

			! Write estimated exact solution on file
			WRITE(fileName, "(A,I0.2,A)") "coef5Sol-", i, ".dat"
			DO j = 1,nx
				solArr(1,j) = REAL(j-1)*dx
				solArr(2,j) = coef(1,j)
			END DO
			label2(1) = "x_i"; label2(2) = "coef5Sol"
			CALL PlotFigure(4, fileName, "x", "phi", label2, solArr)	
			
			! Write coefficients on file
			WRITE(fileName, "(A,I0.2,A)") "c10-", i, ".dat"
			DO j = 1,nx
				solArr(2,j) = coef(2,j)
			END DO
			label2(1) = "x_i"; label2(2) = "10"
			CALL PlotFigure(7, fileName, "x", "coef", label2, solArr)	
			
			WRITE(fileName, "(A,I0.2,A)") "c01-", i, ".dat"
			DO j = 1,nx
				solArr(2,j) = coef(3,j)
			END DO
			label2(1) = "x_i"; label2(2) = "01"
			CALL PlotFigure(8, fileName, "x", "coef", label2, solArr)	

			WRITE(fileName, "(A,I0.2,A)") "c11-", i, ".dat"
			DO j = 1,nx
				solArr(2,j) = coef(4,j)
			END DO
			label2(1) = "x_i"; label2(2) = "11"
			CALL PlotFigure(9, fileName, "x", "coef", label2, solArr)	

			WRITE(fileName, "(A,I0.2,A)") "c20-", i, ".dat"
			DO j = 1,nx
				solArr(2,j) = coef(5,j)
			END DO
			label2(1) = "x_i"; label2(2) = "20"
			CALL PlotFigure(10, fileName, "x", "coef", label2, solArr)	

			WRITE(fileName, "(A,I0.2,A)") "c02-", i, ".dat"
			DO j = 1,nx
				solArr(2,j) = coef(6,j)
			END DO
			label2(1) = "x_i"; label2(2) = "02"
			CALL PlotFigure(11, fileName, "x", "coef", label2, solArr)	

			DEALLOCATE(coef, solArr, STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not deallocate coef, solArr!"
				STOP
			END IF

			! Refine grids for loop i+1
			CALL RefineLevel("next")
			WRITE(*,"(A)")

		END DO
	
	END SUBROUTINE CoefSolution_5

END MODULE Estimated_Exact_Solution
