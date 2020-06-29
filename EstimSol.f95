MODULE Estimated_Exact_Solution
	
	USE Input_Output
	USE Calculate_Exact
	USE Refinement_Tools
	USE Richardson_Extrapolation

CONTAINS

	SUBROUTINE RichSolution()

		IMPLICIT NONE

		REAL, ALLOCATABLE :: phi_es(:), p_es(:), solArr(:,:)
		INTEGER :: errorFlag, i, j
		CHARACTER(LEN=10) :: axes(2), label(1)
		CHARACTER(LEN=20) :: fileName

		sigma = sigma_i
		nx = nx_i
		dx = x_f/nx
		dt = sigma*dx/a_adv

		DO i = 1, pt
			
			WRITE(*,"(A,1X,I2,1X,A,1X,I6,1X,A,1X,E12.6,1X,A,1X,E12.6)") &
				"Refinement level", i, "nx =", nx, "dt =", dt, "sigma =", sigma

			ALLOCATE(phi_es(nx), p_es(nx), solArr(2,nx), STAT=errorFlag)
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
			axes(1) = "x"; axes(2) = "phi"
			label(1) = "rich"
			CALL PlotFigure(1, fileName, "", axes, label, solArr)	
			
			! Write estimated order p on file
			WRITE(fileName, "(A,I0.2,A)") "p_es-", i, ".dat"
			DO j = 1,nx
				solArr(2,j) = p_es(j)
			END DO
			axes(2) = "p_es"
			label(1) = "p_es"
			CALL PlotFigure(2, fileName, "", axes, label, solArr)	
			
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

	SUBROUTINE CompleteRichSolution()

		IMPLICIT NONE

		REAL, ALLOCATABLE :: phi_es(:), solArr(:,:)
		INTEGER :: errorFlag, i, j
		CHARACTER(LEN=10) :: axes(2), label(1)
		CHARACTER(LEN=20) :: fileName

		sigma = sigma_i
		nx = nx_i
		dx = x_f/nx
		dt = sigma*dx/a_adv

		DO i = 1, pt
			
			WRITE(*,"(A,1X,I2,1X,A,1X,I6,1X,A,1X,E12.6,1X,A,1X,E12.6)") &
				"Refinement level", i, "nx =", nx, "dt =", dt, "sigma =", sigma

			! Refine grid to the next level
			CALL RefineLevel("next")
			
			ALLOCATE(phi_es(nx), solArr(2,nx), STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not allocate phi_es, solArr!"
				STOP
			END IF

			! Estimate phi by complete Richardson extrapolation
			CALL CompleteRich(i, phi_es)
			
			! Write estimated exact solution on file
			WRITE(fileName, "(A,I0.2,A)") "compSol-", i, ".dat"
			DO j = 1,nx
				solArr(1,j) = REAL(j-1)*dx
				solArr(2,j) = phi_es(j)
			END DO
			axes(1) = "x"; axes(2) = "phi"
			label(1) = "complt"
			CALL PlotFigure(1, fileName, "", axes, label, solArr)	
			
			DEALLOCATE(phi_es, solArr, STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not deallocate phi_es, solArr!"
				STOP
			END IF

			WRITE(*,"(A)")

		END DO
	
	END SUBROUTINE CompleteRichSolution

	SUBROUTINE CoefSolution_2(p_exp, study)

		IMPLICIT NONE

		INTEGER, INTENT(IN) :: p_exp
		CHARACTER(LEN=10), INTENT(IN) :: study
	
		REAL, ALLOCATABLE :: phi_es(:), coef(:,:), solArr(:,:)
		INTEGER :: errorFlag, i, j
		CHARACTER(LEN=10) :: axes(2), label(1)
		CHARACTER(LEN=20) :: fileName
		CHARACTER :: increName

		sigma = sigma_i
		nx = nx_i
		dx = x_f/nx
		dt = sigma*dx/a_adv

		DO i = 1, pt
			
			WRITE(*,"(A,1X,I2,1X,A,1X,I6,1X,A,1X,E12.6,1X,A,1X,E12.6)") &
				"Refinement level", i, "nx =", nx, "dt =", dt, "sigma =", sigma

			ALLOCATE(phi_es(nx), coef(2,nx), solArr(2,nx), STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not allocate phi_es, coef, solArr!"
				STOP
			END IF

			! Estimate exact solution using 2 coefficients and specified p_exp
			CALL Coef_2(i, p_exp, phi_es, coef)
			
			! Write estimated exact solution on file
			WRITE(fileName, "(A,I0.2,A)") "coefSol_2-", i, ".dat"
			DO j = 1,nx
				solArr(1,j) = REAL(j-1)*dx
				solArr(2,j) = phi_es(j)
			END DO
			axes(1) = "x"; axes(2) = "phi"
			label(1) = study
			CALL PlotFigure(1, fileName, "", axes, label, solArr)	
			
			! Write coefficients on file
			WRITE(fileName, "(2A,I0.2,A)") "c", "1-", i, ".dat"
			DO j = 1,nx
				solArr(2,j) = coef(1,j)
			END DO
			axes(2) = "coef_term"
			WRITE(label(1), "(A,I1,2A,I1)") cName, p_exp, "d", increName, p_exp
			CALL PlotFigure(2, fileName, "", axes, label, solArr)	
			
			WRITE(fileName, "(2A,I0.2,A)") "c", "2-", i, ".dat"
			DO j = 1,nx
				solArr(2,j) = coef(2,j)
			END DO
			WRITE(label(1), "(A,I1,2A,I1)") cName, p_exp+1, "d", increName, p_exp+1
			CALL PlotFigure(3, fileName, "", axes, label, solArr)	
			
			DEALLOCATE(phi_es, coef, solArr, STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not deallocate phi_es, coef, solArr!"
				STOP
			END IF

			! Refine grids for loop i+1
			CALL RefineLevel("next")
			WRITE(*,"(A)")

		END DO
	
	END SUBROUTINE CoefSolution_2

	SUBROUTINE CoefSolution_5()

		IMPLICIT NONE

		REAL, ALLOCATABLE :: coef(:,:), solArr(:,:)
		INTEGER :: errorFlag, i, j
		CHARACTER(LEN=10) :: axes(2), label1(1)
		CHARACTER(LEN=20) :: fileName
		CHARACTER(LEN=2) :: sub(5)

		sub(1) = "10"; sub(2) = "01"; sub(3) = "11"; sub(4) = "20"; sub(5) = "02"

		sigma = sigma_i
		nx = nx_i
		dx = x_f/nx
		dt = sigma*dx/a_adv

		DO i = 1, pt
			
			WRITE(*,"(A,1X,I2,1X,A,1X,I6,1X,A,1X,E12.6,1X,A,1X,E12.6)") &
				"Refinement level", i, "nx =", nx, "dt =", dt, "sigma =", sigma

			ALLOCATE(coef(6,nx), solArr(2,nx), STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not allocate coef, solArr!"
				STOP
			END IF

			! Estimate exact solution using 5 coefficients and specified p_exp
			CALL Coef_5(i, coef)

			! Write estimated exact solution on file
			WRITE(fileName, "(A,I0.2,A)") "coefSol_5-", i, ".dat"
			DO j = 1,nx
				solArr(1,j) = REAL(j-1)*dx
				solArr(2,j) = coef(1,j)
				coef(1,j) = solArr(1,j)
			END DO
			axes(1) = "x"; axes(2) = "phi"
			label1(1) = "sysC5"
			CALL PlotFigure(1, fileName, "", axes, label1, solArr)	
			
			! Write coefficients on file
			axes(2) = "coef_term"
			DO j = 1,5
				WRITE(fileName, "(A,A,A,I0.2,A)") "c", sub(j), "-", i, ".dat"
				solArr(2,:) = coef(j+1,:)
				label1(1) = sub(j)
				CALL PlotFigure(j+6, fileName, "", axes, label1, solArr)
			END DO
			
			WRITE(fileName, "(A,I0.2,A)") "cAll-", i, ".dat"
			CALL PlotFigure(2, fileName, "", axes, sub, coef)	
			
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

	SUBROUTINE CoefSolution_n(p_exp, nc, sub)

		IMPLICIT NONE

		INTEGER, INTENT(IN) :: p_exp, nc
		CHARACTER(LEN=2), INTENT(IN) :: sub(nc)

		REAL, ALLOCATABLE :: coef(:,:), solArr(:,:)
		INTEGER :: errorFlag, i, j
		CHARACTER(LEN=10) :: axes(2), label1(1), labelnc(nc)
		CHARACTER(LEN=20) :: fileName

		sigma = sigma_i
		nx = nx_i
		dx = x_f/nx
		dt = sigma*dx/a_adv

		DO i = 1, pt
			
			WRITE(*,"(A,1X,I2,1X,A,1X,I6,1X,A,1X,E12.6,1X,A,1X,E12.6)") &
				"Refinement level", i, "nx =", nx, "dt =", dt, "sigma =", sigma

			ALLOCATE(coef(nc+1,nx), solArr(2,nx), STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not allocate coef, solArr!"
				STOP
			END IF

			! Estimate exact solution using coefficients of order p_exp to n_ret
			CALL Coef_n(i, p_exp, nc, coef)

			! Write estimated exact solution on file
			WRITE(fileName, "(A,I0.2,A)") "coefSol_n-", i, ".dat"
			DO j = 1,nx
				solArr(1,j) = REAL(j-1)*dx
				solArr(2,j) = coef(1,j)
				coef(1,j) = solArr(1,j)
			END DO
			axes(1) = "x"; axes(2) = "phi"
			WRITE(label1(1), "(2A,I0.2)") "sys", cName, nc
			CALL PlotFigure(1, fileName, "", axes, label1, solArr)	
			
			! Write all coefficients on single file
			WRITE(fileName, "(A,I0.2,A)") "cAll-", i, ".dat"
			SELECT CASE (refine)
			CASE ("t")
				DO j = 1,nc
					WRITE(labelnc(j), "(4A)") cName, TRIM(sub(j)), "dt", TRIM(sub(j))
				END DO
			CASE ("c")
				DO j = 1,nc
					WRITE(labelnc(j), "(4A)") cName, TRIM(sub(j)), "dx", TRIM(sub(j))
				END DO
			CASE ("m")
				DO j = 1,nc
					WRITE(labelnc(j), "(6A)") &
						cName, sub(j), "dx", sub(j)(1:1), "dt", sub(j)(2:2)
				END DO
			CASE DEFAULT
				WRITE(*,*) "Error: Not written yet!"
				STOP
			END SELECT
			CALL PlotFigure(2, fileName, "", axes, labelnc, coef)	
			
			! Write coefficients separately on file
			axes(2) = "coef_term"
			DO j = 1,nc
				WRITE(fileName, "(3A,I0.2,A)") "c", TRIM(sub(j)), "-", i, ".dat"
				solArr(2,:) = coef(j+1,:)
				label1(1) = labelnc(j)
				CALL PlotFigure(j+6, fileName, "", axes, label1, solArr)
			END DO	
			
			DEALLOCATE(coef, solArr, STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not deallocate coef, solArr!"
				STOP
			END IF

			! Refine grids for loop i+1
			CALL RefineLevel("next")
			WRITE(*,"(A)")

		END DO
	
	END SUBROUTINE CoefSolution_n

END MODULE Estimated_Exact_Solution
