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

		sigma = sigma_i
		nx = nx_i
		dx = x_f/nx
		dt = sigma*dx/a_adv
    d_dif = nu*dt/(dx*dx)

		DO i = 1, pt
			
			WRITE(*,"(A,1X,I2)") "Refinement level", i
			WRITE(*,"(A,1X,I6,1X,A,1X,E12.6,1X,A,1X,E12.6,1X,A,1X,E12.6)") &
				"nx =", nx, "dt =", dt, "sigma =", sigma, "d_dif =", d_dif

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
			label1(1) = "richex"
			CALL PlotFigure(1, fileName, "", axes, label1, solArr)	
			
			! Write estimated order p on file
			WRITE(fileName, "(A,I0.2,A)") "p_es-", i, ".dat"
			DO j = 1,nx
				solArr(2,j) = p_es(j)
			END DO
			axes(2) = "p_es"
			label1(1) = "p_es"
			CALL PlotFigure(2, fileName, "", axes, label1, solArr)	
			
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

	SUBROUTINE CompletedRichSolution(p_exp)

		IMPLICIT NONE

		INTEGER, INTENT(IN) :: p_exp

		REAL, ALLOCATABLE :: phi_es(:), solArr(:,:)
		INTEGER :: errorFlag, i, j

		sigma = sigma_i
		nx = nx_i
		dx = x_f/nx
		dt = sigma*dx/a_adv
    d_dif = nu*dt/(dx*dx)

		DO i = 1, pt
			
			WRITE(*,"(A,1X,I2)") "Refinement level", i
			WRITE(*,"(A,1X,I6,1X,A,1X,E12.6,1X,A,1X,E12.6,1X,A,1X,E12.6)") &
				"nx =", nx, "dt =", dt, "sigma =", sigma, "d_dif =", d_dif

			! Refine grid to the next level
			CALL RefineLevel("next")
			
			ALLOCATE(phi_es(nx), solArr(2,nx), STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not allocate phi_es, solArr!"
				STOP
			END IF

			! Estimate phi by completed Richardson extrapolation
			CALL CompletedRich(i, p_exp, phi_es)
			
			! Write estimated exact solution on file
			WRITE(fileName, "(A,I0.2,A)") "compSol-", i, ".dat"
			DO j = 1,nx
				solArr(1,j) = REAL(j-1)*dx
				solArr(2,j) = phi_es(j)
			END DO
			axes(1) = "x"; axes(2) = "phi"
			label1(1) = "complt"
			CALL PlotFigure(1, fileName, "", axes, label1, solArr)	
			
			DEALLOCATE(phi_es, solArr, STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not deallocate phi_es, solArr!"
				STOP
			END IF

			WRITE(*,"(A)")

		END DO
	
	END SUBROUTINE CompletedRichSolution

	SUBROUTINE CoefSolution_1D(p_exp, nc, sub)

		IMPLICIT NONE

		INTEGER, INTENT(IN) :: p_exp, nc
		CHARACTER(LEN=2), INTENT(IN) :: sub(nc)

		REAL, ALLOCATABLE :: coef(:,:), solArr(:,:)
		INTEGER :: errorFlag, i, j
		CHARACTER(LEN=10) :: labelnc(nc)

		sigma = sigma_i
		nx = nx_i
		dx = x_f/nx
		dt = sigma*dx/a_adv
    d_dif = nu*dt/(dx*dx)

		DO i = 1, pt
			
			WRITE(*,"(A,1X,I2)") "Refinement level", i
			WRITE(*,"(A,1X,I6,1X,A,1X,E12.6,1X,A,1X,E12.6,1X,A,1X,E12.6)") &
				"nx =", nx, "dt =", dt, "sigma =", sigma, "d_dif =", d_dif

			ALLOCATE(coef(nc+1,nx), solArr(2,nx), STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not allocate coef, solArr!"
				STOP
			END IF

			! Estimate exact solution using coefficients of order p_exp to p_last
			CALL Coef_1D(i, p_exp, nc, coef)

			! Write estimated exact solution on file
			WRITE(fileName, "(A,I0.2,A)") "coefSol_1D-", i, ".dat"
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
			axes(2) = "coef_term"
			SELECT CASE (refine)
			CASE ("t")
				DO j = 1,nc
					WRITE(labelnc(j), "(4A)") cName, TRIM(sub(j)), "dt", TRIM(sub(j))
				END DO
			CASE ("c", "x")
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
	
	END SUBROUTINE CoefSolution_1D

	SUBROUTINE CoefSolution_5()

		IMPLICIT NONE

		REAL, ALLOCATABLE :: coef(:,:), solArr(:,:)
		INTEGER :: errorFlag, i, j
		CHARACTER(LEN=2) :: sub(5)

		sub(1) = "10"; sub(2) = "01"; sub(3) = "11"; sub(4) = "20"; sub(5) = "02"

		sigma = sigma_i
		nx = nx_i
		dx = x_f/nx
		dt = sigma*dx/a_adv
    d_dif = nu*dt/(dx*dx)

		DO i = 1, pt
			
			WRITE(*,"(A,1X,I2)") "Refinement level", i
			WRITE(*,"(A,1X,I6,1X,A,1X,E12.6,1X,A,1X,E12.6,1X,A,1X,E12.6)") &
				"nx =", nx, "dt =", dt, "sigma =", sigma, "d_dif =", d_dif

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

	SUBROUTINE CoefSolution_m()

		IMPLICIT NONE

		REAL, ALLOCATABLE :: coef(:,:), solArr(:,:)
		INTEGER :: errorFlag, i, j
		CHARACTER(LEN=2) :: sub(3)

		sub(1) = "20"; sub(2) = "30"; sub(3) = "02"

		sigma = sigma_i
		nx = nx_i
		dx = x_f/nx
		dt = sigma*dx/a_adv
    d_dif = nu*dt/(dx*dx)

		DO i = 1, pt
			
			WRITE(*,"(A,1X,I2)") "Refinement level", i
			WRITE(*,"(A,1X,I6,1X,A,1X,E12.6,1X,A,1X,E12.6,1X,A,1X,E12.6)") &
				"nx =", nx, "dt =", dt, "sigma =", sigma, "d_dif =", d_dif

			ALLOCATE(coef(4,nx), solArr(2,nx), STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not allocate coef, solArr!"
				STOP
			END IF

			! Estimate exact solution using 3 coefficients and specified p_exp
			CALL Coef_m(i, coef)

			! Write estimated exact solution on file
			WRITE(fileName, "(A,I0.2,A)") "coefSol_m-", i, ".dat"
			DO j = 1,nx
				solArr(1,j) = REAL(j-1)*dx
				solArr(2,j) = coef(1,j)
				coef(1,j) = solArr(1,j)
			END DO
			axes(1) = "x"; axes(2) = "phi"
			label1(1) = "sysM"
			CALL PlotFigure(1, fileName, "", axes, label1, solArr)	
			
			! Write coefficients on file
			axes(2) = "coef_term"
			DO j = 1,3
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
	
	END SUBROUTINE CoefSolution_m

END MODULE Estimated_Exact_Solution
