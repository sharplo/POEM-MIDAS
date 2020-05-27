MODULE Grid_Refinement_Study
	
	USE Input_Output
	USE Calculate_Exact
	USE Measurements
	USE Refinement_Tools

CONTAINS

	SUBROUTINE NormalGRS()

		IMPLICIT NONE

		REAL :: discErr(4)
		REAL, ALLOCATABLE :: exSol(:), phi(:), errArr(:,:), locArr(:,:)
		INTEGER :: errorFlag, i, j
		CHARACTER(LEN=10) :: axes(2), label1(1), label3(3)
		CHARACTER(LEN=20) :: fileName

		sigma = sigma_i
		nx = nx_i
		dx = x_f/nx
		dt = sigma*dx/a_adv

		ALLOCATE(errArr(4,pt), locArr(2,pt), STAT=errorFlag)
		IF (errorFlag /= 0) THEN
			WRITE(*,*) "Error: Could not allocate errArr, locArr!"
			STOP
		END IF

		DO i = 1, pt
			
			WRITE(*,"(A,1X,I2,1X,A,1X,I6,1X,A,1X,E12.6,1X,A,1X,E12.6)") &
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

			WRITE(*,"(3(A,1X,E13.6,1X))") &
				"L1 =", discErr(1), "L2 =", discErr(2), "L8 =", discErr(3)

			! Store the error norms for plotting later
			errArr(1,i) = LOG10(dt)
			errArr(2,i) = LOG10(discErr(1))
			errArr(3,i) = LOG10(discErr(2))
			errArr(4,i) = LOG10(discErr(3))
			locArr(1,i) = errArr(1,i)
			locArr(2,i) = (discErr(4)-1.)*dx
		
			DEALLOCATE(exSol, phi, STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not deallocate exSol, phi!"
				STOP
			END IF

			! Refine grids for loop i+1
			CALL RefineLevel("next")
			WRITE(*,"(A)")

		END DO
	
		axes(1) = "log(dt)"; axes(2) = "log(error)"
		label3(1) = "L1"; label3(2) = "L2"; label3(3) = "L8"
		CALL PlotFigure(3, "XErr.dat", "", axes, label3, errArr)
		axes(2) = "x"
		label1(1) = "L8"
		CALL PlotFigure(4, "XLoc.dat", "", axes, label1, locArr)

	END SUBROUTINE NormalGRS
	
	SUBROUTINE EstimGRS(study)

		IMPLICIT NONE

		CHARACTER(LEN=6) :: study

		REAL :: discErr(4), esErr(4)
		REAL, ALLOCATABLE :: exSol(:), phi_1(:), phi_es(:), &
			errArr(:,:), locArr(:,:), esArr(:,:)
		INTEGER :: errorFlag, i, j
		CHARACTER(LEN=10) :: axes(2), label1(1), label3(3)
		CHARACTER(LEN=20) :: fileName

		sigma = sigma_i
		nx = nx_i
		dx = x_f/nx
		dt = sigma*dx/a_adv

		ALLOCATE(errArr(4,pt), locArr(2,pt), esArr(4,pt), STAT=errorFlag)
		IF (errorFlag /= 0) THEN
			WRITE(*,*) "Error: Could not allocate errArr, locArr, esArr!"
			STOP
		END IF

		DO i = 1, pt
			
			WRITE(*,"(A,1X,I2,1X,A,1X,I6,1X,A,1X,E12.6,1X,A,1X,E12.6)") &
				"Refinement level", i, "nx =", nx, "dt =", dt, "sigma =", sigma

			ALLOCATE(exSol(nx), phi_1(nx), phi_es(nx), STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not allocate exSol, phi_1,es!"
				STOP
			END IF

			! Read exact solution from file
			WRITE(fileName, "(A,I0.2,A)") "exSol-",  i, ".dat"
			exSol(:) = ReadSol(1, fileName, nx)
			
			! Read approximate solution from file
			WRITE(fileName, "(A,I0.2,A)") "appSol-",  i, ".dat"
			phi_1(:) = ReadSol(2, fileName, nx)
		
			! Read estimated exact solution from file
			SELECT CASE (study)
				CASE ("richex")
					WRITE(fileName, "(A,I0.2,A)") "richSol-",  i, ".dat"
				CASE ("analyC2", "analyD2")
					WRITE(fileName, "(A,I0.2,A)") "coefSol_2-",  i, ".dat"
				CASE ("coef_5")
					WRITE(fileName, "(A,I0.2,A)") "coefSol_5-",  i, ".dat"
				CASE ("coef_n")
					WRITE(fileName, "(A,I0.2,A)") "coefSol_n-",  i, ".dat"
				CASE DEFAULT
					WRITE(*,*) "Error: study has no this option!"
					STOP
			END SELECT
			phi_es(:) = ReadSol(3, fileName, nx)
			
			! Calculate the difference between approximate and estimated exact solution
			discErr(:) = ErrorNorms(nx, phi_1, phi_es, .FALSE.)
			
			! Calculate the difference between estimated and real exact solutions
			esErr(:) = ErrorNorms(nx, phi_es, exSol, .FALSE.)
			
			WRITE(*,"(3(A,1X,E13.6,1X))") &
				"L1 =", discErr(1), "L2 =", discErr(2), "L8 =", discErr(3)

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

			DEALLOCATE(exSol, phi_1, phi_es, STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not deallocate exSol, phi_1,es!"
				STOP
			END IF

			! Refine grids for loop i+1
			CALL RefineLevel("next")
			WRITE(*,"(A)")

		END DO
	
		axes(1) = "log(dt)"; axes(2) = "log(error)"
		label3(1) = "L1"; label3(2) = "L2"; label3(3) = "L8"
		CALL PlotFigure(4, "XErr.dat", "phi_1,phi_es", axes, label3, errArr)
		axes(1) = "x"
		label1(1) = "L8"
		CALL PlotFigure(7, "XLoc.dat", "phi_1,phi_es", axes, label1, locArr)
		
		axes(2) = "log(error)"
		label3(1) = "L1-e"; label3(2) = "L2-e"; label3(3) = "L8-e"
		CALL PlotFigure(8, "esErr.dat", "phi_es,exSol", axes, label3, esArr)

	END SUBROUTINE EstimGRS

END MODULE Grid_Refinement_Study
