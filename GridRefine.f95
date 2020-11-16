MODULE Grid_Refinement_Study
	
	USE Input_Output
	USE Calculate_Exact
	USE Measurements
	USE Refinement_Tools

CONTAINS

	SUBROUTINE NormalGRS()

		IMPLICIT NONE

		REAL :: disc(4)
		REAL, ALLOCATABLE :: exSol(:), phi(:), discErr(:,:), discLoc(:,:)
		INTEGER :: errorFlag, i, j

		sigma = sigma_i
		nx = nx_i
		dx = x_f/nx
		dt = sigma*dx/a_adv
    d_dif = nu*dt/(dx*dx)

		ALLOCATE(discErr(4,pt), discLoc(2,pt), STAT=errorFlag)
		IF (errorFlag /= 0) THEN
			WRITE(*,*) "Error: Could not allocate discErr, discLoc!"
			STOP
		END IF

		DO i = 1, pt
			
			WRITE(*,"(A,1X,I2)") "Refinement level", i
			WRITE(*,"(A,1X,I6,1X,A,1X,E12.6,1X,A,1X,E12.6,1X,A,1X,E12.6)") &
				"nx =", nx, "dt =", dt, "sigma =", sigma, "d_dif =", d_dif

			ALLOCATE(exSol(nx), phi(nx), STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not allocate exSol, phi!"
				STOP
			END IF

			! Read approximate solution from file
			WRITE(fileName, "(A,I0.2,A)") "appSol-",  i, "-1.dat"
			phi(:) = ReadSol(1, fileName, nx)

			! Read exact solution from file
			WRITE(fileName, "(A,I0.2,A)") "exSol-",  i, ".dat"
			exSol(:) = ReadSol(2, fileName, nx)
			
			! Calculate the difference between approximate and exact solution
			disc(:) = ErrorNorms(nx, phi, exSol, .FALSE.)

			WRITE(*,"(3(A,1X,E13.6,1X))") &
				"L1 =", disc(1), "L2 =", disc(2), "L8 =", disc(3)

			! Store the error norms for plotting later
      SELECT CASE (refine)
      CASE ("x")
			  discErr(1,i) = LOG10(dx)
      CASE DEFAULT
			  discErr(1,i) = LOG10(dt)
      END SELECT
			discErr(2,i) = LOG10(disc(1))
			discErr(3,i) = LOG10(disc(2))
			discErr(4,i) = LOG10(disc(3))
			discLoc(1,i) = discErr(1,i)
			discLoc(2,i) = (disc(4)-1.)*dx
		
			DEALLOCATE(exSol, phi, STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not deallocate exSol, phi!"
				STOP
			END IF

			! Refine grids for loop i+1
			CALL RefineLevel("next")
			WRITE(*,"(A)")

		END DO
	
    SELECT CASE (refine)
    CASE ("x")
		  axes(1) = "log(dx)"
    CASE DEFAULT
		  axes(1) = "log(dt)"
    END SELECT
		axes(2) = "log(error)"
		label3(1) = "L1"; label3(2) = "L2"; label3(3) = "L8"
		CALL PlotFigure(3, "discErr.dat", "", axes, label3, discErr)
		axes(2) = "x"
		label1(1) = "L8"
		CALL PlotFigure(4, "discLoc.dat", "", axes, label1, discLoc)

	END SUBROUTINE NormalGRS
	
	SUBROUTINE EstimGRS(study)

		IMPLICIT NONE

		CHARACTER(LEN=10) :: study

		REAL :: disc_es(4), disc(4)
		REAL, ALLOCATABLE :: exSol(:), phi_1(:), phi_es(:), &
			esErr(:,:), esLoc(:,:), discErr(:,:), discLoc(:,:)
		INTEGER :: errorFlag, i, j

		sigma = sigma_i
		nx = nx_i
		dx = x_f/nx
		dt = sigma*dx/a_adv
    d_dif = nu*dt/(dx*dx)

		ALLOCATE(esErr(4,pt), esLoc(2,pt), discErr(4,pt), discLoc(2,pt), &
			STAT=errorFlag)
		IF (errorFlag /= 0) THEN
			WRITE(*,*) "Error: Could not allocate esErr, esLoc, discErr!"
			STOP
		END IF

		DO i = 1, pt
			
			WRITE(*,"(A,1X,I2)") "Refinement level", i
			WRITE(*,"(A,1X,I6,1X,A,1X,E12.6,1X,A,1X,E12.6,1X,A,1X,E12.6)") &
				"nx =", nx, "dt =", dt, "sigma =", sigma, "d_dif =", d_dif

			ALLOCATE(exSol(nx), phi_1(nx), phi_es(nx), STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not allocate exSol, phi_1,es!"
				STOP
			END IF

			! Read exact and approximate solution from file
			SELECT CASE (study)
			CASE ("complt")
				WRITE(fileName, "(A,I0.2,A)") "exSol-",  i+1, ".dat"
				exSol(:) = ReadSol(1, fileName, nx)
				WRITE(fileName, "(A,I0.2,A)") "appSol-",  i+1, "-1.dat"
				phi_1(:) = ReadSol(2, fileName, nx)
			CASE DEFAULT
				WRITE(fileName, "(A,I0.2,A)") "exSol-",  i, ".dat"
				exSol(:) = ReadSol(1, fileName, nx)
				WRITE(fileName, "(A,I0.2,A)") "appSol-",  i, "-1.dat"
				phi_1(:) = ReadSol(2, fileName, nx)
			END SELECT
			
			! Read estimated exact solution from file
			SELECT CASE (study)
			CASE ("richex")
				WRITE(fileName, "(A,I0.2,A)") "richSol-",  i, ".dat"
			CASE ("coef1D")
				WRITE(fileName, "(A,I0.2,A)") "coefSol_1D-",  i, ".dat"
			CASE ("coef_5")
				WRITE(fileName, "(A,I0.2,A)") "coefSol_5-",  i, ".dat"
			CASE ("coef_m")
				WRITE(fileName, "(A,I0.2,A)") "coefSol_m-",  i, ".dat"
			CASE ("complt")
				WRITE(fileName, "(A,I0.2,A)") "compSol-",  i, ".dat"
			CASE DEFAULT
				WRITE(*,*) "Error: study has no this option!"
				STOP
			END SELECT
			phi_es(:) = ReadSol(3, fileName, nx)
			
			! Calculate the difference between estimated and real exact solutions
			disc(:) = ErrorNorms(nx, phi_es, exSol, .FALSE.)
			
			! Calculate the difference between approximate and estimated exact solution
			disc_es(:) = ErrorNorms(nx, phi_1, phi_es, .FALSE.)
			
			WRITE(*,"(3(A,1X,E13.6,1X))") &
				"L1 =", disc(1), "L2 =", disc(2), "L8 =", disc(3)

			! Store the error norms for plotting later
      SELECT CASE (refine)
      CASE ("x")
			  discErr(1,i) = LOG10(dx)
      CASE DEFAULT
			  discErr(1,i) = LOG10(dt)
      END SELECT
			discErr(2,i) = LOG10(disc(1))
			discErr(3,i) = LOG10(disc(2))
			discErr(4,i) = LOG10(disc(3))
			discLoc(1,i) = discErr(1,i)
			discLoc(2,i) = (disc(4)-1.)*dx

			esErr(1,i) = discErr(1,i)
			esErr(2,i) = LOG10(disc_es(1))
			esErr(3,i) = LOG10(disc_es(2))
			esErr(4,i) = LOG10(disc_es(3))
			esLoc(1,i) = esErr(1,i)
			esLoc(2,i) = (disc_es(4)-1.)*dx
		
			DEALLOCATE(exSol, phi_1, phi_es, STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not deallocate exSol, phi_1,es!"
				STOP
			END IF

			! Refine grids for loop i+1
			CALL RefineLevel("next")
			WRITE(*,"(A)")

		END DO
	
    SELECT CASE (refine)
    CASE ("x")
		  axes(1) = "log(dx)"
    CASE DEFAULT
		  axes(1) = "log(dt)"
    END SELECT
    axes(2) = "log(error)"
		label3(1) = "L1"; label3(2) = "L2"; label3(3) = "L8"
		CALL PlotFigure(4, "discErr.dat", "phi_es,exSol", axes, label3, discErr)
		CALL PlotFigure(7, "esErr.dat", "phi_1,phi_es", axes, label3, esErr)
		axes(2) = "x"
		label1(1) = "L8"
		CALL PlotFigure(8, "discLoc.dat", "phi_es,exSol", axes, label1, discLoc)
		CALL PlotFigure(9, "esLoc.dat", "phi_1,phi_es", axes, label1, esLoc)

	END SUBROUTINE EstimGRS

END MODULE Grid_Refinement_Study
