MODULE Coefficient_Analysis
	
	USE Input_Output
	USE Refinement_Tools
	USE Measurements
	USE Interpolate_Difference

CONTAINS
	
	SUBROUTINE CoefNorm(nc, sub)

		IMPLICIT NONE

		INTEGER, INTENT(IN) :: nc
		CHARACTER(LEN=2), INTENT(IN) :: sub(nc)

		REAL, ALLOCATABLE :: arr(:)
		REAL :: cNorm(nc+1,pt)
		INTEGER :: errorFlag, i, j
		CHARACTER(LEN=10) :: labelnc(nc)

		cfl = cfl_i
		nx = nx_i
		dx = x_f/nx
		dt = cfl*dx/a_adv
    d_dif = nu*dt/(dx*dx)

		DO i = 1, pt
			
			WRITE(*,"(A,1X,I2)") "Refinement level", i
			WRITE(*,"(A,1X,I6,1X,A,1X,E12.6,1X,A,1X,E12.6,1X,A,1X,E12.6)") &
				"nx =", nx, "dt =", dt, "cfl =", cfl, "d_dif =", d_dif

			ALLOCATE(arr(nx), STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not allocate arr!"
				STOP
			END IF

      SELECT CASE (refine)
      CASE ("t")
        cNorm(1,i) = LOG10(dt)
			  WRITE(*,"(A,1X,E13.6,$)") "log(dt) =", cNorm(1,i)
      CASE DEFAULT
			  cNorm(1,i) = LOG10(dx)
			  WRITE(*,"(A,1X,E13.6,$)") "log(dx) =", cNorm(1,i)
      END SELECT

			DO j = 2, nc+1

				! Read coefficient from file
				WRITE(fileName, "(3A,I0.2,A)") "c", TRIM(sub(j-1)), "-",  i, ".dat"
				arr(:) = ReadSol(j+6, fileName, nx)

				! Calculate L2-norm of coefficient
				cNorm(j,i) = LOG10(NORM2(arr)/SQRT(REAL(nx)))

			END DO

			DO j = 2, nc+1
				WRITE(*,"(1X,3A,1X,E13.6,$)") cName, TRIM(sub(j-1)), " =", cNorm(j,i)
			END DO
			WRITE(*,"(A)")
			
			DEALLOCATE(arr, STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not deallocate arr!"
				STOP
			END IF

			! Refine grids for loop i+1
			CALL RefineLevel("next")
			WRITE(*,"(A)")

		END DO

		WRITE(title, "(A,F4.2,A,F4.2)") "r_x=", r_x, ",r_t=", r_t
		axes(1) = "log(dx)"; axes(2) = "log(L2)"
		SELECT CASE (refine)
		CASE ("t")
      axes(1) = "log(dt)"
			DO j = 1,nc
				WRITE(labelnc(j), "(4A)") cName, TRIM(sub(j)), "dt", TRIM(sub(j))
			END DO
		CASE ("x", "c", "d")
			DO j = 1,nc
				WRITE(labelnc(j), "(4A)") cName, TRIM(sub(j)), "dx", TRIM(sub(j))
			END DO
		CASE ("m")
			DO j = 1,nc
				WRITE(labelnc(j), "(6A)") &
					cName, sub(j), "dx", sub(j)(1:1), "dt", sub(j)(2:2)
			END DO
		END SELECT
		CALL PlotFigure(3, "cNorm.dat", title, axes, labelnc, cNorm)
		
	END SUBROUTINE CoefNorm

	SUBROUTINE CompletedNorm()

		IMPLICIT NONE

		REAL, ALLOCATABLE :: exSol(:), phi_es(:), cNorm(:,:)
		REAL :: err
		INTEGER :: errorFlag, i, j, k, nx1, gcd, stp2

		cfl = cfl_i
		nx = nx_i
		dx = x_f/nx
		dt = cfl*dx/a_adv
    d_dif = nu*dt/(dx*dx)

		ALLOCATE(cNorm(4,pt), STAT=errorFlag)
		IF (errorFlag /= 0) THEN
			WRITE(*,*) "Error: Could not allocate cNorm!"
			STOP
		END IF
		cNorm(:,:) = 0

		DO i = 1, pt
			
			WRITE(*,"(A,1X,I2)") "Refinement level", i
			WRITE(*,"(A,1X,I6,1X,A,1X,E12.6,1X,A,1X,E12.6,1X,A,1X,E12.6)") &
				"nx =", nx, "dt =", dt, "cfl =", cfl, "d_dif =", d_dif

			! For gcd
			nx1 = nx

			! Refine to the next level
			CALL RefineLevel("next")
			
			ALLOCATE(exSol(nx), phi_es(nx), STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not allocate exSol, phi_es!"
				STOP
			END IF

			! Read solutions from file
			WRITE(fileName, "(A,I0.2,A)") "exSol-",  i+1, ".dat"
			exSol(:) = ReadSol(1, fileName, nx)
			
			WRITE(fileName, "(A,I0.2,A)") "compSol-",  i, ".dat"
			phi_es(:) = ReadSol(2, fileName, nx)
			
			! Find number of shared points and step sizes
			gcd = GreatestCommonDivisor(nx1, nx)
			stp2 = nx/gcd

			! Calculate L2-norm of shared/non-shared points
			DO j = 1, nx, stp2
				
				! Shared points
				err = phi_es(j) - exSol(j)
				cNorm(2,i) = cNorm(2,i) + err*err

				! Non-shared points
				DO k = 1, stp2-1
					err = phi_es(j+k) - exSol(j+k)
					cNorm(3,i) = cNorm(3,i) + err*err
				END DO

			END DO
			cNorm(4,i) = cNorm(2,i) + cNorm(3,i)
		
			! Equation of L2-norm
			cNorm(1,i) = LOG10(dx)
			cNorm(2,i) = 0.5*LOG10(cNorm(2,i)/(nx/stp2))
			cNorm(3,i) = 0.5*LOG10(cNorm(3,i)/(nx - nx/stp2))
			cNorm(4,i) = 0.5*LOG10(cNorm(4,i)/nx)

			WRITE(*,"(4(A,1X,E13.6,1X))") &
				"log(dx) =", cNorm(1,i), "shared =", &
				cNorm(2,i), "non-sh =", cNorm(3,i), "all =", cNorm(4,i)
			
			DEALLOCATE(exSol, phi_es, STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not deallocate exSol, phi_es!"
				STOP
			END IF

			WRITE(*,"(A)")

		END DO

		WRITE(title, "(A,F4.2,A,F4.2)") "r_x=", r_x, ",r_t=", r_t
		axes(1) = "log(dx)"; axes(2) = "log(L2)"
		label3(1) = "shared"; label3(2) = "non-sh"; label3(3) = "all"
		CALL PlotFigure(3, "cNorm.dat", title, axes, label3, cNorm)
		
	END SUBROUTINE CompletedNorm

	SUBROUTINE InterpolateNorm(p_exp)

		IMPLICIT NONE

		INTEGER, INTENT(IN) :: p_exp

		REAL, ALLOCATABLE :: cNorm(:,:), consArr(:,:), discErr(:,:), discLoc(:,:)
		REAL :: coefnorm(2,3), disc(4)
		INTEGER :: errorFlag, i

		ALLOCATE(cNorm(3,pt), consArr(5,pt), discErr(4,pt), discLoc(2,pt), &
			STAT=errorFlag)
		IF (errorFlag /= 0) THEN
			WRITE(*,*) "Error: Could not allocate cNorm, consArr, disc!"
			STOP
		END IF

		DO i = 1, pt
			
			nx = grid(i)%nx(1)
			cfl = grid(i)%cfl(1)
			dx = grid(i)%dx(1)
			dt = grid(i)%dt(1)
      d_dif = nu*dt/(dx*dx)

			WRITE(*,"(A,1X,I2)") "Refinement level", i
			WRITE(*,"(A,1X,I6,1X,A,1X,E12.6,1X,A,1X,E12.6,1X,A,1X,E12.6)") &
				"nx =", nx, "dt =", dt, "cfl =", cfl, "d_dif =", d_dif

			! Estimate phi by completed Richardson extrapolation
			CALL InterpolateCoef(i, p_exp, coefnorm, disc)
	
			! For comparing coefficient terms
			cNorm(1,i) = LOG10(dx)
			cNorm(2,i) = coefnorm(1,3) ! in log10
			cNorm(3,i) = coefnorm(2,3)

			! For evaluating consistency
			consArr(1,i) = cNorm(1,i)
			consArr(2,i) = coefnorm(1,1) ! C_p shared
			consArr(3,i) = coefnorm(2,1) ! C_p+1 shared
			consArr(4,i) = coefnorm(1,2) ! C_p interpolated
			consArr(5,i) = coefnorm(2,2) ! C_p+1 interpolated

			! Store the error norms for plotting later
			discErr(1,i) = cNorm(1,i)
			discErr(2,i) = LOG10(disc(1))
			discErr(3,i) = LOG10(disc(2))
			discErr(4,i) = LOG10(disc(3))
			discLoc(1,i) = discErr(1,i)
			discLoc(2,i) = (disc(4)-1.)*dx ! wrong but complicated to fix

			WRITE(*,"(A)")

		END DO
	
		WRITE(title, "(A,F4.2,A,F4.2)") "r_x=", r_x, ",r_t=", r_t
		axes(1) = "log(dx)"; axes(2) = "log(L2)"
		WRITE(label2(1), "(A,I1,A,I1)") cName, p_exp, "dx", p_exp
		WRITE(label2(2), "(A,I1,A,I1)") cName, p_exp+1, "dx", p_exp+1
		CALL PlotFigure(1, "cNorm.dat", title, axes, label2, cNorm)
		
		label5(1) = "Cp_sh"; label5(2) = "Cp1_sh"
		label5(3) = "Cp_in"; label5(4) = "Cp1_in"
		CALL PlotFigure(2, "cons.dat", title, axes, label5, consArr)

		axes(2) = "log(error)"
		label3(1) = "L1"; label3(2) = "L2"; label3(3) = "L8"
		CALL PlotFigure(3, "discErr.dat", "phi_es,exSol", axes, label3, discErr)
		axes(1) = "x"
		label1(1) = "L8"
		CALL PlotFigure(4, "discLoc.dat", "phi_es,exSol", axes, label1, discLoc)

	END SUBROUTINE InterpolateNorm

END MODULE Coefficient_Analysis
