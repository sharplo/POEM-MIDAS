MODULE Coefficient_Analysis
	
	USE Input_Output
	USE Refinement_Tools
	USE Interpolate_Difference

CONTAINS
	
	SUBROUTINE CoefNorm_2(p_exp) ! not in use

		IMPLICIT NONE

		INTEGER, INTENT(IN) :: p_exp

		REAL, ALLOCATABLE :: c1(:), c2(:), norm(:,:)
		INTEGER :: errorFlag, i
		CHARACTER(LEN=10) :: axes(2), label(2)
		CHARACTER(LEN=20) :: fileName, title
		CHARACTER :: increName

		sigma = sigma_i
		nx = nx_i
		dx = x_f/nx
		dt = sigma*dx/a_adv

		ALLOCATE(norm(3,pt), STAT=errorFlag)
		IF (errorFlag /= 0) THEN
			WRITE(*,*) "Error: Could not allocate norm!"
			STOP
		END IF

		DO i = 1, pt
			
			WRITE(*,"(A,1X,I2,1X,A,1X,I6,1X,A,1X,E12.6,1X,A,1X,E12.6)") &
				"Refinement level", i, "nx =", nx, "dt =", dt, "sigma =", sigma

			ALLOCATE(c1(nx), c2(nx), STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not allocate c1,c2!"
				STOP
			END IF

			! Write name of coefficients
			SELECT CASE (refine)
			CASE ("t")
				cName = "c"
				increName = "t"
			CASE ("c")
				cName = "d"
				increName = "x"
			END SELECT

			! Read coefficient from file
			WRITE(fileName, "(A,I0.2,A)") "c1-",  i, ".dat"
			c1(:) = ReadSol(1, fileName, nx)
			
			WRITE(fileName, "(A,I0.2,A)") "c2-",  i, ".dat"
			c2(:) = ReadSol(2, fileName, nx)
		
			! Calculate L2-norm of coefficients
			norm(1,i) = LOG10(dt)
			norm(2,i) = LOG10(NORM2(c1)/SQRT(REAL(nx)))
			norm(3,i) = LOG10(NORM2(c2)/SQRT(REAL(nx)))

			WRITE(*,"(3(A,1X,E13.6,1X))") &
				"log(dt) =", norm(1,i), "c1 =", norm(2,i), "c2 =", norm(3,i)
			
			DEALLOCATE(c1, c2, STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not deallocate c1,c2!"
				STOP
			END IF

			! Refine grids for loop i+1
			CALL RefineLevel("next")
			WRITE(*,"(A)")

		END DO

		WRITE(title, "(A,F4.2,A,F4.2)") "r_x=", r_x, ",r_t=", r_t
		axes(1) = "log(dt)"; axes(2) = "log(L2)"
		WRITE(label(1), "(A,I1,2A,I1)") cName, p_exp, "d", increName, p_exp
		WRITE(label(2), "(A,I1,2A,I1)") cName, p_exp+1, "d", increName, p_exp+1
		CALL PlotFigure(3, "norm.dat", title, axes, label, norm)
		
	END SUBROUTINE CoefNorm_2

	SUBROUTINE CoefNorm_5()

		IMPLICIT NONE

		REAL, ALLOCATABLE :: c10(:), c01(:), c11(:), c20(:), c02(:), norm(:,:)
		INTEGER :: errorFlag, i
		CHARACTER(LEN=10) :: axes(2), label(5)
		CHARACTER(LEN=20) :: fileName, title

		sigma = sigma_i
		nx = nx_i
		dx = x_f/nx
		dt = sigma*dx/a_adv

		ALLOCATE(norm(6,pt), STAT=errorFlag)
		IF (errorFlag /= 0) THEN
			WRITE(*,*) "Error: Could not allocate norm!"
			STOP
		END IF

		DO i = 1, pt
			
			WRITE(*,"(A,1X,I2,1X,A,1X,I6,1X,A,1X,E12.6,1X,A,1X,E12.6)") &
				"Refinement level", i, "nx =", nx, "dt =", dt, "sigma =", sigma

			ALLOCATE(c10(nx), c01(nx), c11(nx), c20(nx), c02(nx), STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not allocate cXX!"
				STOP
			END IF

			! Read coefficient from file
			WRITE(fileName, "(A,I0.2,A)") "c10-",  i, ".dat"
			c10(:) = ReadSol(1, fileName, nx)
			
			WRITE(fileName, "(A,I0.2,A)") "c01-",  i, ".dat"
			c01(:) = ReadSol(2, fileName, nx)
		
			WRITE(fileName, "(A,I0.2,A)") "c11-",  i, ".dat"
			c11(:) = ReadSol(3, fileName, nx)
		
			WRITE(fileName, "(A,I0.2,A)") "c20-",  i, ".dat"
			c20(:) = ReadSol(4, fileName, nx)
		
			WRITE(fileName, "(A,I0.2,A)") "c02-",  i, ".dat"
			c02(:) = ReadSol(7, fileName, nx)
		
			! Calculate L2-norm of coefficients
			norm(1,i) = LOG10(dt)
			norm(2,i) = LOG10(NORM2(c10)/SQRT(REAL(nx)))
			norm(3,i) = LOG10(NORM2(c01)/SQRT(REAL(nx)))
			norm(4,i) = LOG10(NORM2(c11)/SQRT(REAL(nx)))
			norm(5,i) = LOG10(NORM2(c20)/SQRT(REAL(nx)))
			norm(6,i) = LOG10(NORM2(c02)/SQRT(REAL(nx)))

			WRITE(*,"(6(A,1X,E13.6,1X))") &
				"log(dt) =", norm(1,i), "c10 =", norm(2,i), "c01 =", norm(3,i), &
				"c11 =", norm(4,i), "c20 =", norm(5,i), "c02 =", norm(6,i)
			
			DEALLOCATE(c10, c01, c11, c20, c02, STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not deallocate cXX!"
				STOP
			END IF

			! Refine grids for loop i+1
			CALL RefineLevel("next")
			WRITE(*,"(A)")

		END DO

		WRITE(title, "(A,F4.2,A,F4.2)") "r_x=", r_x, ",r_t=", r_t
		axes(1) = "log(dt)"; axes(2) = "log(L2)"
		label(1) = "c10dx"; label(2) = "c01dt"
		label(3) = "c11dxdt"; label(4) = "c20dx2"; label(5) = "c02dt2"
		CALL PlotFigure(8, "norm.dat", title, axes, label, norm)
		
	END SUBROUTINE CoefNorm_5

	SUBROUTINE CoefNorm_n(p_exp, nc, sub)

		IMPLICIT NONE

		INTEGER, INTENT(IN) :: p_exp, nc
		CHARACTER(LEN=2), INTENT(IN) :: sub(nc)

		REAL, ALLOCATABLE :: arr(:)
		REAL :: norm(nc+1,pt)
		INTEGER :: errorFlag, i, j
		CHARACTER(LEN=10) :: axes(2), label(nc)
		CHARACTER(LEN=20) :: fileName, title

		sigma = sigma_i
		nx = nx_i
		dx = x_f/nx
		dt = sigma*dx/a_adv

		DO i = 1, pt
			
			WRITE(*,"(A,1X,I2,1X,A,1X,I6,1X,A,1X,E12.6,1X,A,1X,E12.6)") &
				"Refinement level", i, "nx =", nx, "dt =", dt, "sigma =", sigma

			ALLOCATE(arr(nx), STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not allocate arr!"
				STOP
			END IF

			norm(1,i) = LOG10(dt)
			DO j = 2, nc+1

				! Read coefficient from file
				WRITE(fileName, "(3A,I0.2,A)") "c", TRIM(sub(j-1)), "-",  i, ".dat"
				arr(:) = ReadSol(j+6, fileName, nx)

				! Calculate L2-norm of coefficient
				norm(j,i) = LOG10(NORM2(arr)/SQRT(REAL(nx)))

			END DO
			
			WRITE(*,"(A,1X,E13.6,$)") "log(dt) =", norm(1,i)
			DO j = 2, nc+1
				WRITE(*,"(1X,3A,1X,E13.6,$)") cName, TRIM(sub(j-1)), " =", norm(j,i)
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
		axes(1) = "log(dt)"; axes(2) = "log(L2)"
		SELECT CASE (refine)
		CASE ("t")
			DO j = 1,nc
				WRITE(label(j), "(4A)") cName, TRIM(sub(j)), "dt", TRIM(sub(j))
			END DO
		CASE ("c")
			DO j = 1,nc
				WRITE(label(j), "(4A)") cName, TRIM(sub(j)), "dx", TRIM(sub(j))
			END DO
		CASE ("m")
			DO j = 1,nc
				WRITE(label(j), "(6A)") &
					cName, sub(j), "dx", sub(j)(1:1), "dt", sub(j)(2:2)
			END DO
		CASE DEFAULT
			WRITE(*,*) "Error: Not written yet!"
			STOP
		END SELECT
		CALL PlotFigure(3, "norm.dat", title, axes, label, norm)
		
	END SUBROUTINE CoefNorm_n

	SUBROUTINE OddEvenNorm()

		IMPLICIT NONE

		REAL, ALLOCATABLE :: exSol(:), phi_es(:), norm(:,:)
		REAL :: err
		INTEGER :: errorFlag, i, j
		CHARACTER(LEN=10) :: axes(2), label(2)
		CHARACTER(LEN=20) :: fileName, title

		sigma = sigma_i
		nx = nx_i
		dx = x_f/nx
		dt = sigma*dx/a_adv

		ALLOCATE(norm(3,pt), STAT=errorFlag)
		IF (errorFlag /= 0) THEN
			WRITE(*,*) "Error: Could not allocate norm!"
			STOP
		END IF

		DO i = 1, pt
			
			WRITE(*,"(A,1X,I2,1X,A,1X,I6,1X,A,1X,E12.6,1X,A,1X,E12.6)") &
				"Refinement level", i, "nx =", nx, "dt =", dt, "sigma =", sigma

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
			phi_es(:) = ReadSol(1, fileName, nx)
			
			! Calculate L2-norm of odd/even points
			norm(1,i) = LOG10(dt)
			DO j = 1,nx-1,2
				err = phi_es(j) - exSol(j)
				norm(2,i) = norm(2,i) + err*err
				err = phi_es(j+1) - exSol(j+1)
				norm(3,i) = norm(3,i) + err*err
			END DO
			norm(2,i) = 0.5*LOG10(norm(2,i)/(nx/2.))
			norm(3,i) = 0.5*LOG10(norm(3,i)/(nx/2.))

			WRITE(*,"(3(A,1X,E13.6,1X))") &
				"log(dt) =", norm(1,i), "odd =", norm(2,i), "even =", norm(3,i)
			
			DEALLOCATE(exSol, phi_es, STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not deallocate exSol, phi_es!"
				STOP
			END IF

			WRITE(*,"(A)")

		END DO

		WRITE(title, "(A,F4.2,A,F4.2)") "r_x=", r_x, ",r_t=", r_t
		axes(1) = "log(dt)"; axes(2) = "log(L2)"
		label(1) = "odd"; label(2) = "even"
		CALL PlotFigure(3, "norm.dat", title, axes, label, norm)
		
	END SUBROUTINE OddEvenNorm

	SUBROUTINE InterpolateNorm(p_exp)

		IMPLICIT NONE

		INTEGER, INTENT(IN) :: p_exp

		REAL, ALLOCATABLE :: norm(:,:), eval_mthd(:,:)
		REAL :: coefnorm(2,3)
		INTEGER :: errorFlag, i
		CHARACTER(LEN=10) :: axes(2), label2(2), label6(6)
		CHARACTER(LEN=20) :: fileName, title

		sigma = sigma_i
		nx = nx_i
		dx = x_f/nx
		dt = sigma*dx/a_adv

		ALLOCATE(norm(3,pt), eval_mthd(7,pt), STAT=errorFlag)
		IF (errorFlag /= 0) THEN
			WRITE(*,*) "Error: Could not allocate norm, eval_mthd!"
			STOP
		END IF

		DO i = 1, pt
			
			WRITE(*,"(A,1X,I2,1X,A,1X,I6,1X,A,1X,E12.6,1X,A,1X,E12.6)") &
				"Refinement level", i, "nx =", nx, "dt =", dt, "sigma =", sigma

			! Estimate phi by complete Richardson extrapolation
			CALL InterpolateCoef(i, p_exp, coefnorm)
	
			! For comparing coefficient terms
			norm(1,i) = LOG10(dt)
			norm(2,i) = coefnorm(1,3) ! in log10
			norm(3,i) = coefnorm(2,3)

			! For evaluating the method
			eval_mthd(1,i) = LOG10(dt)
			eval_mthd(2,i) = coefnorm(1,1) ! C_p shared
			eval_mthd(3,i) = coefnorm(2,1) ! C_p+1 shared
			eval_mthd(4,i) = coefnorm(1,2) ! C_p non-shared
			eval_mthd(5,i) = coefnorm(2,2) ! C_p+1 non-shared
			eval_mthd(6,i) = coefnorm(1,3) ! C_p all
			eval_mthd(7,i) = coefnorm(2,3) ! C_p+1 all

			! Refine grids for loop i+1
			CALL RefineLevel("next")
			WRITE(*,"(A)")

		END DO
	
		WRITE(title, "(A,F4.2,A,F4.2)") "r_x=", r_x, ",r_t=", r_t
		axes(1) = "log(dt)"; axes(2) = "log(L2)"
		WRITE(label2(1), "(A,I1,A,I1)") cName, p_exp, "dx", p_exp
		WRITE(label2(2), "(A,I1,A,I1)") cName, p_exp+1, "dx", p_exp+1
		CALL PlotFigure(1, "norm.dat", title, axes, label2, norm)
		
		label6(1) = "Cp_sh"; label6(2) = "Cp1_sh"
		label6(3) = "Cp_non-sh"; label6(4) = "Cp1_non-sh"
		label6(5) = "Cp_all"; label6(6) = "Cp1_all"
		CALL PlotFigure(2, "eval.dat", title, axes, label6, eval_mthd)
		
	END SUBROUTINE InterpolateNorm

END MODULE Coefficient_Analysis
