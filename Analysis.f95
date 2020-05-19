MODULE Coefficient_Analysis
	
	USE Input_Output
	USE Refinement_Tools

CONTAINS
	
	SUBROUTINE CoefNorm(p_exp)

		IMPLICIT NONE

		INTEGER, INTENT(IN) :: p_exp

		REAL, ALLOCATABLE :: c1(:), c2(:), cNorm(:,:)
		INTEGER :: errorFlag, i
		CHARACTER(LEN=10) :: axes(2), label(2)
		CHARACTER(LEN=20) :: fileName

		sigma = sigma_i
		nx = nx_i
		dx = x_f/nx
		dt = sigma*dx/a_adv

		ALLOCATE(cNorm(3,pt), STAT=errorFlag)
		IF (errorFlag /= 0) THEN
			WRITE(*,*) "Error: Could not allocate cNorm!"
			STOP
		END IF

		DO i = 1, pt
			
			WRITE(*,"(A,1X,I2,1X,A,1X,I5,1X,A,1X,E12.6,1X,A,1X,E12.6)") &
				"Refinement level", i, "nx =", nx, "dt =", dt, "sigma =", sigma

			ALLOCATE(c1(nx), c2(nx), STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not allocate c1,c2!"
				STOP
			END IF

			! Read coefficient from file
			WRITE(fileName, "(A,I0.2,A)") "c1-",  i, ".dat"
			c1(:) = ReadSol(1, fileName, nx)
			
			WRITE(fileName, "(A,I0.2,A)") "c2-",  i, ".dat"
			c2(:) = ReadSol(2, fileName, nx)
		
			! Calculate L2-norm of coefficients
			cNorm(1,i) = LOG10(dt)
			cNorm(2,i) = LOG10(NORM2(c1)/SQRT(REAL(nx)))
			cNorm(3,i) = LOG10(NORM2(c2)/SQRT(REAL(nx)))

			WRITE(*,"(3(A,1X,E13.6,1X))") &
				"log(dt) =", cNorm(1,i), "c1 =", cNorm(2,i), "c2 =", cNorm(3,i)
			
			DEALLOCATE(c1, c2, STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not deallocate c1,c2!"
				STOP
			END IF

			! Refine grids for loop i+1
			CALL RefineLevel("next")
			WRITE(*,"(A)")

		END DO

		axes(1) = "log(dt)"; axes(2) = "log(L2)"
		WRITE(label(1), "(A,I1,A,I1)") "c", p_exp, "dt", p_exp
		WRITE(label(2), "(A,I1,A,I1)") "c", p_exp+1, "dt", p_exp+1
		CALL PlotFigure(3, "cNorm.dat", "", axes, label, cNorm)
		
	END SUBROUTINE CoefNorm

	SUBROUTINE CoefNorm_5()

		IMPLICIT NONE

		REAL, ALLOCATABLE :: c10(:), c01(:), c11(:), c20(:), c02(:), cNorm(:,:)
		INTEGER :: errorFlag, i
		CHARACTER(LEN=10) :: axes(2), label(5)
		CHARACTER(LEN=20) :: fileName, title

		sigma = sigma_i
		nx = nx_i
		dx = x_f/nx
		dt = sigma*dx/a_adv

		ALLOCATE(cNorm(6,pt), STAT=errorFlag)
		IF (errorFlag /= 0) THEN
			WRITE(*,*) "Error: Could not allocate cNorm!"
			STOP
		END IF

		DO i = 1, pt
			
			WRITE(*,"(A,1X,I2,1X,A,1X,I5,1X,A,1X,E12.6,1X,A,1X,E12.6)") &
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
			cNorm(1,i) = LOG10(dt)
			cNorm(2,i) = LOG10(NORM2(c10)/SQRT(REAL(nx)))
			cNorm(3,i) = LOG10(NORM2(c01)/SQRT(REAL(nx)))
			cNorm(4,i) = LOG10(NORM2(c11)/SQRT(REAL(nx)))
			cNorm(5,i) = LOG10(NORM2(c20)/SQRT(REAL(nx)))
			cNorm(6,i) = LOG10(NORM2(c02)/SQRT(REAL(nx)))

			WRITE(*,"(6(A,1X,E13.6,1X))") &
				"log(dt) =", cNorm(1,i), "c10 =", cNorm(2,i), "c01 =", cNorm(3,i), &
				"c11 =", cNorm(4,i), "c20 =", cNorm(5,i), "c02 =", cNorm(6,i)
			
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
		CALL PlotFigure(8, "cNorm.dat", title, axes, label, cNorm)
		
	END SUBROUTINE CoefNorm_5

END MODULE Coefficient_Analysis
