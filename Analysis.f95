MODULE Coefficient_Analysis
	
	USE Input_Output
	USE Refinement_Tools

CONTAINS
	
	SUBROUTINE CoefNorm(study, p_exp)

		IMPLICIT NONE

		CHARACTER(LEN=6), INTENT(IN) :: study
		INTEGER, INTENT(IN) :: p_exp

		REAL, ALLOCATABLE :: c1(:), c2(:), cNorm(:,:)
		INTEGER :: errorFlag, i
		CHARACTER(LEN=8) :: label(3)
		CHARACTER(LEN=20) :: fileName

		sigma = sigma_i
		nx = nx_i
		dx = length/nx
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

			! Read exact solution from file
			WRITE(fileName, "(A,I0.2,A)") "c1-",  i, ".dat"
			c1(:) = ReadSol(2, fileName, nx)
			
			! Read approximate solution from file
			WRITE(fileName, "(A,I0.2,A)") "c2-",  i, ".dat"
			c2(:) = ReadSol(1, fileName, nx)
		
			! Calculate L2-norm of coefficients
			cNorm(1,i) = LOG10(dt)
			cNorm(2,i) = LOG10(NORM2(c1)/nx)
			cNorm(3,i) = LOG10(NORM2(c2)/nx)

			WRITE(*,"(3(A,1X,E13.6,1X))") &
				"log(dt) = ", cNorm(1,i), "c1 = ", cNorm(2,i), "c2 = ", cNorm(3,i)
			
			DEALLOCATE(c1, c2, STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not deallocate c1,c2!"
				STOP
			END IF

			! Refine grids for loop i+1
			CALL RefineLevel("next")
			WRITE(*,"(A)")

		END DO
	
		label(1) = "x_i"
		WRITE(label(2), "(A,I1,A,I1)") "c", p_exp, "*dt^", p_exp
		WRITE(label(3), "(A,I1,A,I1)") "c", p_exp+1, "*dt^", p_exp+1
		CALL PlotFigure(11, "cNorm.dat", "log(dt)", "log(L2)", label, cNorm)
		
	END SUBROUTINE CoefNorm

END MODULE Coefficient_Analysis
