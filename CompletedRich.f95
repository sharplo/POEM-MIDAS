MODULE Richardson_Extrapolation

	USE Input_Output
	USE Refinement_Tools
	USE Measurements

CONTAINS

	SUBROUTINE CompletedRich(level, p, phi_es) ! called on level 2

		IMPLICIT NONE

		INTEGER, INTENT(IN) :: level, p
		REAL, INTENT(INOUT) :: phi_es(nx)

		INTEGER :: errorFlag, i, j, nx1, nx2, gcd, stp1, stp2
		REAL, ALLOCATABLE :: phi_1(:)
		REAL :: phi_2(nx), corr(nx), alpha
		CHARACTER(LEN=20) :: fileName

		!! Read approximate solution from file
		! Level 1
		CALL RefineLevel("prev")
		WRITE(fileName, "(A,I0.2,A)") "appSol-",  level, "-1.dat"
		ALLOCATE(phi_1(nx), STAT=errorFlag)
		IF (errorFlag /= 0) THEN
			WRITE(*,*) "Error: Could not allocate phi_1!"
			STOP
		END IF	
		phi_1(:) = ReadSol(1, fileName, nx)
		nx1 = nx
		
		! Step up to the original level
		CALL RefineLevel("next")
		
		! Level 2
		WRITE(fileName, "(A,I0.2,A)") "appSol-",  level+1, "-1.dat"
		phi_2(:) = ReadSol(2, fileName, nx)
		nx2 = nx

		SELECT CASE (refine)
		CASE ("c", "x", "m", "z")
			
			! Find spatial step size
			gcd = GreatestCommonDivisor(nx1, nx2)
			stp1 = nx1/gcd; stp2 = nx2/gcd

			! Intepolate correction to shared points
			DO i = 1, nx2, stp2
				corr(i) = ( phi_2(i) - phi_1((i-1)*stp1/stp2+1) )
				corr(i) = corr(i) * r_x**p / (1. - r_x**p)
				phi_es(i) = phi_2(i) + corr(i)
			END DO

			! Intepolate corrections to non-shared points
			DO i = 1, nx2-stp2, stp2
				DO j = 1, stp2-1
					alpha = REAL(j)/stp2
					corr(i+j) = (1. - alpha)*corr(i) + alpha*corr(i + stp2)
					phi_es(i+j) = phi_2(i+j) + corr(i+j)
				END DO
			END DO
			i = nx2-stp2+1   ! Last group of points
			DO j = 1, stp2-1
				alpha = REAL(j)/stp2
				corr(i+j) = (1. - alpha)*corr(i) + alpha*corr(1)
				phi_es(i+j) = phi_2(i+j) + corr(i+j)
			END DO

		CASE DEFAULT
			WRITE(*,*) "Error: Not applied to completed Richardson extrapolation!"
			STOP
		END SELECT
		
	END SUBROUTINE CompletedRich

END MODULE Richardson_Extrapolation
