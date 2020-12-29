MODULE Prepare_Solutions

	USE Approx_Solution, ONLY: ApproxSolution
	USE Data_Structure
	USE Exact_Solution, ONLY: ExactSolution
	USE Input_Output, ONLY: LevelInfo, WriteField

CONTAINS

	SUBROUTINE PrepareSolutions()

		IMPLICIT NONE

		INTEGER :: i, j
		REAL, POINTER :: phi0(:,:)
		CHARACTER(LEN=20) :: fileName
		CHARACTER(LEN=2) :: axisLabel(2)

		DO i = 1, ngl
			DO j = 1, nsl

				CALL LevelInfo(i, j)
	
				! Compute approximate solution
				CALL ExactSolution(i, j, 0., phi0)	
				CALL ApproxSolution(i, j, phi0, gl(i)%sl(j)%appSol)
	
				! Compute exact solution for calculating errors
				CALL ExactSolution(i, j, tf, gl(i)%sl(j)%exSol)
	
				! Write approximate solution on file
				WRITE(fileName,"(A,I0.2,A,I1,A)") "appSol-", i, "-", j, ".dat"
				axisLabel(1) = "nx"; axisLabel(2) = "ny"
				CALL WriteField(1, fileName, "", axisLabel, gl(i)%sl(j)%appSol)
	
				! Write exact solution on file
				WRITE(fileName,"(A,I0.2,A,I1,A)") "exSol-", i, "-", j, ".dat"
				CALL WriteField(2, fileName, "", axisLabel, gl(i)%sl(j)%exSol)
	
				WRITE(*,"(A)")

			END DO
		END DO

	END SUBROUTINE PrepareSolutions

END MODULE Prepare_Solutions
