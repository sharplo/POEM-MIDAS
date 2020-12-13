MODULE Prepare_Solutions

	USE Approx_Solution, ONLY: ApproxSolution
	USE Data_Structure
	USE Exact_Solution, ONLY: ExactSolution
	USE Input_Output, ONLY: LevelInfo, WriteField

CONTAINS

	SUBROUTINE PrepareSolutions()

		IMPLICIT NONE

		INTEGER :: i
		REAL, POINTER :: phi0(:,:)
		CHARACTER(LEN=20) :: fileName
		CHARACTER(LEN=2) :: axisLabel(2)

		DO i = 1, ngl

			CALL LevelInfo(i, 1)

			! Compute approximate solution
			CALL ExactSolution(i, 1, 0., phi0)	
			CALL ApproxSolution(i, 1, phi0, gl(i)%sl(1)%appSol)

			! Compute exact solution for calculating errors
			CALL ExactSolution(i, 1, tf, gl(i)%sl(1)%exSol)

			! Write approximate solution on file
			WRITE(fileName,"(A,I0.2,A)") "appSol-", i, "-1.dat"
			axisLabel(1) = "nx"; axisLabel(2) = "ny"
			CALL WriteField(1, fileName, "", axisLabel, gl(i)%sl(1)%appSol)

			! Write exact solution on file
			WRITE(fileName,"(A,I0.2,A)") "exSol-", i, "-1.dat"
			CALL WriteField(2, fileName, "", axisLabel, gl(i)%sl(1)%exSol)

			WRITE(*,"(A)")

		END DO

	END SUBROUTINE PrepareSolutions

END MODULE Prepare_Solutions
