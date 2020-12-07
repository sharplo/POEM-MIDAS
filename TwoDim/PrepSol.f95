MODULE Prepare_Solutions

	USE Approx_Solution, ONLY: ApproxSolution
	USE Data_Structure
	USE Exact_Solution, ONLY: ExactSolution
	USE Input_Output, ONLY: WriteField

CONTAINS

	SUBROUTINE PrepareSolutions()

		IMPLICIT NONE

		INTEGER :: i
		REAL, ALLOCATABLE :: exSol(:,:), appSol(:,:)
		CHARACTER(LEN=20) :: fileName
		CHARACTER(LEN=2) :: axisLabel(2)

		DO i = 1, ngl

			WRITE(*,"(A,1X,I2)") "Refinement level", i

			! Compute approximate solution
			CALL ExactSolution(i, 1, 0., exSol)	
			CALL ApproxSolution(i, 1, exSol, appSol)

			! Write approximate solution on file
			WRITE(fileName,"(A,I0.2,A)") "appSol-", i, "-1.dat"
			axisLabel(1) = "nx"; axisLabel(2) = "ny"
			CALL WriteField(1, fileName, "", axisLabel, appSol)

			! Compute exact solution for calculating errors
			CALL ExactSolution(i, 1, tf, exSol)

			! Write exact solution on file
			WRITE(fileName,"(A,I0.2,A)") "exSol-", i, "-1.dat"
			CALL WriteField(2, fileName, "", axisLabel, exSol)

			WRITE(*,"(A)")

		END DO

	END SUBROUTINE PrepareSolutions

END MODULE Prepare_Solutions
