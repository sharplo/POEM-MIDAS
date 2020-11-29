MODULE Approx_Solution

	USE Compute_Exact_Sol
	USE Input_Output
	USE Dynamics

CONTAINS

	SUBROUTINE ApproxSolution(igl)

		IMPLICIT NONE

		INTEGER, INTENT(IN) :: igl

		INTEGER :: i
		REAL, ALLOCATABLE :: exSol(:,:), appSol(:,:)
		CHARACTER(LEN=20) :: fileName
		CHARACTER(LEN=2) :: axisLabel(2)

		DO i = 1, igl

			WRITE(*,"(A,1X,I2)") "Refinement level", i

			CALL ExactSolution(i, 1, tf, exSol)	
			CALL RK2_U2(i, 1, exSol, appSol)

			WRITE(fileName,"(A,I0.2,A)") "appSol-", i, "-1.dat"
			axisLabel(1) = "nx"; axisLabel(2) = "ny"
			CALL WriteField(1, fileName, "", axisLabel, appSol)

			CALL ExactSolution(i, 1, tf, exSol)

			WRITE(fileName,"(A,I0.2,A)") "exSol-", i, "-1.dat"
			CALL WriteField(2, fileName, "", axisLabel, exSol)

			WRITE(*,"(A)")

		END DO

	END SUBROUTINE ApproxSolution

END MODULE Approx_Solution
