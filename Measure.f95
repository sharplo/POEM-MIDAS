MODULE Measurements

	USE Input_Output

CONTAINS

	FUNCTION ErrorNorms(n, arr_f, arr_i, Rel)
		
		IMPLICIT NONE

		REAL :: ErrorNorms(4)
		INTEGER, INTENT(IN) :: n
		REAL, INTENT(IN) :: arr_f(n), arr_i(n)
		LOGICAL, INTENT(IN) :: Rel

		REAL :: errL1, errL2, errInf, err_i
		INTEGER :: i, errInfLoc

		errL1 = 0; errL2 = 0; errInf = -1.

		DO i = 1,n
			
			SELECT CASE (Rel)
				CASE (.FALSE.)
					err_i = ABS(arr_f(i) - arr_i(i))
				CASE (.TRUE.)
					IF (arr_i(i) /= 0.) THEN
						err_i = ABS( (arr_f(i) - arr_i(i) ) / arr_i(i) )
					ELSE
						WRITE(*,*) "Error: devided by 0!"
						STOP
					END IF
			END SELECT
			
			errL1 = errL1 + err_i
			errL2 = errL2 + err_i*err_i
			IF (err_i > errInf) THEN
				errInf = err_i
				errInfLoc = i
			END IF

		END DO
		errL1 = errL1/n
		errL2 = SQRT(errL2/n)

		ErrorNorms(1) = errL1; ErrorNorms(2) = errL2;
		ErrorNorms(3) = errInf; ErrorNorms(4) = REAL(errInfLoc)

	END FUNCTION ErrorNorms

END MODULE Measurements
