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

	INTEGER FUNCTION  GreatestCommonDivisor(num1, num2)
	! ---------------------------------------------------------
	! This program computes the GCD of two positive integers
	! using the Euclid method.  Given a and b, a >= b, the 
	! Euclid method goes as follows:  (1) dividing a by b yields 
	! a reminder c; (2) if c is zero, b is the GCD; (3) if c is
	! no zero, b becomes a and c becomes c and go back to
	! Step (1).  This process will continue until c is zero.
	! ---------------------------------------------------------

		IMPLICIT  NONE

		INTEGER, INTENT(IN) :: num1, num2
		INTEGER :: a, b, c
		
		a = num1; b = num2

		IF (a < b) THEN       ! since a >= b must be true, they
			c = a             ! are swapped if a < b
			a = b
			b = c
		END IF
		
		DO                    ! now we have a <= b
			c = MOD(a, b)     !    compute c, the reminder
			IF (c == 0) EXIT  !    if c is zero, we are done.  GCD = b
			a = b             !    otherwise, b becomes a
			b = c             !    and c becomes b
		END DO                !    go back
		
		GreatestCommonDivisor = b

	END FUNCTION  GreatestCommonDivisor
	
END MODULE Measurements
