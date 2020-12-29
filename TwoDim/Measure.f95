MODULE Measurements

CONTAINS

	FUNCTION ErrorNorms(arr_f, arr_i, Rel)

		IMPLICIT NONE

		REAL :: ErrorNorms(5)
		REAL, INTENT(IN) :: arr_f(:,:), arr_i(:,:)
		LOGICAL, INTENT(IN) :: Rel

		REAL :: L1, L2, L8, err
		INTEGER :: L8_loc(2), d1, d2, i, j

		IF (SIZE(arr_i,1) /= SIZE(arr_f,1) .OR. SIZE(arr_i,2) /= SIZE(arr_f,2)) THEN
			print*, SIZE(arr_i,1), SIZE(arr_f,1) , SIZE(arr_i,2) , SIZE(arr_f,2)
			WRITE(*,*) "Error: Dimension of arr_i and arr_f do not match !"
			STOP
		END IF

		d1 = SIZE(arr_i,1); d2 = SIZE(arr_i,2)
		L1 = 0.; L2 = 0.; L8 = -1.

		DO j = 1, d2
			DO i = 1, d1

				IF (Rel) THEN
					err = ABS( (arr_f(i,j) - arr_i(i,j)) / arr_i(i,j) )
				ELSE
					err = ABS(arr_f(i,j) - arr_i(i,j))
				END IF

				L1 = L1 + err
				L2 = L2 + err*err
				IF (err > L8) THEN
					L8 = err
					L8_loc(1) = i
					L8_loc(2) = j
				END IF

			END DO
		END DO

		L1 = L1/(d1*d2); L2 = SQRT(L2/(d1*d2))

		ErrorNorms(1) = L1; ErrorNorms(2) = L2; ErrorNorms(3) = L8
		ErrorNorms(4) = REAL(L8_loc(1)); ErrorNorms(5) = REAL(L8_loc(2))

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
