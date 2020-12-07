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
		print*, "L1", L1, "L2", L2

		ErrorNorms(1) = L1; ErrorNorms(2) = L2; ErrorNorms(3) = L8
		ErrorNorms(4) = REAL(L8_loc(1)); ErrorNorms(5) = REAL(L8_loc(2))

	END FUNCTION ErrorNorms

END MODULE Measurements
