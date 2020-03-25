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
			
			IF (Rel .EQV. .FALSE.) THEN
				err_i = abs(arr_f(i) - arr_i(i))
			ELSE IF ( (Rel .EQV. .TRUE.) .AND. (arr_i(i) /= 0.) ) THEN
				err_i = abs( (arr_f(i) - arr_i(i) ) / arr_i(i) )
			ELSE
				WRITE(*,*) "Error: devided by 0!"
				STOP
			END IF
			
			errL1 = errL1 + err_i
			errL2 = errL2 + err_i*err_i
			IF (err_i > errInf) THEN
				errInf = err_i
				errInfLoc = i
			END IF

		END DO
		errL1 = errL1/n
		errL2 = sqrt(errL2/n)

		ErrorNorms(1) = errL1; ErrorNorms(2) = errL2;
		ErrorNorms(3) = errInf; ErrorNorms(4) = REAL(errInfLoc)

	END FUNCTION ErrorNorms

	SUBROUTINE Difference(scheme, file_1, file_2, pt_vis)

		IMPLICIT NONE

		CHARACTER, INTENT(IN) :: scheme
		CHARACTER(LEN=*), INTENT(IN) :: file_1, file_2
		INTEGER, INTENT(IN) :: pt_vis

		REAL, ALLOCATABLE :: arr_1(:), arr_2(:)
		INTEGER :: n
		CHARACTER(LEN=14) :: fileName

		IF (scheme == "c" .OR. scheme == "x") THEN
			n = nx_i*2**(pt_vis - 1)
		ELSE IF (scheme == "t") THEN
			n = nx_i
		ELSE
			WRITE(*,*) "Error: scheme can only be 'c', 't' or 'x'!"
			STOP
		END IF

		ALLOCATE(arr_1(n), arr_2(n))

		WRITE(fileName, "(A,A,I0.2,A)") file_1, "-", pt_vis, ".dat"
		arr_1(:) = ReadSol(1, fileName, n)

		WRITE(fileName, "(A,A,I0.2,A)") file_2, "-", pt_vis, ".dat"
		arr_2(:) = ReadSol(2, fileName, n)
		
	END SUBROUTINE Difference

END MODULE Measurements
