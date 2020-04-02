MODULE Input_Output

	IMPLICIT NONE
	
	REAL, PARAMETER :: Pi = 4.*ATAN(1.)

	INTEGER :: nx_i, pt, nx
	REAL :: a_adv, length, t_f, sigma_i, r_t, sigma, dx, dt, k, w
	CHARACTER(LEN=5) :: init
	CHARACTER(LEN=2) :: numSch
	CHARACTER :: refine

CONTAINS

	SUBROUTINE PlotFigure(fileUnit, fileName, xLabel, yLabel, lineLabel, arr)
		
		IMPLICIT NONE
		
		INTEGER, INTENT(IN) :: fileUnit
		CHARACTER(LEN=*), INTENT(IN) :: fileName, xLabel, yLabel, lineLabel(:)
		REAL, INTENT(IN) :: arr(:,:)

		INTEGER :: errorFlag, d1, d2, i, j

		d1 = SIZE(arr,1); d2 = SIZE(arr,2)
		
		IF (fileUnit == 0 .OR. fileUnit == 5 .OR. fileUnit == 6) THEN
			WRITE(*,*) "Error: fileUnit = 0,5,6 are reserved!"
			STOP
		END IF

		OPEN(UNIT=fileUnit, FILE=TRIM(fileName), IOSTAT=errorFlag)
		IF (errorFlag /= 0) THEN
			WRITE(*,*) "Error: Could not open file!"
			STOP
		END IF
		
		! Write labels
		WRITE(fileUnit,"(A, 1X, A)") TRIM(xLabel), TRIM(yLabel)
		WRITE(fileUnit,"(A, $)") TRIM(lineLabel(1))
		DO i = 2,d1
			WRITE(fileUnit,"(1X, A, $)") TRIM(lineLabel(i))
		END DO
		WRITE(fileUnit, "(A)")
		
		! Write data
		DO j = 1,d2 
			WRITE(fileUnit,"(E21.14, $)") arr(1,j)
			DO i = 2,d1
				WRITE(fileUnit, "(1X, E21.14, $)") arr(i,j)
			END DO
			WRITE(fileUnit, "(A)") 
		END DO
		WRITE(fileUnit, "(A)") 

		CLOSE(UNIT=fileUnit, IOSTAT=errorFlag)
		IF (errorFlag /= 0) THEN
			WRITE(*,*) "Error: Could not close file!"
			STOP
		END IF

	END SUBROUTINE PlotFigure

	FUNCTION ReadSol(fileUnit, fileName, d1)
		
		IMPLICIT NONE
		
		REAL, ALLOCATABLE :: ReadSol(:)
		INTEGER, INTENT(IN) :: fileUnit, d1
		CHARACTER(LEN=*), INTENT(IN) :: fileName

		INTEGER :: errorFlag, i, j
		REAL :: temp

		ALLOCATE(ReadSol(d1), STAT=errorFlag)
		IF (errorFlag /= 0) THEN
			WRITE(*,*) "Error: Could not allocate ReadSol!"
			STOP
		END IF

		IF (fileUnit == 0 .OR. fileUnit == 5 .OR. fileUnit == 6) THEN
			WRITE(*,*) "Error: fileUnit = 0,5,6 are reserved!"
			STOP
		END IF

		OPEN(UNIT=fileUnit, FILE=TRIM(fileName), IOSTAT=errorFlag)
		IF (errorFlag /= 0) THEN
			WRITE(*,*) "Error: Could not open file!"
			STOP
		END IF
		
		! Skip two rows of labels
		READ(fileUnit, *)
		READ(fileUnit, *)
		
		! Read 2nd column of data
		DO j = 1,d1 
			READ(fileUnit, "(E21.14)", ADVANCE="NO") temp
			READ(fileUnit, "(1X, E21.14)") ReadSol(j)
		END DO

		CLOSE(UNIT=fileUnit, IOSTAT=errorFlag)
		IF (errorFlag /= 0) THEN
			WRITE(*,*) "Error: Could not close file!"
			STOP
		END IF

	END FUNCTION ReadSol

END MODULE Input_Output
