MODULE Input_Output

	IMPLICIT NONE
	
	REAL, PARAMETER :: Pi = 4.*ATAN(1.)

	INTEGER :: nx_i, pt, pt_vis, nx
	REAL :: a_adv, length, t_f, sigma_i, r_t, r_w, sigma, dx, dt, k, w

CONTAINS

	SUBROUTINE PlotFigure(fileUnit, fileName, xLabel, yLabel, lineLabel, nx, ny, arr)
		
		IMPLICIT NONE
		
		INTEGER, INTENT(IN) :: fileUnit, nx, ny
		CHARACTER(LEN=*), INTENT(IN) :: fileName, xLabel, yLabel, lineLabel(nx)
		REAL, INTENT(IN) :: arr(nx,ny)

		INTEGER :: errorFlag, i, j
		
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
		DO i = 1,nx
			WRITE(fileUnit,"(1X, A, $)") TRIM(lineLabel(i))
		END DO
		WRITE(fileUnit, "(A)")
		
		! Write data
		DO j = 1,ny 
			WRITE(fileUnit,"(E17.10, $)") arr(1,j)
			DO i = 2,nx
				WRITE(fileUnit, "(1X, E17.10, $)") arr(i,j)
			END DO
			WRITE(fileUnit, "(A)") 
		END DO

		CLOSE(UNIT=fileUnit, IOSTAT=errorFlag)
		IF (errorFlag /= 0) THEN
			WRITE(*,*) "Error: Could not close file!"
			STOP
		END IF

	END SUBROUTINE PlotFigure

END MODULE Input_Output
