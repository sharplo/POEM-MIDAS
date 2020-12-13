MODULE Input_Output

	USE Data_Structure

CONTAINS

	SUBROUTINE LevelInfo(igl, isl)

		IMPLICIT NONE

		INTEGER, INTENT(IN) :: igl, isl

		WRITE(*,"(A,1X,I0.2,A,I1)") "Refinement level:", igl, "-", isl
		WRITE(*,"(3(A,1X,I5,1X),3(A,1X,E12.6,1X))") &
			"nt =", gl(igl)%sl(isl)%nt, "nx =", gl(igl)%sl(isl)%nx, &
			"ny =", gl(igl)%sl(isl)%ny, "cflx =", gl(igl)%sl(isl)%cflx, &
			"cfly =", gl(igl)%sl(isl)%cfly, "dif =", gl(igl)%sl(isl)%dif

	END SUBROUTINE LevelInfo

	SUBROUTINE WriteField(fileUnit, fileName, title, axisLabel, field)

		IMPLICIT NONE

		INTEGER, INTENT(IN) :: fileUnit
		CHARACTER(LEN=*), INTENT(IN) :: fileName, title, axisLabel(2)
		REAL, INTENT(IN) :: field(:,:)

		INTEGER :: ef, d1, d2, i, j

		d1 = SIZE(field,1); d2 = SIZE(field,2)

		IF (fileUnit == 0 .OR. fileUnit == 5 .OR. fileUnit == 6) THEN
			WRITE(*,*) "Error: fileUnit = 0,5,6 are reserved !"
			STOP
		END IF

		OPEN(UNIT=fileUnit, FILE=TRIM(fileName), IOSTAT=ef)
		IF (ef /= 0) THEN
			WRITE(*,*) "Error: Cannot open file !"
			STOP
		END IF

		! Write title and labels
		WRITE(fileUnit, "(A)") TRIM(title) ! title
		WRITE(fileUnit, "(A,1X,A)") TRIM(axisLabel(1)), TRIM(axisLabel(2)) ! x,y-axis
		WRITE(fileUnit, "(I5,1X,I5)") d1, d2

		! Write field
		DO j = 1, d2
			WRITE(fileUnit, "(E24.17,$)") field(1,j)
			DO i = 2, d1
				WRITE(fileUnit, "(1X,E24.17,$)") field(i,j)
			END DO
			WRITE(fileUnit, "(A)")
		END DO
		WRITE(fileUnit, "(A)")

		CLOSE(UNIT=fileUnit, IOSTAT=ef)
		IF (ef /= 0) THEN
			WRITE(*,*) "Error: Cannot close file !"
			STOP
		END IF

	END SUBROUTINE WriteField

	SUBROUTINE ReadField(fileUnit, fileName, field)

		IMPLICIT NONE

		INTEGER, INTENT(IN) :: fileUnit
		CHARACTER(LEN=*), INTENT(IN) :: fileName
		REAL, ALLOCATABLE, INTENT(OUT) :: field(:,:)

		INTEGER :: ef, d1, d2, i, j

		IF (fileUnit == 0 .OR. fileUnit == 5 .OR. fileUnit == 6) THEN
			WRITE(*,*) "Error: fileUnit = 0,5,6 are reserved !"
			STOP
		END IF

		OPEN(UNIT=fileUnit, FILE=TRIM(fileName), STATUS="old", IOSTAT=ef)
		IF (ef /= 0) THEN
			WRITE(*,*) "Error: Cannot open file !"
			STOP
		END IF

		! Skip title and labels but read dimensions
		READ(fileUnit, *)
		READ(fileUnit, *)
		READ(fileUnit, "(I5,1X,I5)") d1, d2

		ALLOCATE(field(d1,d2), STAT=ef)
		IF (ef /= 0) THEN
			WRITE(*,*) "Error: Cannot allocate field !"
			STOP
		END IF

		! Read field
		DO j = 1, d2
			DO i = 1, d1 - 1
				READ(fileUnit, "(E24.17,1X)", ADVANCE="no") field(i,j)
			END DO
			READ(fileUnit, "(E24.17)") field(d1,j)
		END DO

		CLOSE(UNIT=fileUnit, IOSTAT=ef)
		IF (ef /= 0) THEN
			WRITE(*,*) "Error: Cannot close file !"
			STOP
		END IF

	END SUBROUTINE ReadField

	SUBROUTINE PlotLine(fileUnit, fileName, title, axisLabel, lineLabel, arr)
		
		IMPLICIT NONE
		
		INTEGER, INTENT(IN) :: fileUnit
		CHARACTER(LEN=*), INTENT(IN) :: fileName, title, axisLabel(2), lineLabel(:)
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
		
		! Write title and labels
		WRITE(fileUnit,"(A)") TRIM(title) ! title
		WRITE(fileUnit,"(A,1X,A)") TRIM(axisLabel(1)), TRIM(axisLabel(2)) ! x,y-axis
		WRITE(fileUnit,"(A, $)") TRIM(axisLabel(1)) ! x-axis
		DO i = 1, d1-1
			WRITE(fileUnit,"(1X, A, $)") TRIM(lineLabel(i))
		END DO
		WRITE(fileUnit, "(A)")
		
		! Write data
		DO j = 1, d2 
			WRITE(fileUnit, "(E24.17, $)") arr(1,j)
			DO i = 2, d1
				WRITE(fileUnit, "(1X, E24.17, $)") arr(i,j)
			END DO
			WRITE(fileUnit, "(A)") 
		END DO
		WRITE(fileUnit, "(A)") 

		CLOSE(UNIT=fileUnit, IOSTAT=errorFlag)
		IF (errorFlag /= 0) THEN
			WRITE(*,*) "Error: Could not close file!"
			STOP
		END IF

	END SUBROUTINE PlotLine

END MODULE Input_Output
