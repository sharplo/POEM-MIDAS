PROGRAM Advection_1D

	USE Input_Output
	USE Order_Verification
	USE Richardson_Extrapolation

	IMPLICIT NONE

	INTEGER :: errorFlag
	CHARACTER :: scheme
	CHARACTER(LEN=6) :: method

	NAMELIST /inputs/ a_adv, length, t_f, sigma_i, nx_i, &
		pt, pt_vis, r_t, r_w, scheme, method
	
	OPEN(1, FILE="par.txt", STATUS="old", IOSTAT=errorFLAG)
	IF (errorFlag /= 0) THEN
		WRITE(*,*) "Error: could not open file!"
		STOP
	END IF
	READ(1, inputs)
	CLOSE(1, IOSTAT=errorFlag)
	IF (errorFlag /= 0) THEN
		WRITE(*,*) "Error: could not close file!"
		STOP
	END IF
	WRITE(*, inputs)

	k = 2.*Pi/length; w = a_adv*k*r_w

	IF (method == "normal") THEN
		CALL GridRefinement(scheme)
	ELSE IF (method == "richex") THEN
		CALL RichardsonGRS(scheme)
	ELSE
		WRITE(*,*) "Error: method has no this option!"
		STOP
	END IF

END PROGRAM Advection_1D
