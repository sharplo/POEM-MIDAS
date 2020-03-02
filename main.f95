PROGRAM Advection_1D

	USE Input_Output
	USE Order_Verification
	USE Richardson_Extrapolation

	IMPLICIT NONE

	INTEGER :: errorFlag
	CHARACTER :: scheme

	NAMELIST /inputs/ a_adv, length, t_f, sigma_i, nx_i, &
		pt, pt_vis, r_t, r_w, scheme
	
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

	CALL GridRefinement(scheme)
!	CALL RichardsonGRS(scheme)

END PROGRAM Advection_1D
