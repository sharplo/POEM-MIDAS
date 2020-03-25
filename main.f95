PROGRAM Advection_1D

	USE Input_Output
	USE Approx_Solution
	USE Grid_Refinement_Study
	USE Order_Verification
	USE Richardson_Extrapolation

	IMPLICIT NONE

	INTEGER :: errorFlag
	CHARACTER(LEN=5) :: init
	CHARACTER :: scheme
	CHARACTER(LEN=6) :: method

	NAMELIST /inputs/ a_adv, length, t_f, sigma_i, nx_i, &
		pt, pt_vis, r_t, r_w, init, scheme, method
	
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

		WRITE(*,"(A)") "Calculate Approximate Solutions"
		WRITE(*,"(A)") "-------------------------------------------------------------&
			-----------------------------"
		CALL ApproxSolution(init, scheme)

		WRITE(*,"(A)") "Grid Refinement Studies"
		WRITE(*,"(A)") "where errors are calculated from Analytical Solutions"
		WRITE(*,"(A)") "-------------------------------------------------------------&
			-----------------------------"
!		CALL GridRefinement(scheme)
		CALL NormalGRS(init, scheme)

	ELSE IF (method == "richex") THEN
	
		pt = pt + 2 ! calculate 2 more levels for extrapolation
		WRITE(*,"(A)") "Calculate Approximate Solutions"
		WRITE(*,"(A)") "-------------------------------------------------------------&
			-----------------------------"
		CALL ApproxSolution(init, scheme)

		pt = pt - 2 ! change back to original number
		WRITE(*,"(A)") "Grid Refinement Studies"
		WRITE(*,"(A)") "where errors are calculated from &
			Estimated Exact Solutions by Richardson Extrapolation"
		WRITE(*,"(A)") "-------------------------------------------------------------&
			-----------------------------"
!		CALL RichardsonGRS(scheme)
		CALL RichGRS(init, scheme)

	ELSE IF (method == "coef_2") THEN
	
		pt = pt + 2 ! calculate 2 more levels for extrapolation
		WRITE(*,"(A)") "Calculate Approximate Solutions"
		WRITE(*,"(A)") "-------------------------------------------------------------&
			-----------------------------"
		CALL ApproxSolution(init, scheme)

		pt = pt - 2 ! change back to original number
		WRITE(*,"(A)") "Grid Refinement Studies"
		WRITE(*,"(A)") "where errors are calculated from &
			Estimated Exact Solutions Using Coefficients"
		WRITE(*,"(A)") "-------------------------------------------------------------&
			-----------------------------"
		CALL CoefGRS(init, scheme)

	ELSE
		WRITE(*,*) "Error: method has no this option!"
		STOP
	END IF

END PROGRAM Advection_1D
