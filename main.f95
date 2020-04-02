PROGRAM Advection_1D

	USE Input_Output
	USE Approx_Solution
	USE Grid_Refinement_Study

	IMPLICIT NONE

	INTEGER :: p_exp, errorFlag
	REAL :: w_frac
	CHARACTER(LEN=6) :: study

	NAMELIST /inputs/ a_adv, length, t_f, sigma_i, nx_i, &
		pt, r_t, w_frac, p_exp, init, numSch, refine, study
	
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

	k = 2.*Pi/length; w = a_adv*k*w_frac
	
	IF (study == "normal") THEN

		WRITE(*,"(A)") "Calculate Approximate Solutions"
		WRITE(*,"(A)") "-------------------------------------------------------------&
			-----------------------------"
		CALL ApproxSolution()

		WRITE(*,"(A)") "Grid Refinement Studies"
		WRITE(*,"(A)") "where errors are calculated from Analytical Solutions"
		WRITE(*,"(A)") "-------------------------------------------------------------&
			-----------------------------"
		CALL NormalGRS()

	ELSE IF (study == "richex") THEN
	
		pt = pt + 2 ! calculate 2 more levels for extrapolation
		WRITE(*,"(A)") "Calculate Approximate Solutions"
		WRITE(*,"(A)") "-------------------------------------------------------------&
			-----------------------------"
		CALL ApproxSolution()

		pt = pt - 2 ! change back to original number
		WRITE(*,"(A)") "Grid Refinement Studies"
		WRITE(*,"(A)") "where errors are calculated from &
			Estimated Exact Solutions by Richardson Extrapolation"
		WRITE(*,"(A)") "-------------------------------------------------------------&
			-----------------------------"
		CALL RichGRS()

	ELSE IF (study == "coef_2") THEN
	
		pt = pt + 2 ! calculate 2 more levels for extrapolation
		WRITE(*,"(A)") "Calculate Approximate Solutions"
		WRITE(*,"(A)") "-------------------------------------------------------------&
			-----------------------------"
		CALL ApproxSolution()

		pt = pt - 2 ! change back to original number
		WRITE(*,"(A)") "Grid Refinement Studies"
		WRITE(*,"(A)") "where errors are calculated from &
			Estimated Exact Solutions Using Coefficients"
		WRITE(*,"(A)") "-------------------------------------------------------------&
			-----------------------------"
		CALL CoefGRS(p_exp)

	ELSE
		WRITE(*,*) "Error: study has no this option!"
		STOP
	END IF

END PROGRAM Advection_1D
