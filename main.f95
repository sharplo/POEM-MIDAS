PROGRAM Advection_1D

	USE Input_Output
	USE Approx_Solution
	USE Estimated_Exact_Solution
	USE Grid_Refinement_Study
	USE Coefficient_Analysis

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

		WRITE(*,"(A)") "Calculate Estimated Exact Solutions"
		WRITE(*,"(A)") "-------------------------------------------------------------&
			-----------------------------"
		CALL RichSolution()
		
		WRITE(*,"(A)") "Grid Refinement Studies"
		WRITE(*,"(A)") "where errors are calculated from &
			Estimated Exact Solutions by Richardson Extrapolation"
		WRITE(*,"(A)") "-------------------------------------------------------------&
			-----------------------------"
		CALL EstimGRS(study)

	ELSE IF (study == "coef_2") THEN
	
		pt = pt + 2 ! calculate 2 more levels for extrapolation
		WRITE(*,"(A)") "Calculate Approximate Solutions"
		WRITE(*,"(A)") "-------------------------------------------------------------&
			-----------------------------"
		CALL ApproxSolution()
		pt = pt - 2 ! change back to original number
		
		WRITE(*,"(A)") "Calculate Estimated Exact Solutions"
		WRITE(*,"(A)") "-------------------------------------------------------------&
			-----------------------------"
		CALL CoefSolution(p_exp)

		WRITE(*,"(A)") "Grid Refinement Studies"
		WRITE(*,"(A)") "where errors are calculated from &
			Estimated Exact Solutions Using Coefficients"
		WRITE(*,"(A)") "-------------------------------------------------------------&
			-----------------------------"
		CALL EstimGRS(study)
		
		WRITE(*,"(A)") "Analysis of Coefficients"
		WRITE(*,"(A)") "-------------------------------------------------------------&
			-----------------------------"
		CALL CoefNorm(p_exp)

	ELSE IF (study == "coef_5") THEN
	
		pt = pt + 5 ! calculate 2 more levels for extrapolation
		WRITE(*,"(A)") "Calculate Approximate Solutions"
		WRITE(*,"(A)") "-------------------------------------------------------------&
			-----------------------------"
		CALL ApproxSolution()
		pt = pt - 5 ! change back to original number
		
		WRITE(*,"(A)") "Calculate Estimated Exact Solutions"
		WRITE(*,"(A)") "-------------------------------------------------------------&
			-----------------------------"
		CALL CoefSolution_5()
		
		WRITE(*,"(A)") "Grid Refinement Studies"
		WRITE(*,"(A)") "where errors are calculated from &
			Estimated Exact Solutions Using Coefficients"
		WRITE(*,"(A)") "-------------------------------------------------------------&
			-----------------------------"
		CALL EstimGRS(study)
			
	ELSE
		WRITE(*,*) "Error: study has no this option!"
		STOP
	END IF

END PROGRAM Advection_1D
