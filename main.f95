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

	NAMELIST /inputs/ x_f, t_f, sigma_i, a_adv, nx_i, &
		pt, r_x, r_t, w_frac, init, numSch, study, p_exp
	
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

	k = 2.*Pi/x_f; w = a_adv*k*w_frac

	IF (r_x == r_t .AND. r_x == 0.5) THEN
		refine = "c"
	ELSE IF (r_x == 1. .AND. r_t /= 1.) THEN
		refine = "t"
	ELSE IF (r_x == 0.5 .AND. r_t == 1.) THEN
		refine = "x"
	ELSE IF (r_x == 0.5 .AND. r_t /= 1.) THEN
		refine = "m"
	ELSE
		WRITE(*,*) "Error: Unaccepted values of r_x, r_t!"
		STOP
	END IF

	SELECT CASE (study)

		CASE ("normal")

			WRITE(*,"(A)") "Calculate Approximate Solutions"
			WRITE(*,"(A)") "----------------------------------------------------------&
				--------------------------------"
			CALL ApproxSolution()

			WRITE(*,"(A)") "Grid Refinement Studies"
			WRITE(*,"(A)") "where errors are calculated from Analytical Solutions"
			WRITE(*,"(A)") "----------------------------------------------------------&
				--------------------------------"
			CALL NormalGRS()

		CASE ("richex")
	
			pt = pt + 2 ! calculate 2 more levels for extrapolation
			WRITE(*,"(A)") "Calculate Approximate Solutions"
			WRITE(*,"(A)") "----------------------------------------------------------&
				--------------------------------"
			CALL ApproxSolution()
			pt = pt - 2 ! change back to original number

			WRITE(*,"(A)") "Calculate Estimated Exact Solutions"
			WRITE(*,"(A)") "----------------------------------------------------------&
				--------------------------------"
			CALL RichSolution()
		
			WRITE(*,"(A)") "Grid Refinement Studies"
			WRITE(*,"(A)") "where errors are calculated from &
				Estimated Exact Solutions by Richardson Extrapolation"
			WRITE(*,"(A)") "----------------------------------------------------------&
				--------------------------------"
			CALL EstimGRS(study)

		CASE ("coef_2")
	
			IF (refine == "t") THEN
				study = "sysC2"
			ELSE IF (refine == "c") THEN
				study = "sysD2"
			ELSE
				WRITE(*,*) "Error: not written yet!"
				STOP
			END IF
			
			pt = pt + 2 ! calculate 2 more levels for extrapolation
			WRITE(*,"(A)") "Calculate Approximate Solutions"
			WRITE(*,"(A)") "----------------------------------------------------------&
				--------------------------------"
			CALL ApproxSolution()
			pt = pt - 2 ! change back to original number
		
			WRITE(*,"(A)") "Calculate Estimated Exact Solutions"
			WRITE(*,"(A)") "----------------------------------------------------------&
				--------------------------------"
			CALL CoefSolution_2(p_exp, study)

			WRITE(*,"(A)") "Grid Refinement Studies"
			WRITE(*,"(A)") "where errors are calculated from &
				Estimated Exact Solutions Using Coefficients"
			WRITE(*,"(A)") "----------------------------------------------------------&
				--------------------------------"
			CALL EstimGRS(study)
		
			WRITE(*,"(A)") "Analysis of Coefficients"
			WRITE(*,"(A)") "----------------------------------------------------------&
				--------------------------------"
			CALL CoefNorm_2(p_exp)

		CASE ("coef_5")
			
			IF (refine /= "m") THEN
				WRITE(*,*) "Error: coef_5 admits only 'm'!"
				STOP
			END IF
	
			pt = pt + 5 ! calculate 2 more levels for extrapolation
			WRITE(*,"(A)") "Calculate Approximate Solutions"
			WRITE(*,"(A)") "----------------------------------------------------------&
				--------------------------------"
			CALL ApproxSolution()
			pt = pt - 5 ! change back to original number
		
			WRITE(*,"(A)") "Calculate Estimated Exact Solutions"
			WRITE(*,"(A)") "----------------------------------------------------------&
				--------------------------------"
			CALL CoefSolution_5()
		
			WRITE(*,"(A)") "Grid Refinement Studies"
			WRITE(*,"(A)") "where errors are calculated from &
				Estimated Exact Solutions Using Coefficients"
			WRITE(*,"(A)") "----------------------------------------------------------&
				--------------------------------"
			CALL EstimGRS(study)
			
			WRITE(*,"(A)") "Analysis of Coefficients"
			WRITE(*,"(A)") "----------------------------------------------------------&
				--------------------------------"
			CALL CoefNorm_5()

		CASE DEFAULT
			WRITE(*,*) "Error: study has no this option!"
			STOP
	END SELECT

END PROGRAM Advection_1D
