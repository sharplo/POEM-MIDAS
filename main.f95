PROGRAM Advection_1D

	USE Input_Output
	USE Refinement_Tools
	USE Approx_Solution
	USE Estimated_Exact_Solution
	USE Grid_Refinement_Study
	USE Coefficient_Analysis

	IMPLICIT NONE

	INTEGER :: p_exp, p_last, nc, errorFlag, i
	REAL :: w_frac
	CHARACTER(LEN=10) :: study
	CHARACTER(LEN=2), ALLOCATABLE :: sub(:)

	NAMELIST /inputs/ x_f, t_f, nx_i, sigma_i, a_adv, nu, &
		w_frac, pt, r_x, r_t, init, numSch, study, p_exp, p_last
	
	OPEN(1, FILE="par.txt", STATUS="old", IOSTAT=errorFlag)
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

	! Constants for cosine initial condition
	k_wave = 2.*Pi/x_f
	w_wave = a_adv*k_wave*w_frac

	! Determine refinement method
	IF (r_x == r_t) THEN
		refine = "c" ! constant cfl
	ELSE IF (r_x == 1. .AND. r_t /= 1.) THEN
		refine = "t"
	ELSE IF (r_x == 0.5 .AND. r_t == 1.) THEN
		refine = "x"
	ELSE IF (r_x == 0.5 .AND. r_t /= 1.) THEN
		refine = "m" ! mixed
	ELSE
		WRITE(*,*) "Error: Unaccepted values of r_x, r_t!"
		STOP
	END IF

	! Write name of coefficients
	SELECT CASE (refine)
	CASE ("t", "x")
		cName = "C"
	CASE ("c")
		cName = "D"
	END SELECT

	SELECT CASE (study)
	CASE ("normal")

		sublevel = 1
		CALL GridVariables()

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
		
		sublevel = 1
		CALL GridVariables()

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

	CASE ("coef1D")
		
		SELECT CASE (refine)
		CASE ("t", "c", "x")
			! Number of coefficients
			nc = p_last - p_exp + 1

			! Write subscript of coefficients
			ALLOCATE(sub(nc), STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not allocate sub!"
				STOP
			END IF

			DO i = 1, nc
				WRITE(sub(i), "(I1)") p_exp + i-1
			END DO

		CASE DEFAULT
			WRITE(*,*) "Error: coef1D admits only 't' or 'c' or 'x'!"
			STOP
		END SELECT
	
		pt = pt + nc ! calculate nc more levels for extrapolation

		sublevel = 1
		CALL GridVariables()

		WRITE(*,"(A)") "Calculate Approximate Solutions"
		WRITE(*,"(A)") "----------------------------------------------------------&
			--------------------------------"
		CALL ApproxSolution()

		pt = pt - nc ! change back to original number
		
		WRITE(*,"(A)") "Calculate Estimated Exact Solutions"
		WRITE(*,"(A)") "----------------------------------------------------------&
			--------------------------------"
		CALL CoefSolution_1D(p_exp, nc, sub)
	
		WRITE(*,"(A)") "Grid Refinement Studies"
		WRITE(*,"(A)") "where errors are calculated from &
			Estimated Exact Solutions Using Coefficients"
		WRITE(*,"(A)") "----------------------------------------------------------&
			--------------------------------"
		CALL EstimGRS(study)
			
		WRITE(*,"(A)") "Analysis of Coefficients"
		WRITE(*,"(A)") "----------------------------------------------------------&
			--------------------------------"
		CALL CoefNorm_1D(p_exp, nc, sub)

	CASE ("coef_5")
			
		IF (refine /= "m") THEN
			WRITE(*,*) "Error: coef_5 admits only 'm'!"
			STOP
		END IF

		pt = pt + 5 ! calculate 5 more levels for extrapolation
		
		sublevel = 1
		CALL GridVariables()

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

	CASE ("coef_m")
			
		IF (refine /= "m") THEN
			WRITE(*,*) "Error: coef_m admits only 'm'!"
			STOP
		END IF

		pt = pt + 3 ! calculate 3 more levels for extrapolation
		
		sublevel = 1
		CALL GridVariables()

		WRITE(*,"(A)") "Calculate Approximate Solutions"
		WRITE(*,"(A)") "----------------------------------------------------------&
			--------------------------------"
		CALL ApproxSolution()

		pt = pt - 3 ! change back to original number
		
		WRITE(*,"(A)") "Calculate Estimated Exact Solutions"
		WRITE(*,"(A)") "----------------------------------------------------------&
			--------------------------------"
		CALL CoefSolution_m()
		
		WRITE(*,"(A)") "Grid Refinement Studies"
		WRITE(*,"(A)") "where errors are calculated from &
			Estimated Exact Solutions Using Coefficients"
		WRITE(*,"(A)") "----------------------------------------------------------&
			--------------------------------"
		CALL EstimGRS(study)
			
		WRITE(*,"(A)") "Analysis of Coefficients"
		WRITE(*,"(A)") "----------------------------------------------------------&
			--------------------------------"
		CALL CoefNorm_m()

	CASE ("complt")

		pt = pt + 1 ! calculate 1 more level for extrapolation
		
		sublevel = 1
		CALL GridVariables()

		WRITE(*,"(A)") "Calculate Approximate Solutions"
		WRITE(*,"(A)") "----------------------------------------------------------&
			--------------------------------"
		CALL ApproxSolution()

		pt = pt - 1 ! change back to original number

		WRITE(*,"(A)") "Calculate Estimated Exact Solutions"
		WRITE(*,"(A)") "----------------------------------------------------------&
			--------------------------------"
		CALL CompletedRichSolution(p_exp)
		
		WRITE(*,"(A)") "Grid Refinement Studies"
		WRITE(*,"(A)") "where errors are calculated from &
			Estimated Exact Solutions by Completed Richardson Extrapolation"
		WRITE(*,"(A)") "----------------------------------------------------------&
			--------------------------------"
		CALL EstimGRS(study)

		WRITE(*,"(A)") "Analysis of Solution"
		WRITE(*,"(A)") "----------------------------------------------------------&
			--------------------------------"
		CALL CompletedNorm()

	CASE ("interp")

		sublevel = 3
		CALL GridVariables()

		WRITE(*,"(A)") "Calculate Approximate Solutions"
		WRITE(*,"(A)") "----------------------------------------------------------&
			--------------------------------"
		CALL ApproxSolution()

		WRITE(*,"(A)") "Analysis of Coefficient Terms"
		WRITE(*,"(A)") "----------------------------------------------------------&
			--------------------------------"
		CALL InterpolateNorm(p_exp)

	CASE DEFAULT
    WRITE(*,*) "Error: study does not have this option!"
		STOP
	END SELECT

END PROGRAM Advection_1D
