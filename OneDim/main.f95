PROGRAM Advection_Diffusion_1D

	USE Input_Output
	USE Refinement_Tools
	USE Approx_Solution
	USE Estimated_Exact_Solution
	USE Grid_Refinement_Study
	USE Coefficient_Analysis

	IMPLICIT NONE

	INTEGER :: p_xt(10), nc, errorFlag, i
	REAL :: w_frac
	CHARACTER(LEN=10) :: study
	CHARACTER(LEN=2), ALLOCATABLE :: sub(:)

	NAMELIST /inputs/ x_f, t_f, nx_i, cfl_i, a_adv, nu, &
		w_frac, pt, r_x, r_t, init, numSch, study, p_xt

  x_f = 1.; t_f = 2.5; nx_i = 8; cfl_i = 0.4; a_adv = cfl_i; nu = 0.; w_frac = 1.;
  r_x = 0.5; r_t = 0.5; pt = 5; numSch = "RK"; study = "normal"; p_xt(:) = -1
	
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
		refine = "c" ! constant cfl number
	ELSE IF (r_x*r_x == r_t) THEN
		refine = "d" ! constant diffusion number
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
	CASE ("t", "x", "m")
		cName = "C"
	CASE ("c", "d")
		cName = "D"
  CASE DEFAULT
    WRITE(*,*) "Error: refine does not have this option!"
		STOP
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

	CASE ("coeffs")
		
		SELECT CASE (refine)
		CASE ("c", "d", "t", "x")

      study = "coef1D"

			! Number of coefficients
      nc = 0
      DO i = 1, SIZE(p_xt)
        IF (p_xt(i) > 0) THEN
          nc = nc + 1
        ELSE
          EXIT
        END IF
      END DO

			! Write subscript of coefficients
			ALLOCATE(sub(nc), STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not allocate sub!"
				STOP
			END IF

			DO i = 1, nc
				WRITE(sub(i), "(I1)") p_xt(i)
			END DO

    CASE ("m")

      study = "coef2D"

      ! Number of coefficients
      nc = 0
      DO i = 1, SIZE(p_xt), 2
        IF (p_xt(i) >= 0 .AND. p_xt(i+1) >= 0) THEN
          nc = nc + 1
        ELSE
          EXIT
        END IF
      END DO

		  ! Write subscript of coefficients
		  ALLOCATE(sub(nc), STAT=errorFlag)
		  IF (errorFlag /= 0) THEN
			  WRITE(*,*) "Error: Could not allocate sub!"
			  STOP
		  END IF

		  DO i = 1, nc
			  WRITE(sub(i), "(I0.2)") p_xt((i-1)*2+1)*10 + p_xt((i-1)*2+2)
		  END DO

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
		CALL CoefSolution(study, p_xt, nc, sub)
	
		WRITE(*,"(A)") "Grid Refinement Studies"
		WRITE(*,"(A)") "where errors are calculated from &
			Estimated Exact Solutions Using Coefficients"
		WRITE(*,"(A)") "----------------------------------------------------------&
			--------------------------------"
		CALL EstimGRS(study)
			
		WRITE(*,"(A)") "Analysis of Coefficients"
		WRITE(*,"(A)") "----------------------------------------------------------&
			--------------------------------"
		CALL CoefNorm(nc, sub)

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
		CALL CompletedRichSolution(p_xt(1))
		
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
		CALL InterpolateNorm(p_xt(1))

	CASE DEFAULT
    WRITE(*,*) "Error: study does not have this option!"
		STOP
	END SELECT

END PROGRAM Advection_Diffusion_1D
