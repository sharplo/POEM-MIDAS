MODULE Refinement_Tools

	USE Input_Output

CONTAINS

	SUBROUTINE RefineLevel(move)

		IMPLICIT NONE

		CHARACTER(LEN=4), INTENT(IN) :: move

		SELECT CASE (move)
		CASE ("next")
			dx = dx*r_x
			dt = dt*r_t
			cfl = a_adv*dt/dx
      d_dif = nu*dt/(dx*dx)
			nx = NINT(x_f/dx)
		CASE ("prev")
			dx = dx/r_x
			dt = dt/r_t
			cfl = a_adv*dt/dx
      d_dif = nu*dt/(dx*dx)
			nx = NINT(x_f/dx)
		CASE DEFAULT
			WRITE(*,*) "Error: move can only be 'next' or 'prev'!"
			STOP
		END SELECT
			
	END SUBROUTINE RefineLevel

	SUBROUTINE GridVariables()

		IMPLICIT NONE

		INTEGER :: errorFlag, i, j
		REAL :: rx_level, rt_level

		ALLOCATE(grid(pt), STAT=errorFlag)
		If (errorFlag /= 0) THEN
			WRITE(*,*) "Error: Could not allocate grid!"
			STOP
		END IF

		ALLOCATE(grid(1)%nx(sublevel), grid(1)%cfl(sublevel), &
			grid(1)%dx(sublevel), grid(1)%dt(sublevel), STAT=errorFlag)
		If (errorFlag /= 0) THEN
			WRITE(*,*) "Error: Could not allocate grid variables!"
			STOP
		END IF

		! Refinement raio between levels
		SELECT CASE(refine)
		CASE ("c")
			rx_level = 0.5
			rt_level = 0.5
		CASE ("d")
			rx_level = 0.5
			rt_level = 0.25
		CASE ("t")
			rx_level = 1.
			rt_level = r_t
		CASE ("x")
			rx_level = 0.5
			rt_level = 1.
		CASE ("m")
			rx_level = 0.5
			rt_level = r_t
		CASE DEFAULT
			WRITE(*,*) "Not written yet!"
			STOP
		END SELECT

		! Coarsest level
		grid(1)%cfl(1) = cfl_i
		grid(1)%nx(1)  = nx_i
		grid(1)%dx(1)  = x_f / grid(1)%nx(1)
		grid(1)%dt(1)  = grid(1)%cfl(1) * grid(1)%dx(1) / a_adv
		DO j = 2, sublevel
			grid(1)%dx(j)  = grid(1)%dx(j-1) * r_x
			grid(1)%dt(j)  = grid(1)%dt(j-1) * r_t
			grid(1)%cfl(j) = a_adv * grid(1)%dt(j) / grid(1)%dx(j)
			grid(1)%nx(j)  = NINT( x_f / grid(1)%dx(j) )
		END DO
			
		DO i = 2, pt

			ALLOCATE(grid(i)%nx(sublevel), grid(i)%cfl(sublevel), &
				grid(i)%dx(sublevel), grid(i)%dt(sublevel), STAT=errorFlag)
			If (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not allocate grid variables!"
				STOP
			END IF

			! Refine levels
			grid(i)%dx(1)  = grid(i-1)%dx(1) * rx_level
			grid(i)%dt(1)  = grid(i-1)%dt(1) * rt_level
			grid(i)%cfl(1) = a_adv * grid(i)%dt(1) / grid(i)%dx(1)
			grid(i)%nx(1)  = NINT( x_f / grid(i)%dx(1) )

			! Refine sublevels
			DO j = 2, sublevel
				grid(i)%dx(j)  = grid(i)%dx(j-1) * r_x
				grid(i)%dt(j)  = grid(i)%dt(j-1) * r_t
				grid(i)%cfl(j) = a_adv * grid(i)%dt(j) / grid(i)%dx(j)
				grid(i)%nx(j)  = NINT( x_f / grid(i)%dx(j) )
			END DO
			
		END DO

	END SUBROUTINE GridVariables

END MODULE Refinement_Tools
