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
				sigma = a_adv*dt/dx
				nx = INT(x_f/dx)
			CASE ("prev")
				dx = dx/r_x
				dt = dt/r_t
				sigma = a_adv*dt/dx
				nx = INT(x_f/dx)
			CASE DEFAULT
				WRITE(*,*) "Error: move can only be 'next' or 'prev'!"
				STOP
		END SELECT
			
	END SUBROUTINE RefineLevel

END MODULE Refinement_Tools
