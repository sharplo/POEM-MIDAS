MODULE Refinement_Tools

	USE Input_Output

CONTAINS

	SUBROUTINE RefineLevel(scheme, level)

		IMPLICIT NONE

		CHARACTER(LEN=1), INTENT(IN) :: scheme
		CHARACTER(LEN=4), INTENT(IN) :: level

		IF (level == "next") THEN
			IF (scheme == "c") THEN
				nx = nx*2
				dx = length/nx
				dt = sigma*dx/a_adv
			ELSE IF (scheme == "t") THEN
				dt = dt/r_t
				sigma = a_adv*dt/dx
			ELSE IF (scheme == "x") THEN
				nx = nx*2
				dx = length/nx
				sigma = a_adv*dt/dx
			ELSE
				WRITE(*,*) "Error: scheme can only be 'c', 't' or 'x'!"
				STOP
			END IF
		ELSE IF (level == "prev") THEN
			IF (scheme == "c") THEN
				nx = nx/2
				dx = length/nx
				dt = sigma*dx/a_adv
			ELSE IF (scheme == "t") THEN
				dt = dt*r_t
				sigma = a_adv*dt/dx
			ELSE IF (scheme == "x") THEN
				nx = nx/2
				dx = length/nx
				sigma = a_adv*dt/dx
			ELSE
				WRITE(*,*) "Error: scheme can only be 'c', 't' or 'x'!"
				STOP
			END IF
		ELSE
			WRITE(*,*) "Error: level can only be 'next' or 'prev'!"
			STOP
		END IF
			
	END SUBROUTINE RefineLevel

END MODULE Refinement_Tools
