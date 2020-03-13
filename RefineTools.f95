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

	SUBROUTINE Extrapolation(scheme, phi_1, phi_2, phi_3, phi_es, p_es)

		IMPLICIT NONE

		CHARACTER, INTENT(IN) :: scheme
		REAL, INTENT(IN) :: phi_1(:), phi_2(:), phi_3(:)
		REAL, ALLOCATABLE, INTENT(OUT) :: phi_es(:), p_es(:)

		INTEGER :: n, i
		REAL :: e21, e32

		n = SIZE(phi_1,1)
		ALLOCATE(phi_es(n), p_es(n))
	
		IF (scheme == "c" .OR. scheme == "x") THEN
			IF (SIZE(phi_2,1) /= n*2 .OR. SIZE(phi_3,1) /= n*4) THEN
				WRITE(*,*) "Error: sizes of phi unmatched!"
				STOP
			END IF
		
			DO i = 1,n
				e21 = phi_2((i-1)*2+1) - phi_1(i)
				e32 = phi_3((i-1)*4+1) - phi_2((i-1)*2+1)
				IF (e21 == 0 .OR. (e21 <= 0 .AND. e32 >= 0) .OR. (e21 > 0 .AND. e32 <= 0)) THEN
					p_es(i) = 2.
				ELSE
					p_es(i) = -LOG10(e32/e21)
				END IF
				IF (p_es(i) < 0.5) THEN
					p_es(i) = 0.5
				ELSE IF (p_es(i) > 2.5) THEN
					p_es(i) = 2.5
				END IF
				phi_es(i) = phi_1(i) - e21/(1./2.**p_es(i) - 1.)
			END DO

		ELSE IF (scheme == "t") THEN
			IF (SIZE(phi_2,1) /= n .OR. SIZE(phi_3,1) /= n) THEN
				WRITE(*,*) "Error: sizes of phi unmatched!"
				STOP
			END IF

			DO i = 1,n
				e21 = phi_2(i) - phi_1(i)
				e32 = phi_3(i) - phi_2(i)
				IF (e21 == 0 .OR. (e21 <= 0 .AND. e32 >= 0) .OR. (e21 > 0 .AND. e32 <= 0)) THEN
					p_es(i) = 0.5 ! no reason of why this number
				ELSE
					p_es(i) = -LOG10(e32/e21)/LOG10(r_t)
				END IF
				IF (p_es(i) < 0.5) THEN
					p_es(i) = 0.5
				ELSE IF (p_es(i) > 2.5) THEN
					p_es(i) = 2.5
				END IF
				phi_es(i) = phi_3(i) + e32/(r_t**p_es(i) - 1.)
			END DO

		END IF

	END SUBROUTINE Extrapolation

END MODULE Refinement_Tools
