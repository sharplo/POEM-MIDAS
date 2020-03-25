MODULE Exact_Solution

	USE Input_Output

CONTAINS

	SUBROUTINE ExactSolution(init, time, exSol)

		IMPLICIT NONE

		CHARACTER(LEN=*), INTENT(IN) :: init
		REAL, INTENT(IN) :: time
		REAL, INTENT(INOUT) :: exSol(:)

		INTEGER :: n, i
		REAL :: x_adv

		n = SIZE(exSol,1)

		IF (TRIM(init) == "cos") THEN
			DO i = 1,n
				exSol(i) = 2. + cos(k*dx*REAL(i-1) - w*time)
			END DO
		ELSE IF (TRIM(init) == "gauss") THEN
			DO i = 1,n
				x_adv = MODULO(dx*REAL(i-1) - a_adv*time, length)
				exSol(i) = 1./4. + 1./4.*exp(-30.*(x_adv - 1./2.)**2)
			END DO
		ELSE
			WRITE(*,*) "Error: init can only be 'cos' or 'gauss'!"
			STOP
		END IF

	END SUBROUTINE ExactSolution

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

	SUBROUTINE Coef_2(scheme, p, phi_1, phi_2, phi_3, phi_es, coef)

		IMPLICIT NONE

		CHARACTER, INTENT(IN) :: scheme
		REAL, INTENT(IN) :: p, phi_1(:), phi_2(:), phi_3(:)
		REAL, ALLOCATABLE, INTENT(OUT) :: phi_es(:), coef(:,:)

		INTEGER :: n, i
		REAL :: e21, e32, h, rp, rp1, k1, k2, k3, k4

		n = SIZE(phi_1,1)
		ALLOCATE(phi_es(n), coef(2,n))

		IF (scheme == "c" .OR. scheme == "x") THEN
			
			DO i = 1,n
				e21 = phi_2((i-1)*2+1) - phi_1(i)
				e32 = phi_3((i-1)*4+1) - phi_2((i-1)*2+1)
			END DO

		ELSE IF (scheme == "t") THEN
			
			! Temporary variables for calculating coef
			h = dt
			rp = r_t**p; rp1 = rp*r_t
			k1 = rp/( (rp - 1.)*(r_t - 1.)*h**p )
			k2 = rp1*r_t/( (rp1 - 1.)*(r_t - 1.)*h**(p+1) )
			k3 = 1./( rp*(rp - 1.)*(r_t - 1.) )
			k4 = 1./( rp*(rp1 - 1.)*(r_t - 1.) )
	
			DO i = 1,n
				e21 = phi_2(i) - phi_1(i)
				e32 = phi_3(i) - phi_2(i)
				coef(1,i) = k1*(e21 - rp1*e32)
				coef(2,i) = k2*(rp*e32 - e21)
				phi_es(i) = phi_3(i) - k3*(e21 - rp1*e32) - k4*(rp*e32 - e21)
			END DO

		END IF

	END SUBROUTINE Coef_2

END MODULE Exact_Solution
