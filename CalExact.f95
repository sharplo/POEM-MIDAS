MODULE Calculate_Exact

	USE Input_Output
	USE Refinement_Tools
	USE Matrix_Inverse

CONTAINS

	SUBROUTINE ExactSolution(time, exSol)

		IMPLICIT NONE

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

	SUBROUTINE Extrapolation(level, phi_es, p_es)

		IMPLICIT NONE

		INTEGER, INTENT(IN) :: level
		REAL, ALLOCATABLE, INTENT(OUT) :: phi_es(:), p_es(:)

		INTEGER :: errorFlag, i
		REAL, ALLOCATABLE :: phi_1(:), phi_2(:), phi_3(:)
		REAL :: e21, e32, rp
		CHARACTER(LEN=20) :: fileName

		ALLOCATE(phi_1(nx), phi_es(nx), p_es(nx), STAT=errorFlag)
		IF (errorFlag /= 0) THEN
			WRITE(*,*) "Error: Could not allocate phi_1,es, p_es!"
			STOP
		END IF
			
		!! Read approximate solution from file
		! Level 1
		WRITE(fileName, "(A,I0.2,A)") "appSol-",  level, ".dat"
		phi_1(:) = ReadSol(1, fileName, nx)
		
		! Level 2
		CALL RefineLevel("next")
		WRITE(fileName, "(A,I0.2,A)") "appSol-",  level+1, ".dat"
		ALLOCATE(phi_2(nx), STAT=errorFlag)
		IF (errorFlag /= 0) THEN
			WRITE(*,*) "Error: Could not allocate phi_2!"
			STOP
		END IF
		phi_2(:) = ReadSol(2, fileName, nx)

		! Level 3
		CALL RefineLevel("next")
		WRITE(fileName, "(A,I0.2,A)") "appSol-",  level+2, ".dat"
		ALLOCATE(phi_3(nx), STAT=errorFlag)
		IF (errorFlag /= 0) THEN
			WRITE(*,*) "Error: Could not allocate phi_3!"
			STOP
		END IF
		phi_3(:) = ReadSol(3, fileName, nx)

		! Step down to the original level
		CALL RefineLevel("prev")
		CALL RefineLevel("prev")
		
		IF (refine == "c" .OR. refine == "x") THEN
			
			DO i = 1,nx
				e21 = phi_2((i-1)*2+1) - phi_1(i)
				e32 = phi_3((i-1)*4+1) - phi_2((i-1)*2+1)
				IF (e21 == 0 .OR. (e21 <= 0 .AND. e32 >= 0) &
					.OR. (e21 > 0 .AND. e32 <= 0)) THEN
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

		ELSE IF (refine == "t") THEN
			
			DO i = 1,nx
				e21 = phi_2(i) - phi_1(i)
				e32 = phi_3(i) - phi_2(i)
				IF (e21 == 0 .OR. (e21 <= 0 .AND. e32 >= 0) &
					.OR. (e21 > 0 .AND. e32 <= 0)) THEN
					p_es(i) = 0.5 ! no reason of why this number
				ELSE
					p_es(i) = LOG10(e32/e21)/LOG10(r_t)
				END IF
				IF (p_es(i) < 0.5) THEN
					p_es(i) = 0.5
				ELSE IF (p_es(i) > 2.5) THEN
					p_es(i) = 2.5
				END IF
				rp = r_t**p_es(i)
				phi_es(i) = phi_3(i) + e32*rp/(1. - rp)
			END DO

		END IF

	END SUBROUTINE Extrapolation

	SUBROUTINE Coef_2(level, p, phi_es, coef)

		IMPLICIT NONE

		INTEGER, INTENT(IN) :: level, p
		REAL, ALLOCATABLE, INTENT(OUT) :: phi_es(:), coef(:,:)

		INTEGER :: errorFlag, i
		REAL, ALLOCATABLE :: phi_1(:), phi_2(:), phi_3(:)
		REAL :: e21, e32, h, rp, rp1, k1, k2, k3, k4
		CHARACTER(LEN=20) :: fileName

		ALLOCATE(phi_1(nx), phi_es(nx), coef(2,nx), STAT=errorFlag)
		IF (errorFlag /= 0) THEN
			WRITE(*,*) "Error: Could not allocate phi_1,es, coef!"
			STOP
		END IF
			
		!! Read approximate solution from file
		! Level 1
		WRITE(fileName, "(A,I0.2,A)") "appSol-",  level, ".dat"
		phi_1(:) = ReadSol(1, fileName, nx)
		
		! Level 2
		CALL RefineLevel("next")
		WRITE(fileName, "(A,I0.2,A)") "appSol-",  level+1, ".dat"
		ALLOCATE(phi_2(nx), STAT=errorFlag)
		IF (errorFlag /= 0) THEN
			WRITE(*,*) "Error: Could not allocate phi_2!"
			STOP
		END IF
		phi_2(:) = ReadSol(2, fileName, nx)

		! Level 3
		CALL RefineLevel("next")
		WRITE(fileName, "(A,I0.2,A)") "appSol-",  level+2, ".dat"
		ALLOCATE(phi_3(nx), STAT=errorFlag)
		IF (errorFlag /= 0) THEN
			WRITE(*,*) "Error: Could not allocate phi_3!"
			STOP
		END IF
		phi_3(:) = ReadSol(3, fileName, nx)

		! Step down to the original level
		CALL RefineLevel("prev")
		CALL RefineLevel("prev")
		
		IF (refine == "c" .OR. refine == "x") THEN
			
			DO i = 1,nx
				e21 = phi_2((i-1)*2+1) - phi_1(i)
				e32 = phi_3((i-1)*4+1) - phi_2((i-1)*2+1)
			END DO

		ELSE IF (refine == "t") THEN
			
			! Temporary variables for calculating coef
			h = dt
			rp = r_t**p; rp1 = rp*r_t
			k1 = 1./( rp*(1. - rp)*(1. - r_t) )
			k2 = 1./( rp*(1. - rp1)*(1. - r_t) )
			k3 = rp/( (1. - rp)*(1. - r_t) )
			k4 = rp1*r_t/( (1. - rp1)*(1. - r_t) )
			
			DO i = 1,nx
				e21 = phi_2(i) - phi_1(i)
				e32 = phi_3(i) - phi_2(i)
				coef(1,i) = k1*(rp1*e21 - e32)
				coef(2,i) = k2*(e32 - rp*e21)
				phi_es(i) = phi_3(i) - k3*(rp1*e21 - e32) - k4*(e32 - rp*e21)
			END DO

		END IF

	END SUBROUTINE Coef_2

	SUBROUTINE Coef_5(level, coef)

		IMPLICIT NONE

		INTEGER, INTENT(IN) :: level
		REAL, INTENT(INOUT) :: coef(:,:)

		INTEGER :: errorFlag, i, j, ratio
		REAL, ALLOCATABLE :: arr(:), phi(:,:)
		REAL :: r_x, matR(6,6), invR(6,6)
		CHARACTER(LEN=20) :: fileName

		IF (refine /= "c") THEN
			WRITE(*,*) "Error: Coef_5 can admit only refine == 'c'!"
			STOP
		END IF
		
		ALLOCATE(phi(6,nx), STAT=errorFlag)
		IF (errorFlag /= 0) THEN
			WRITE(*,*) "Error: Could not allocate phi_es!"
			STOP
		END IF
			
		! Read approximate solution from file
		DO i = 1, 6
			
			ALLOCATE(arr(nx), STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not allocate arr!"
				STOP
			END IF

			WRITE(fileName, "(A,I0.2,A)") "appSol-",  level+i-1, ".dat"
			arr(:) = ReadSol(1, fileName, nx)

			ratio = 2**(i-1)
			DO j = 1, SIZE(phi,2)
				phi(i,j) = arr((j-1)*ratio+1)
			END DO
		
			DEALLOCATE(arr, STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not deallocate arr!"
				STOP
			END IF
	
			CALL RefineLevel("next")

		END DO

		! Step down to the original level
		DO i = 1, 6
			CALL RefineLevel("prev")
		END DO

		! Construct matrix of refinement ratios
		r_x = 1./2.
		matR(1,:) = 1.
		matR(2,1) = 1.;      matR(2,2) = r_x;     matR(2,3) = r_t
		matR(2,4) = r_x*r_t; matR(2,5) = r_x*r_x; matR(2,6) = r_t*r_t
		DO i = 3, 6
			matR(i,:) = matR(i-1,:)*matR(2,:)
		END DO

		! Invert matrix
		invR(:,:) = inv(matR)

		! Compute solutions
		coef(:,:) = MATMUL(invR, phi)

	END SUBROUTINE Coef_5

END MODULE Calculate_Exact
