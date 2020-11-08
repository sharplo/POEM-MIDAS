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

		SELECT CASE (init)
		CASE ("cos")
			DO i = 1,n
				exSol(i) = 2. + cos(k_wave*dx*REAL(i-1) - w_wave*time)
			END DO
		CASE("gauss")
			DO i = 1,n
				x_adv = MODULO(dx*REAL(i-1) - a_adv*time, x_f)
				exSol(i) = 1./4. + 1./4.*exp(-30.*(x_adv - 1./2.)**2)
			END DO
		CASE DEFAULT
			WRITE(*,*) "Error: init can only be 'cos' or 'gauss'!"
			STOP
		END SELECT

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
		WRITE(fileName, "(A,I0.2,A)") "appSol-",  level, "-1.dat"
		phi_1(:) = ReadSol(1, fileName, nx)
		
		! Level 2
		CALL RefineLevel("next")
		WRITE(fileName, "(A,I0.2,A)") "appSol-",  level+1, "-1.dat"
		ALLOCATE(phi_2(nx), STAT=errorFlag)
		IF (errorFlag /= 0) THEN
			WRITE(*,*) "Error: Could not allocate phi_2!"
			STOP
		END IF
		phi_2(:) = ReadSol(2, fileName, nx)

		! Level 3
		CALL RefineLevel("next")
		WRITE(fileName, "(A,I0.2,A)") "appSol-",  level+2, "-1.dat"
		ALLOCATE(phi_3(nx), STAT=errorFlag)
		IF (errorFlag /= 0) THEN
			WRITE(*,*) "Error: Could not allocate phi_3!"
			STOP
		END IF
		phi_3(:) = ReadSol(3, fileName, nx)

		! Step down to the original level
		CALL RefineLevel("prev")
		CALL RefineLevel("prev")
	
		SELECT CASE (refine)
		CASE ("t")			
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
		CASE ("c", "x", "m")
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
				phi_es(i) = phi_3((i-1)*4+1) - e21/(1./2.**p_es(i) - 1.)
			END DO
		CASE DEFAULT
			WRITE(*,*) "Not written yet!"
			STOP
		END SELECT

	END SUBROUTINE Extrapolation

	SUBROUTINE Coef_1D(level, p, nc, coef)

		IMPLICIT NONE

		INTEGER, INTENT(IN) :: level, p, nc
		REAL, INTENT(INOUT) :: coef(nc+1,nx)

		REAL, ALLOCATABLE :: arr(:), phi(:,:), matR(:,:), invR(:,:)
		INTEGER :: errorFlag, i, j, ratio
		CHARACTER(LEN=20) :: fileName

		ALLOCATE(phi(nc+1,nx), matR(nc+1,nc+1), invR(nc+1,nc+1), STAT=errorFlag)
		IF (errorFlag /= 0) THEN
			WRITE(*,*) "Error: Could not allocate phi_es, matR, invR!"
			STOP
		END IF
			
		! Read approximate solution from file
		DO i = 1, nc+1
			
			ALLOCATE(arr(nx), STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not allocate arr!"
				STOP
			END IF

			WRITE(fileName, "(A,I0.2,A)") "appSol-",  level+i-1, "-1.dat"
			arr(:) = ReadSol(1, fileName, nx)

			! Choose spatial grid points co-existing on all levels
			SELECT CASE(refine)
			CASE ("t")
				ratio = 1.
			CASE ("c", "x")
				ratio = 2**(i-1)
			CASE DEFAULT
				WRITE(*,*) "Not written yet!"
				STOP
			END SELECT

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
		DO i = 1, nc+1
			CALL RefineLevel("prev")
		END DO

		! Construct matrix of refinement ratios
		matR(1,:) = 1.
		matR(2,1) = 1.
		
		SELECT CASE(refine)
		CASE ("t")
			DO j = 2, nc+1
				matR(2,j) = r_t**(p+j-2)
			END DO
		CASE ("c", "x")
			DO j = 2, nc+1
				matR(2,j) = r_x**(p+j-2)
			END DO
		CASE DEFAULT
			WRITE(*,*) "Not written yet!"
			STOP
		END SELECT

		DO i = 3, nc+1
			matR(i,:) = matR(i-1,:)*matR(2,:)
		END DO

		! Invert matrix
		invR(:,:) = inv(matR)

		! Compute solutions
		coef(:,:) = MATMUL(invR, phi)

	END SUBROUTINE Coef_1D

	SUBROUTINE Coef_5(level, coef)

		IMPLICIT NONE

		INTEGER, INTENT(IN) :: level
		REAL, INTENT(INOUT) :: coef(6,nx)

		INTEGER :: errorFlag, i, j, ratio
		REAL, ALLOCATABLE :: arr(:), phi(:,:)
		REAL :: matR(6,6), invR(6,6)
		CHARACTER(LEN=20) :: fileName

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

			WRITE(fileName, "(A,I0.2,A)") "appSol-",  level+i-1, "-1.dat"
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

	SUBROUTINE Coef_m(level, coef)

		IMPLICIT NONE

		INTEGER, INTENT(IN) :: level
		REAL, INTENT(INOUT) :: coef(4,nx)

		INTEGER :: errorFlag, i, j, ratio
		REAL, ALLOCATABLE :: arr(:), phi(:,:)
		REAL :: matR(4,4), invR(4,4)
		CHARACTER(LEN=20) :: fileName

		ALLOCATE(phi(4,nx), STAT=errorFlag)
		IF (errorFlag /= 0) THEN
			WRITE(*,*) "Error: Could not allocate phi_es!"
			STOP
		END IF
			
		! Read approximate solution from file
		DO i = 1, 4
			
			ALLOCATE(arr(nx), STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not allocate arr!"
				STOP
			END IF

			WRITE(fileName, "(A,I0.2,A)") "appSol-",  level+i-1, "-1.dat"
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
		DO i = 1, 4
			CALL RefineLevel("prev")
		END DO

		! Construct matrix of refinement ratios
		matR(1,:) = 1.
		matR(2,1) = 1.;                matR(2,2) = (r_x**2)*(r_t**2)
    matR(2,3) = (r_x**3)*(r_t**2); matR(2,4) = (r_x**4)*(r_t**2)
		DO i = 3, 4
			matR(i,:) = matR(i-1,:)*matR(2,:)
		END DO

		! Invert matrix
		invR(:,:) = inv(matR)

		! Compute solutions
		coef(:,:) = MATMUL(invR, phi)

	END SUBROUTINE Coef_m

END MODULE Calculate_Exact
