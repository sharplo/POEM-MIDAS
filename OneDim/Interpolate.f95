MODULE Interpolate_Difference

	USE Input_Output
	USE Refinement_Tools
	USE Measurements
	USE Matrix_Inverse
	USE Calculate_Exact

CONTAINS

	SUBROUTINE InterpolateCoef(level, p, norm, disc)

		IMPLICIT NONE

		INTEGER, INTENT(IN) :: level, p
		REAL, INTENT(OUT) :: norm(2,3), disc(4)

		INTEGER :: errorFlag, i, j, k, l, m, nx1, nx2, nx3, n1, n2, nIU, s1, s2
		REAL, ALLOCATABLE :: phi_1(:), phi_2(:), phi_3(:), e21(:), e32(:), &
			eArr(:,:), coef(:,:), exSol_21(:), exSol_32(:), exSol(:), phi_es(:)
		REAL :: dx1, dx2, rp, rp1, matR(2,2), invR(2,2)

		! =========================================================================== !
		! Read approximate solution from file
		! =========================================================================== !

		nx1 = grid(level)%nx(1); dx1 = grid(level)%dx(1)
		nx2 = grid(level)%nx(2); dx2 = grid(level)%dx(2)
		nx3 = grid(level)%nx(3)

		! Level 1
		WRITE(fileName, "(A,I0.2,A)") "appSol-",  level, "-1.dat"
		ALLOCATE(phi_1(nx1), STAT=errorFlag)
		IF (errorFlag /= 0) THEN
			WRITE(*,*) "Error: Could not allocate phi_1!"
			STOP
		END IF	
		phi_1(:) = ReadSol(1, fileName, nx1)
		
		! Level 2
		WRITE(fileName, "(A,I0.2,A)") "appSol-",  level, "-2.dat"
		ALLOCATE(phi_2(nx2), STAT=errorFlag)
		IF (errorFlag /= 0) THEN
			WRITE(*,*) "Error: Could not allocate phi_2!"
			STOP
		END IF	
		phi_2(:) = ReadSol(2, fileName, nx2)

		! Level 3
		WRITE(fileName, "(A,I0.2,A)") "appSol-",  level, "-3.dat"
		ALLOCATE(phi_3(nx3), STAT=errorFlag)
		IF (errorFlag /= 0) THEN
			WRITE(*,*) "Error: Could not allocate phi_3!"
			STOP
		END IF	
		phi_3(:) = ReadSol(3, fileName, nx3)

		SELECT CASE (refine)
		CASE ("c", "x")
		CASE DEFAULT
			WRITE(*,*) "Error: Not applied to Interpolate!"
			STOP
		END SELECT
			
		! =========================================================================== !
		! Crucial constants
		! =========================================================================== !

		! Number of shared points
		n1 = GreatestCommonDivisor(nx1, nx2)
		n2 = GreatestCommonDivisor(nx2, nx3)
		nIU = GreatestCommonDivisor(n1, n2) ! gcd(nx1,nx2,nx3)

		! Step sizes
		s1 = nx1/n1; s2 = nx2/n1

		! =========================================================================== !
		! Interpolation
		! =========================================================================== !

		ALLOCATE(e21(n1+1), e32(n2+1), eArr(2,(s1+s2-1)*nIU), coef(2,(s1+s2-1)*nIU), &
			STAT=errorFlag)
		IF (errorFlag /= 0) THEN
			WRITE(*,*) "Error: Could not allocate e21, e32, eArr, coef!"
			STOP
		END IF

		! Calculate differences between solutions
		DO i = 1, n1
			e21(i) = phi_2((i-1)*s2+1) - phi_1((i-1)*s1+1)
		END DO
		e21(n1+1) = e21(1)

		DO i = 1, n2
			e32(i) = phi_3((i-1)*s2+1) - phi_2((i-1)*s1+1)
		END DO
		e32(n2+1) = e32(1)

		! Fill in eArr
		DO i = 1, nIU
			j = (i-1) * (s1+s2-1) + 1
			k = (i-1) * s1 + 1
			l = (i-1) * s2 + 1
			CALL IrreducibleUnit(eArr(:,j:j+s1+s2-2), e21(k:k+s1), e32(l:l+s2), s1, s2)
		END DO

		! =========================================================================== !
		! Solve for coefficeint terms
		! =========================================================================== !

		! Construct matrix of refinement ratios
		rp = r_x**p; rp1 = rp*r_x
		matR(1,1) = rp - 1.     ; matR(1,2) = rp1 - 1.
		matR(2,1) = rp*(rp - 1.); matR(2,2) = rp1*(rp1 - 1.)

		! Invert matrix
		invR(:,:) = inv(matR)

		! Compute solutions
		coef(:,:) = MATMUL(invR, eArr)

		! =========================================================================== !
		! Calculate L2-norm of coefficients
		! =========================================================================== !

		! Sum up coef squared
		norm(:,:) = 0
		DO i = 1, SIZE(coef,2), s1+s2-1
			norm(1,1) = norm(1,1) + coef(1,i)*coef(1,i) ! C_p shared
			norm(2,1) = norm(2,1) + coef(2,i)*coef(2,i) ! C_p+1 shared
			DO j = i+1, i+s1+s2-2
				norm(1,2) = norm(1,2) + coef(1,j)*coef(1,j) ! C_p interpolated
				norm(2,2) = norm(2,2) + coef(2,j)*coef(2,j) ! C_p+1 interpolated
			END DO
		END DO
		norm(:,3) = norm(:,1) + norm(:,2) ! all points

		! Calculate log10 of L2-norm
		norm(:,1) = 0.5*LOG10( norm(:,1) / nIU )
		norm(:,2) = 0.5*LOG10( norm(:,2) / (SIZE(coef,2) - nIU) )
		norm(:,3) = 0.5*LOG10( norm(:,3) / SIZE(coef,2) )

		! =========================================================================== !
		! Calculate discretization error of estimated exact solution
		! =========================================================================== !

		ALLOCATE(exSol_21(n1), exSol_32(n2), exSol((s1+s2-1)*nIU), phi_es((s1+s2-1)*nIU), &
			STAT=errorFlag)
		IF (errorFlag /= 0) THEN
			WRITE(*,*) "Error: Could not allocate exSol, phi_es!"
			STOP
		END IF

		! Calculate exact solution at shared points
		dx = dx1*s1
		CALL ExactSolution(t_f, exSol_21) ! shared by level 1,2
		dx = dx2*s1
		CALL ExactSolution(t_f, exSol_32) ! shared by level 2,3
		dx = dx1 ! back to original

		! Fill in exSol
		DO i = 1, nIU
			j = (i-1) * (s1+s2-1) + 1
			k = (i-1) * s1 + 1
			l = (i-1) * s2 + 1
			DO m = 0, s1-1
				exSol(j+m*2) = exSol_21(k+m)
				exSol(j+m*2+1) = exSol_32(l+m+1)
			END DO
		END DO

		! Calculate estimated exact solution
		DO i = 1, nIU
			j = (i-1) * (s1+s2-1) + 1
			k = (i-1) * s1 * s2 + 1
			l = (i-1) * s2 * s2 + 1
			DO m = 0, s1-1
				phi_es(j+m*2) = phi_2(k+m*s2) &
					- coef(1,j+m*2)*rp - coef(2,j+m*2)*rp1
				phi_es(j+m*2+1) = phi_3(l+(m+1)*s2) &
					- coef(1,j+m*2+1)*rp*rp - coef(2,j+m*2+1)*rp1*rp1
			END DO
		END DO

		! Calculate the difference between estimated and real exact solutions
		disc(:) = ErrorNorms(SIZE(phi_es), phi_es, exSol, .FALSE.)

	END SUBROUTINE InterpolateCoef

	SUBROUTINE IrreducibleUnit(eArr, e21, e32, s1, s2)

		IMPLICIT NONE

		REAL, INTENT(INOUT) :: eArr(2,s1+s2-1)
		REAL, INTENT(IN) :: e21(s1+1), e32(s2+1)
		INTEGER, INTENT(IN) :: s1, s2

		REAL :: alpha, beta
		INTEGER :: i

		DO i = 1, s1

			alpha = REAL(i)/s2 ! for e21
			beta = REAL(i-1)/s1 ! for e32

			eArr(1,i*2-1) = e21(i)
			eArr(2,i*2-1) = (1. - beta)*e32(i) + beta*e32(i+1)

			eArr(1,i*2) = alpha*e21(i) + (1. - alpha)*e21(i+1)
			eArr(2,i*2) = e32(i+1)
			
		END DO

	END SUBROUTINE IrreducibleUnit

END MODULE Interpolate_Difference
