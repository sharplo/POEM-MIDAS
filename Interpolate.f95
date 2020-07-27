MODULE Interpolate_Difference

	USE Input_Output
	USE Refinement_Tools
	USE Measurements
	USE Matrix_Inverse

CONTAINS

	SUBROUTINE InterpolateCoef(level, p, norm, disc)

		IMPLICIT NONE

		INTEGER, INTENT(IN) :: level, p
		REAL, INTENT(OUT) :: norm(2,3), disc(4)

		INTEGER :: errorFlag, i, j, k, nx1, nx2, nx3, n1, n2, s1, s2, nAll
		REAL, ALLOCATABLE :: phi_2(:), phi_3(:), diff(:), eArr(:,:), coef(:,:), &
			exSol(:), phi_es(:)
		REAL :: phi_1(nx), alpha, rp, rp1, matR(2,2), invR(2,2), dx1, dx2, &
			x_rest, x_adv
		CHARACTER(LEN=20) :: fileName

		! ===========================================================================!
		! Read approximate solution from file
		! ===========================================================================!

		! Level 1
		WRITE(fileName, "(A,I0.2,A)") "appSol-",  level, "-1.dat"
		phi_1(:) = ReadSol(1, fileName, nx)
		nx1 = nx; dx1 = dx
		
		! Step up to the next level
		CALL RefineLevel("next")
		
		! Level 2
		WRITE(fileName, "(A,I0.2,A)") "appSol-",  level, "-2.dat"
		ALLOCATE(phi_2(nx), STAT=errorFlag)
		IF (errorFlag /= 0) THEN
			WRITE(*,*) "Error: Could not allocate phi_2!"
			STOP
		END IF	
		phi_2(:) = ReadSol(2, fileName, nx)
		nx2 = nx; dx2 = dx

		! Step up to the next level
		CALL RefineLevel("next")
		
		! Level 3
		WRITE(fileName, "(A,I0.2,A)") "appSol-",  level, "-3.dat"
		ALLOCATE(phi_3(nx), STAT=errorFlag)
		IF (errorFlag /= 0) THEN
			WRITE(*,*) "Error: Could not allocate phi_3!"
			STOP
		END IF	
		phi_3(:) = ReadSol(3, fileName, nx)
		nx3 = nx

		! Step down to the original level
		CALL RefineLevel("prev")
		CALL RefineLevel("prev")

		SELECT CASE (refine)
		CASE ("c", "x", "m", "z")
		CASE DEFAULT
			WRITE(*,*) "Error: Not applied to Interpolate!"
			STOP
		END SELECT
			
		! ===========================================================================!
		! Crucial constants
		! ===========================================================================!

		! Number of shared points
		n1 = GreatestCommonDivisor(nx1, nx2)
		n2 = GreatestCommonDivisor(nx2, nx3)

		! Step sizes
		s1 = nx1/n1; s2 = nx2/n1

		! ===========================================================================!
		! Interpolation
		! ===========================================================================!

		ALLOCATE(diff(n1), eArr(2,n2), coef(2,n2), STAT=errorFlag)
		IF (errorFlag /= 0) THEN
			WRITE(*,*) "Error: Could not allocate diff, eArr, coef!"
			STOP
		END IF

		!!! e21
		!! Calculate difference between solutions
		DO i = 1, n1
			diff(i) = phi_2((i-1)*s2+1) - phi_1((i-1)*s1+1)
		END DO

		!! Interpolate the difference
		DO i = 1, n2-s2, s2

			! At shared points copy the difference
			k = (i-1)*s1/s2+1
			eArr(1,i) = diff(k)

			! At non-shared points do interpolation
			DO j = 1, s1
				alpha = REAL(j)/s2
				eArr(1,i+j) = alpha*diff(k+j-1) + (1. - alpha)*diff(k+j)
			END DO

		END DO
			
		! Last group
		i = n2-s2+1
		k = (i-1)*s1/s2+1
		eArr(1,i) = diff(k)

		DO j = 1, s1-1
			alpha = REAL(j)/s2
			eArr(1,i+j) = alpha*diff(k+j-1) + (1. - alpha)*diff(k+j)
		END DO
		alpha = REAL(s1)/s2
		eArr(1,i+s1) = alpha*diff(k+s1-1) + (1. - alpha)*diff(1)

		!!! e32
		DO i = 1, n2
			eArr(2,i) = phi_3((i-1)*s2+1) - phi_2((i-1)*s1+1)
		END DO

		! ===========================================================================!
		! Solve for coefficeint terms
		! ===========================================================================!

		! Construct matrix of refinement ratios
		rp = r_x**p; rp1 = rp*r_x
		matR(1,1) = rp - 1.     ; matR(1,2) = rp1 - 1.
		matR(2,1) = rp*(rp - 1.); matR(2,2) = rp1*(rp1 - 1.)

		! Invert matrix
		invR(:,:) = inv(matR)

		! Compute solutions
		coef(:,:) = MATMUL(invR, eArr)

		! ===========================================================================!
		! Calculate L2-norm of coefficients
		! ===========================================================================!

		! Sum up coef squared
		norm(:,:) = 0
		DO i = 1, n2, s2
			norm(1,1) = norm(1,1) + coef(1,i)*coef(1,i) ! C_p shared
			norm(2,1) = norm(2,1) + coef(2,i)*coef(2,i) ! C_p+1 shared
			DO j = i+1, i+s2-1
				norm(1,2) = norm(1,2) + coef(1,j)*coef(1,j) ! C_p non-shared
				norm(2,2) = norm(2,2) + coef(2,j)*coef(2,j) ! C_p+1 non-shared
			END DO
		END DO
		norm(:,3) = norm(:,1) + norm(:,2) ! all points

		! Equation of L2-norm in log10
		norm(:,1) = 0.5*LOG10(norm(:,1) / (n2/s2) )
		norm(:,2) = 0.5*LOG10(norm(:,2) / (n2 - n2/s2) )
		norm(:,3) = 0.5*LOG10(norm(:,3) / n2 )

		! ===========================================================================!
		! Calculate discretization error of estimated exact solution
		! ===========================================================================!

		ALLOCATE(exSol(n2), phi_es(n2), STAT=errorFlag)
		IF (errorFlag /= 0) THEN
			WRITE(*,*) "Error: Could not allocate exSol, phi_es!"
			STOP
		END IF

		! Calculate exact solution
		SELECT CASE (init)
		CASE ("cos")

			DO i = 1, n2
				x_rest = dx2*s1*REAL(i-1)
				exSol(i) = 2. + cos(k_wave*x_rest - w_wave*t_f)
			END DO

! FOR all possible interpolated points
!			! Sum of shared and non-shared points
!			nAll = n1 + n2 - INT(n1/n2)
!			DO i = 1, nAll-s1-s2+1, s1+s2-1
!				DO j = 1, s1 ! assumed s2 = s1 + 1
!					x_rest = dx1*REAL(i-1)/(s1+s2-1)*s1*s1 + dx1*REAL(j-1)*s1
!					exSol(i+2*j-2) = 2. + cos(k*x_rest - w*t_f)
!					x_rest = x_rest + dx2*REAL(s2-j)
!					exSol(i+2*j-1) = 2. + cos(k*x_rest - w*t_f)
!				END DO
!			END DO

		CASE("gauss")
			DO i = 1, n2
				x_rest = dx2*s1*REAL(i-1)
				x_adv = MODULO(x_rest - a_adv*t_f, x_f)
				exSol(i) = 1./4. + 1./4.*exp(-30.*(x_adv - 1./2.)**2)
			END DO
		CASE DEFAULT
			WRITE(*,*) "Error: init can only be 'cos' or 'gauss'!"
			STOP
		END SELECT

		! Calculate estimated exact solution
		DO i = 1, n2
			phi_es(i) = phi_3((i-1)*s2+1) - coef(1,i)*rp*rp - coef(2,i)*rp1*rp1
		END DO
	
		! Calculate the difference between estimated and real exact solutions
		disc(:) = ErrorNorms(n2, phi_es, exSol, .FALSE.)

	END SUBROUTINE InterpolateCoef

END MODULE Interpolate_Difference
