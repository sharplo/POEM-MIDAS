MODULE Richardson_Extrapolation
	
	USE Input_Output
	USE Measurements
	USE Dynamics

CONTAINS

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
					p_es(i) = -LOG(e32/e21)
				END IF
				IF (p_es(i) < 0.5) THEN
					p_es(i) = 0.5
				ELSE IF (p_es(i) > 2.) THEN
					p_es(i) = 2.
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
					p_es(i) = 2.
				ELSE
					p_es(i) = -LOG(e32/e21)/LOG(r_t)
				END IF
				IF (p_es(i) < 0.5) THEN
					p_es(i) = 0.5
				ELSE IF (p_es(i) > 2.5) THEN
					p_es(i) = 2.5
				END IF
				phi_es(i) = phi_1(i) - e21/((1./r_t)**p_es(i) - 1.)
			END DO

		END IF

	END SUBROUTINE Extrapolation

	SUBROUTINE RichardsonGRS(scheme)

		IMPLICIT NONE
	
		CHARACTER(LEN=1), INTENT(IN) :: scheme
	
		REAL :: x_adv, time, discErr(4)
		REAL, ALLOCATABLE :: phi_1(:), phi_2(:), phi_3(:), phi_es(:), p_es(:), &
			exSol(:), errArr(:,:), locArr(:,:), solArr(:,:), pArr(:,:)
		INTEGER :: errorFlag, i, j
		CHARACTER(LEN=6) :: label1(3), label2(4), label3(2)

		sigma = sigma_i
		nx = nx_i
		dx = length/nx
		dt = sigma*dx/a_adv

		WRITE(*,"(A,1X,I5,1X,A,1X,F6.4,1X,A,1X,F18.16)") &
			"Initially, nx=", nx, "dt=", dt, "sigma=", sigma
		WRITE(*,"(A)")
		IF (sigma > 2.) THEN
			WRITE(*,*) "CFL number greater than 2 will lead to instability!"
			STOP
		END IF

		ALLOCATE(phi_1(nx), phi_es(nx), p_es(nx), errArr(4,pt), locArr(2,pt), STAT=errorFlag)
		IF (errorFlag /= 0) THEN
			WRITE(*,*) "Error: Could not allocate phi_1, errArr, locArr!"
			STOP
		END IF

		! Prepare phi at level 1 and 2	
		! Level 1
		DO j = 1,nx
			phi_1(j) = 1./4. + 1./4.*exp(-30.*(dx*REAL(j-1) - 1./2.)**2)
		END DO
		CALL BeamWarming(phi_1, time)
	
		! Level 2
		CALL RefineLevel(scheme, "next")	
		ALLOCATE(phi_2(nx), STAT=errorFlag)
		IF (errorFlag /= 0) THEN
			WRITE(*,*) "Error: Could not allocate phi_2!"
			STOP
		END IF
		DO j = 1,nx
			phi_2(j) = 1./4. + 1./4.*exp(-30.*(dx*REAL(j-1) - 1./2.)**2)
		END DO
		CALL BeamWarming(phi_2, time)
		CALL RefineLevel(scheme, "prev")

		! Main loop
		DO i = 1, pt
			WRITE(*,"(A,1X,I2,1X,A,1X,I5,1X,A,1X,F6.4,1X,A,1X,F18.16)") &
				"Refinement level", i, "nx=", nx, "dt=", dt, "sigma=", sigma

			ALLOCATE(exSol(nx), solArr(3,nx), pArr(2,nx), STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not allocate exSol, solArr, pArr!"
				STOP
			END IF

			! Level 3
			CALL RefineLevel(scheme, "next")
			CALL RefineLevel(scheme, "next")
			ALLOCATE(phi_3(nx), STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not allocate phi_3!"
				STOP
			END IF
			DO j = 1,nx
				phi_3(j) = 1./4. + 1./4.*exp(-30.*(dx*REAL(j-1) - 1./2.)**2)
			END DO
			CALL BeamWarming(phi_3, time)
			CALL RefineLevel(scheme, "prev")
			CALL RefineLevel(scheme, "prev")

			! Standard Richardson extrapolation to estimate phi by local order of accuracy p
			CALL Extrapolation(scheme, phi_1, phi_2, phi_3, phi_es, p_es)
			
			! Exact solution of advection equation at t_f accounting for periodic bc
			DO j = 1,nx
				x_adv = MODULO(dx*REAL(j-1) - a_adv*t_f, length)
				exSol(j) = 1./4. + 1./4.*exp(-30.*(x_adv - 1./2.)**2)
			END DO
			
			! Calculate the difference between approximate and exact solution
			discErr(:) = ErrorNorms(nx, phi_es, exSol, .TRUE.)
			
			! Visualize approximate and exact solution
			IF (i == pt_vis) THEN
				DO j = 1,nx
					solArr(1,j) = REAL(j-1)*dx
					solArr(2,j) = exSol(j)
					solArr(3,j) = phi_es(j)
				END DO
				DO j = 1,nx
					pArr(1,j) = REAL(j-1)*dx
					pArr(2,j) = p_es(j)
				END DO
				label1(1) = "x_i"; label1(2) = "exSol"; label1(3) = "appSol"
				label3(1) = "x_i"; label3(2) = "p_es"
				CALL PlotFigure(1, "phi.dat", "x", "phi_es", label1, 3, nx, solArr)	
				CALL PlotFigure(2, "p_es.dat", "x", "p_es", label3, 2, nx, pArr)
			END IF

			! Store the error norms for plotting later
			errArr(1,i) = LOG10(dt)
			errArr(2,i) = LOG10(discErr(1))
			errArr(3,i) = LOG10(discErr(2))
			errArr(4,i) = LOG10(discErr(3))
			locArr(1,i) = errArr(1,i)
			locArr(2,i) = (discErr(4)-1.)*dx
			
			DEALLOCATE(exSol, phi_1, phi_es, p_es, solArr, pArr, STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not deallocate exSol, phi, p_es, solArr, pArr!"
				STOP
			END IF

			! Refine grids for loop i+1
			CALL RefineLevel(scheme, "next")

			! phi_2 -> phi_1, phi_3 -> phi_2
			ALLOCATE(phi_es(nx), STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not allocate phi_es!"
				STOP
			END IF
			
			CALL RefineLevel(scheme, "next")
			ALLOCATE(p_es(nx), STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not allocate p_es!"
				STOP
			END IF
			CALL RefineLevel(scheme, "prev")

			! Temporarily dummy arrays
			phi_es(:) = phi_2(:)
			p_es(:) = phi_3(:)

			DEALLOCATE(phi_2, phi_3, STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not deallocate phi_2,3!"
				STOP
			END IF

			ALLOCATE(phi_1(nx), STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not allocate phi_1!"
				STOP
			END IF
			
			CALL RefineLevel(scheme, "next")
			ALLOCATE(phi_2(nx), STAT=errorFlag)
			IF (errorFlag /= 0) THEN
				WRITE(*,*) "Error: Could not allocate phi_2!"
				STOP
			END IF
			CALL RefineLevel(scheme, "prev")

			phi_1(:) = phi_es(:)
			phi_2(:) = p_es(:)
			
			WRITE(*,"(A)")

		END DO
	
		label2(1) = "dt"; label2(2) = "L1"; label2(3) = "L2"; label2(4) = "Inf"
		label3(1) = "dt"; label3(2) = "Inf"
		CALL PlotFigure(3, "XErr.dat", "log10(dt)", "log10(error)", label2, 4, pt, errArr)
		CALL PlotFigure(4, "XLoc.dat", "log10(dt)", "x", label3, 2, pt, locArr)

	END SUBROUTINE RichardsonGRS

END MODULE Richardson_Extrapolation
