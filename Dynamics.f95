MODULE Dynamics

	USE Input_Output

CONTAINS

	FUNCTION BWUpdate(phi, time)

		IMPLICIT NONE

		REAL, ALLOCATABLE :: BWUpdate(:)
		REAL, INTENT(IN) :: phi(:), time

		INTEGER :: n, i, errorFlag
		REAL :: c1, c2, temp, source

		n = SIZE(phi,1)
		ALLOCATE(BWUpdate(n), STAT=errorFlag)
		IF (errorFlag /= 0) THEN
			WRITE(*,*) "Error: Could not allocate BWUpdate!"
			STOP
		END IF

		! Constants
		c1 = (w - a_adv*k)*dt
		c2 = (w*w - a_adv*a_adv*k*k)*dt*dt/2.
		
		BWUpdate(:) = 0; source = 0
		
		! Left boundary faces with periodic bc
		temp = - sigma/2.*(3.*phi(1) - 4.*phi(n) + phi(n-1)) &
			+ sigma*sigma/2.*(phi(1) - 2.*phi(n) + phi(n-1))
		source = c1*sin(- w*time) - c2*cos(- w*time)
		BWUpdate(1) = BWUpdate(1) + temp + source
		
		temp = - sigma/2.*(3.*phi(2) - 4.*phi(1) + phi(n)) &
			+ sigma*sigma/2.*(phi(2) - 2.*phi(1) + phi(n))
		source = c1*sin(k*dx - w*time) - c2*cos(k*dx - w*time)
		BWUpdate(2) = BWUpdate(2) + temp + source
		
		! Interior faces
		DO i = 3,n
			temp = - sigma/2.*(3.*phi(i) - 4.*phi(i-1) + phi(i-2)) &
				+ sigma*sigma/2.*(phi(i) - 2.*phi(i-1) + phi(i-2))
			source = c1*sin(k*dx*REAL(i-1) - w*time) - c2*cos(k*dx*REAL(i-1) - w*time)
			BWUpdate(i) = BWUpdate(i) + temp + source
		END DO

	END FUNCTION BWUpdate

	SUBROUTINE BeamWarming(phi)

		IMPLICIT NONE

		REAL, INTENT(INOUT) :: phi(:)

		INTEGER :: n, nTStep, i, errorFlag
		REAL, ALLOCATABLE :: solArr(:,:)
		REAL :: time, temp
		CHARACTER(3) :: label(6)

		n = SIZE(phi,1)
		ALLOCATE(solArr(6,n), STAT=errorFlag)
		IF (errorFlag /= 0) THEN
			WRITE(*,*) "Error: Could not allocate solArr!"
			STOP
		END IF

		time = 0; nTStep = 0
		DO WHILE(time < t_f - dt)

			phi(:) = phi(:) + BWUpdate(phi, time)
			time = time + dt
			nTStep = nTStep + 1

			IF (time >= 0.2*t_f .AND. time < 0.2*t_f+dt) THEN
				WRITE(*,*) "Time step", nTStep, "time", time, "phi(4)", phi(4)
				DO i = 1,n
					solArr(1,i) = REAL(i-1)*dx
					solArr(2,i) = phi(i)
				END DO
			ELSE IF (time >= 0.4*t_f .AND. time < 0.4*t_f+dt) THEN
				WRITE(*,*) "Time step", nTStep, "time", time, "phi(4)", phi(4)
				DO i = 1,n
					solArr(3,i) = phi(i)
				END DO
			ELSE IF (time >= 0.6*t_f .AND. time < 0.6*t_f+dt) THEN
				WRITE(*,*) "Time step", nTStep, "time", time, "phi(4)", phi(4)
				DO i = 1,n
					solArr(4,i) = phi(i)
				END DO
			ELSE IF (time >= 0.8*t_f .AND. time < 0.8*t_f+dt) THEN
				WRITE(*,*) "Time step", nTStep, "time", time, "phi(4)", phi(4)
				DO i = 1,n
					solArr(5,i) = phi(i)
				END DO
			END IF

		END DO

		! Tiny time difference from t_f
		temp = dt
		dt = t_f - time
		sigma = a_adv*dt/dx

		! Stop at t_f in exact
		phi(:) = phi(:) + BWUpdate(phi, time)
		time = time + dt
		nTStep = nTStep + 1

		! Change back to original settings
		dt = temp
		sigma = a_adv*dt/dx

		WRITE(*,*) "Time step", nTStep, "time", time, "phi(4)", phi(4)
		DO i = 1,n
			solArr(6,i) = phi(i)
		END DO
		
		label(1) = "x_i"; label(2) = "T1"; label(3) = "T2"; label(4) = "T3"
		label(5) = "T4"; label(6) = "T5"
		CALL PlotFigure(1, "phi_T.dat", "x", "phi", label, solArr)
		WRITE(*,"(A,1X,I6,1X,A,1X,F18.16)") &
			"After number of time steps", nTStep, "the time is", time

	END SUBROUTINE BeamWarming

	FUNCTION RK2rhs(arr)

		IMPLICIT NONE

		REAL, ALLOCATABLE :: RK2rhs(:)
		REAL, INTENT(IN) :: arr(:)

		INTEGER :: n, i, errorFlag

		n = SIZE(arr,1)
		ALLOCATE(RK2rhs(n), STAT=errorFlag)
		IF (errorFlag /= 0) THEN
			WRITE(*,*) "Error: Could not allocate RK2rhs!"
			STOP
		END IF

		RK2rhs(1) = - a_adv*(3.*arr(1) - 4.*arr(n) + arr(n-1))/(2.*dx)
		RK2rhs(2) = - a_adv*(3.*arr(2) - 4.*arr(1) + arr(n))/(2.*dx)

		DO i = 3,n
			RK2rhs(i) = - a_adv*(3.*arr(i) - 4.*arr(i-1) + arr(i-2))/(2.*dx)
		END DO

	END FUNCTION RK2rhs

	SUBROUTINE RK2_U2(phi)

		IMPLICIT NONE

		REAL, INTENT(INOUT) :: phi(:)

		INTEGER :: n, nTStep, i, errorFlag
		REAL, ALLOCATABLE :: old(:), solArr(:,:)
		REAL :: time, temp
		CHARACTER(3) :: label(6)

		n = SIZE(phi,1)
		ALLOCATE(old(n), solArr(6,n), STAT=errorFlag)
		IF (errorFlag /= 0) THEN
			WRITE(*,*) "Error: Could not allocate old, solArr!"
			STOP
		END IF
		
		time = 0; nTStep = 0
		DO WHILE(time < t_f - dt)

			old(:) = phi(:)
			phi(:) = old(:) + 0.5*dt*RK2rhs(phi)
			phi(:) = old(:) + dt*RK2rhs(phi)
			time = time + dt
			nTStep = nTStep + 1

			IF (time >= 0.2*t_f .AND. time < 0.2*t_f+dt) THEN
				WRITE(*,*) "Time step", nTStep, "time", time, "phi(4)", phi(4)
				DO i = 1,n
					solArr(1,i) = REAL(i-1)*dx
					solArr(2,i) = phi(i)
				END DO
			ELSE IF (time >= 0.4*t_f .AND. time < 0.4*t_f+dt) THEN
				WRITE(*,*) "Time step", nTStep, "time", time, "phi(4)", phi(4)
				DO i = 1,n
					solArr(3,i) = phi(i)
				END DO
			ELSE IF (time >= 0.6*t_f .AND. time < 0.6*t_f+dt) THEN
				WRITE(*,*) "Time step", nTStep, "time", time, "phi(4)", phi(4)
				DO i = 1,n
					solArr(4,i) = phi(i)
				END DO
			ELSE IF (time >= 0.8*t_f .AND. time < 0.8*t_f+dt) THEN
				WRITE(*,*) "Time step", nTStep, "time", time, "phi(4)", phi(4)
				DO i = 1,n
					solArr(5,i) = phi(i)
				END DO
			END IF

		END DO

		! Tiny time difference from t_f
		temp = dt
		dt = t_f - time
		IF (dt /= 0) THEN
			print*, "dt_last=", dt, "dt_old=", temp
		end if
		sigma = a_adv*dt/dx

		! Stop at t_f in exact
		phi(:) = phi(:) + BWUpdate(phi, time)
		time = time + dt
		nTStep = nTStep + 1

		! Change back to original settings
		dt = temp
		sigma = a_adv*dt/dx

		WRITE(*,*) "Time step", nTStep, "time", time, "phi(4)", phi(4)
		DO i = 1,n
			solArr(6,i) = phi(i)
		END DO
		
		label(1) = "x_i"; label(2) = "T1"; label(3) = "T2"; label(4) = "T3"
		label(5) = "T4"; label(6) = "T5"
		CALL PlotFigure(1, "phi_T.dat", "x", "phi", label, solArr)
		WRITE(*,"(A,1X,I6,1X,A,1X,F18.16)") &
			"After number of time steps", nTStep, "the time is", time

	END SUBROUTINE RK2_U2

END MODULE Dynamics
