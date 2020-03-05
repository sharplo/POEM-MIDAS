MODULE Dynamics

	USE Input_Output

CONTAINS

	FUNCTION Update(phi, time)

		IMPLICIT NONE

		REAL, ALLOCATABLE :: Update(:)
		REAL, INTENT(IN) :: phi(:), time

		INTEGER :: n, i
		REAL :: c1, c2, temp, source

		n = SIZE(phi,1)
		ALLOCATE(Update(n))

		! Constants
		c1 = (w - a_adv*k)*dt
		c2 = (w*w - a_adv*a_adv*k*k)*dt*dt/2.
		
		Update(:) = 0; source = 0
		
		! Left boundary faces with periodic bc
		temp = - sigma/2.*(3.*phi(1) - 4.*phi(n) + phi(n-1)) &
			+ sigma*sigma/2.*(phi(1) - 2.*phi(n) + phi(n-1))
		source = c1*sin(- w*time) - c2*cos(- w*time)
		Update(1) = Update(1) + temp + source
		
		temp = - sigma/2.*(3.*phi(2) - 4.*phi(1) + phi(n)) &
			+ sigma*sigma/2.*(phi(2) - 2.*phi(1) + phi(n))
		source = c1*sin(k*dx - w*time) - c2*cos(k*dx - w*time)
		Update(2) = Update(2) + temp + source
		
		! Interior faces
		DO i = 3,n
			temp = - sigma/2.*(3.*phi(i) - 4.*phi(i-1) + phi(i-2)) &
				+ sigma*sigma/2.*(phi(i) - 2.*phi(i-1) + phi(i-2))
			source = c1*sin(k*dx*REAL(i-1) - w*time) - c2*cos(k*dx*REAL(i-1) - w*time)
			Update(i) = Update(i) + temp + source
		END DO

	END FUNCTION Update

	SUBROUTINE BeamWarming(phi, time)

		IMPLICIT NONE

		REAL, INTENT(INOUT) :: phi(:)
		REAL, INTENT(OUT) :: time

		INTEGER :: n, nTStep, i
		REAL :: temp
		REAL, ALLOCATABLE :: solArr(:,:)
		CHARACTER(3) :: label(6)

		n = SIZE(phi,1)
		ALLOCATE(solArr(6,n))

		time = 0; nTStep = 0
		DO WHILE(time < t_f - dt)

			phi(:) = phi(:) + Update(phi, time)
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

		! Take smaller time step in order to end at exactly t_f
		temp = dt
		dt = t_f - time
		sigma = a_adv*dt/dx
		IF (dt > 0.) THEN
			WRITE(*,*) "Time step", nTStep, "time", time, "phi(4)", phi(4)
			WRITE(*,*) "A tiny time step", dt, "is used."
		END IF
		phi(:) = phi(:) + Update(phi, time)
		time = time + dt
		nTStep = nTStep + 1
	
		! Recover original dt
		dt = temp
		sigma = a_adv*dt/dx
		
		WRITE(*,*) "Time step", nTStep, "time", time, "phi(4)", phi(4)
		DO i = 1,n
			solArr(6,i) = phi(i)
		END DO
		
		label(1) = "x_i"; label(2) = "T1"; label(3) = "T2"; label(4) = "T3"
		label(5) = "T4"; label(6) = "T5"
		CALL PlotFigure(1, "phi_T.dat", "x", "phi", label, 6, n, solArr)	
		WRITE(*,"(A,1X,I6,1X,A,1X,F18.16)") &
			"After number of time steps", nTStep, "the time is", time
		WRITE(*,"(A)")

	END SUBROUTINE BeamWarming

END MODULE Dynamics
