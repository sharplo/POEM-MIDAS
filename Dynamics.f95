MODULE Dynamics

	USE Input_Output

CONTAINS

	FUNCTION BWupdate(phi, time)

		IMPLICIT NONE

		REAL, ALLOCATABLE :: BWupdate(:)
		REAL, INTENT(IN) :: phi(:), time

		INTEGER :: n, i, errorFlag
		REAL :: c1, c2, temp, source
		
		n = SIZE(phi,1)
		ALLOCATE(BWupdate(n), STAT=errorFlag)
		IF (errorFlag /= 0) THEN
			WRITE(*,*) "Error: Could not allocate BWupdate!"
			STOP
		END IF

		! Constants
		c1 = (w_wave - a_adv*k_wave)*dt
		c2 = (w_wave*w_wave - a_adv*a_adv*k_wave*k_wave)*dt*dt/2.
		
		BWupdate(:) = 0; source = 0
		
		! Left boundary faces with periodic bc
		temp = - sigma/2.*(3.*phi(1) - 4.*phi(n) + phi(n-1)) &
			+ sigma*sigma/2.*(phi(1) - 2.*phi(n) + phi(n-1))
		source = c1*sin(- w_wave*time) - c2*cos(- w_wave*time)
		BWupdate(1) = BWupdate(1) + temp + source
		
		temp = - sigma/2.*(3.*phi(2) - 4.*phi(1) + phi(n)) &
			+ sigma*sigma/2.*(phi(2) - 2.*phi(1) + phi(n))
		source = c1*sin(k_wave*dx - w_wave*time) - c2*cos(k_wave*dx - w_wave*time)
		BWupdate(2) = BWupdate(2) + temp + source
		
		! Interior faces
		DO i = 3,n
			temp = - sigma/2.*(3.*phi(i) - 4.*phi(i-1) + phi(i-2)) &
				+ sigma*sigma/2.*(phi(i) - 2.*phi(i-1) + phi(i-2))
			source = c1*sin(k_wave*dx*REAL(i-1) - w_wave*time) &
        - c2*cos(k_wave*dx*REAL(i-1) - w_wave*time)
			BWupdate(i) = BWupdate(i) + temp + source
		END DO

	END FUNCTION BWupdate

	FUNCTION BWdiff(phi, time) ! not verified, when r_x=0.5 && r_t=0.25

		IMPLICIT NONE

		REAL, ALLOCATABLE :: BWdiff(:)
		REAL, INTENT(IN) :: phi(:), time

		INTEGER :: n, i, errorFlag
		REAL :: c3, c4, temp, source
		
		n = SIZE(phi,1)
		ALLOCATE(BWdiff(n), STAT=errorFlag)
		IF (errorFlag /= 0) THEN
			WRITE(*,*) "Error: Could not allocate BWdiff!"
			STOP
		END IF

		! Constants
		c3 = a_adv*nu*k_wave**3*dt*dt
    c4 = nu*k_wave*k_wave*(1. - 0.5*nu*k_wave*k_wave)*dt*dt
		
		BWdiff(:) = 0; source = 0
		
		! Left boundary faces with periodic bc
    temp = - nu*dt/(12.*dx*dx)*(phi(3) - 16.*phi(2) + 30.*phi(1) &
                                - 16.*phi(n) + phi(n-1)) &
        - a_adv*nu*dt*dt/(8.*dx**3)*(phi(4) - 8.*phi(3) + 13.*phi(2) &
                                     - 13.*phi(n) + 8.*phi(n-1) - phi(n-2)) &
        - (nu*dt)**2/(12.*dx**4)*(phi(4) - 12.*phi(3) + 39.*phi(2) - 56.*phi(1) &
                                  + 39.*phi(n) - 12.*phi(n-1) + phi(n-2))
		source = c3*sin(- w_wave*time) + c4*cos(- w_wave*time)
    BWdiff(1) = BWdiff(1) + temp + source
		
    temp = - nu*dt/(12.*dx*dx)*(phi(4) - 16.*phi(3) + 30.*phi(2) &
                                - 16.*phi(1) + phi(n)) &
        - a_adv*nu*dt*dt/(8.*dx**3)*(phi(5) - 8.*phi(4) + 13.*phi(3) &
                                     - 13.*phi(1) + 8.*phi(n) - phi(n-1)) &
        - (nu*dt)**2/(12.*dx**4)*(phi(5) - 12.*phi(4) + 39.*phi(3) - 56.*phi(2) &
                                  + 39.*phi(1) - 12.*phi(n) + phi(n-1))
		source = c3*sin(k_wave*dx - w_wave*time) + c4*cos(k_wave*dx - w_wave*time)
    BWdiff(2) = BWdiff(2) + temp + source
		
    temp = - nu*dt/(12.*dx*dx)*(phi(5) - 16.*phi(4) + 30.*phi(3) &
                                - 16.*phi(n) + phi(1)) &
        - a_adv*nu*dt*dt/(8.*dx**3)*(phi(6) - 8.*phi(5) + 13.*phi(4) &
                                     - 13.*phi(2) + 8.*phi(1) - phi(n)) &
        - (nu*dt)**2/(12.*dx**4)*(phi(6) - 12.*phi(5) + 39.*phi(4) - 56.*phi(3) &
                                  + 39.*phi(2) - 12.*phi(1) + phi(n))
		source = c3*sin(k_wave*dx*2. - w_wave*time) + c4*cos(k_wave*dx*2. - w_wave*time)
    BWdiff(3) = BWdiff(3) + temp + source
		
    ! Interior faces
		DO i = 4,n-3
      temp = - nu*dt/(12.*dx*dx)*(phi(i+2) - 16.*phi(i+1) + 30.*phi(i) &
                                - 16.*phi(i-1) + phi(i-2)) &
        - a_adv*nu*dt*dt/(8.*dx**3)*(phi(i+3) - 8.*phi(i+2) + 13.*phi(i+1) &
                                     - 13.*phi(i-1) + 8.*phi(i-2) - phi(i-3)) &
        - (nu*dt)**2/(12.*dx**4)*(phi(i+3) - 12.*phi(i+2) + 39.*phi(i+1) - 56.*phi(i) &
                                  + 39.*phi(i-1) - 12.*phi(i-2) + phi(i-3))
			source = c3*sin(k_wave*dx*REAL(i-1) - w_wave*time) &
        + c4*cos(k_wave*dx*REAL(i-1) - w_wave*time)
      BWdiff(i) = BWdiff(i) + temp + source
		END DO

		! Right boundary faces with periodic bc
    temp = - nu*dt/(12.*dx*dx)*(phi(n) - 16.*phi(n-1) + 30.*phi(n-2) &
                                - 16.*phi(n-3) + phi(n-4)) &
        - a_adv*nu*dt*dt/(8.*dx**3)*(phi(1) - 8.*phi(n) + 13.*phi(n-1) &
                                     - 13.*phi(n-3) + 8.*phi(n-4) - phi(n-5)) &
        - (nu*dt)**2/(12.*dx**4)*(phi(1) - 12.*phi(n) + 39.*phi(n-1) - 56.*phi(n-2) &
                                  + 39.*phi(n-3) - 12.*phi(n-4) + phi(n-5))
		source = c3*sin(k_wave*dx*REAL(n-3) - w_wave*time) &
      + c4*cos(k_wave*dx*REAL(n-3) - w_wave*time)
    BWdiff(n-2) = BWdiff(n-2) + temp + source

    temp = - nu*dt/(12.*dx*dx)*(phi(1) - 16.*phi(n) + 30.*phi(n-1) &
                                - 16.*phi(n-2) + phi(n-3)) &
        - a_adv*nu*dt*dt/(8.*dx**3)*(phi(2) - 8.*phi(1) + 13.*phi(n) &
                                     - 13.*phi(n-2) + 8.*phi(n-3) - phi(n-4)) &
        - (nu*dt)**2/(12.*dx**4)*(phi(2) - 12.*phi(1) + 39.*phi(n) - 56.*phi(n-1) &
                                  + 39.*phi(n-2) - 12.*phi(n-3) + phi(n-4))
		source = c3*sin(k_wave*dx*REAL(n-2) - w_wave*time) &
      + c4*cos(k_wave*dx*REAL(n-2) - w_wave*time)
    BWdiff(n-1) = BWdiff(n-1) + temp + source

    temp = - nu*dt/(12.*dx*dx)*(phi(2) - 16.*phi(1) + 30.*phi(n) &
                                - 16.*phi(n-1) + phi(n-2)) &
        - a_adv*nu*dt*dt/(8.*dx**3)*(phi(3) - 8.*phi(2) + 13.*phi(1) &
                                     - 13.*phi(n-1) + 8.*phi(n-2) - phi(n-3)) &
        - (nu*dt)**2/(12.*dx**4)*(phi(3) - 12.*phi(2) + 39.*phi(1) - 56.*phi(n) &
                                  + 39.*phi(n-1) - 12.*phi(n-2) + phi(n-3))
		source = c3*sin(k_wave*dx*REAL(n-1) - w_wave*time) &
      + c4*cos(k_wave*dx*REAL(n-1) - w_wave*time)
    BWdiff(n) = BWdiff(n) + temp + source

	END FUNCTION BWdiff

	SUBROUTINE BeamWarming(phi)

		IMPLICIT NONE

		REAL, INTENT(INOUT) :: phi(:)

		INTEGER :: n, nt, i, errorFlag
		REAL, ALLOCATABLE :: solArr(:,:)
		REAL :: time, temp

		IF (sigma > 2.) THEN
			WRITE(*,*) "CFL number greater than 2 will lead to instability!"
			STOP
		END IF

		n = SIZE(phi,1)
		ALLOCATE(solArr(6,n), STAT=errorFlag)
		IF (errorFlag /= 0) THEN
			WRITE(*,*) "Error: Could not allocate solArr!"
			STOP
		END IF

		time = 0; nt = 0
		DO WHILE(time < t_f - dt)

			phi(:) = phi(:) + BWupdate(phi, time) + BWdiff(phi, time)
			time = time + dt
			nt = nt + 1

!			IF (time >= 0.2*t_f .AND. time < 0.2*t_f+dt) THEN
!				WRITE(*,*) "Time step", nt, "time", time, "phi(4)", phi(4)
!				DO i = 1,n
!					solArr(1,i) = REAL(i-1)*dx
!					solArr(2,i) = phi(i)
!				END DO
!			ELSE IF (time >= 0.4*t_f .AND. time < 0.4*t_f+dt) THEN
!				WRITE(*,*) "Time step", nt, "time", time, "phi(4)", phi(4)
!				DO i = 1,n
!					solArr(3,i) = phi(i)
!				END DO
!			ELSE IF (time >= 0.6*t_f .AND. time < 0.6*t_f+dt) THEN
!				WRITE(*,*) "Time step", nt, "time", time, "phi(4)", phi(4)
!				DO i = 1,n
!					solArr(4,i) = phi(i)
!				END DO
!			ELSE IF (time >= 0.8*t_f .AND. time < 0.8*t_f+dt) THEN
!				WRITE(*,*) "Time step", nt, "time", time, "phi(4)", phi(4)
!				DO i = 1,n
!					solArr(5,i) = phi(i)
!				END DO
!			END IF

		END DO

		! Tiny time difference from t_f
		temp = dt
		dt = t_f - time
		sigma = a_adv*dt/dx

		! Stop at t_f in exact
		phi(:) = phi(:) + BWupdate(phi, time) + BWdiff(phi, time)
		time = time + dt
		nt = nt + 1

		! Change back to original settings
		dt = temp
		sigma = a_adv*dt/dx

!		WRITE(*,*) "Time step", nt, "time", time, "phi(4)", phi(4)
!		DO i = 1,n
!			solArr(6,i) = phi(i)
!		END DO
!		
!		label6(1) = "x_i"; label6(2) = "T1"; label6(3) = "T2"; label6(4) = "T3"
!		label6(5) = "T4"; label6(6) = "T5"
!		CALL PlotFigure(1, "phi_T.dat", "x", "phi", label6, solArr)
		WRITE(*,"(A,1X,I6,1X,A,1X,F18.16)") &
			"After number of time steps", nt, "the time is", time

	END SUBROUTINE BeamWarming

	FUNCTION U2(arr, time)

		IMPLICIT NONE

		REAL, ALLOCATABLE :: U2(:)
		REAL, INTENT(IN) :: arr(:), time

		INTEGER :: n, i, errorFlag

		n = SIZE(arr,1)
		ALLOCATE(U2(n), STAT=errorFlag)
		IF (errorFlag /= 0) THEN
			WRITE(*,*) "Error: Could not allocate U2!"
			STOP
		END IF

		U2(1) = - a_adv*(3.*arr(1) - 4.*arr(n) + arr(n-1))/(2.*dx) &
				+ (w_wave - a_adv*k_wave)*sin(- w_wave*time)
		U2(2) = - a_adv*(3.*arr(2) - 4.*arr(1) + arr(n))/(2.*dx) &
				+ (w_wave - a_adv*k_wave)*sin(k_wave*dx - w_wave*time)

		DO i = 3,n
			U2(i) = - a_adv*(3.*arr(i) - 4.*arr(i-1) + arr(i-2))/(2.*dx) &
					+ (w_wave - a_adv*k_wave)*sin(k_wave*dx*REAL(i-1) - w_wave*time)
		END DO

	END FUNCTION U2

	FUNCTION D4(arr, time)

		IMPLICIT NONE

		REAL, ALLOCATABLE :: D4(:)
		REAL, INTENT(IN) :: arr(:), time

		INTEGER :: n, i, errorFlag

		n = SIZE(arr,1)
		ALLOCATE(D4(n), STAT=errorFlag)
		IF (errorFlag /= 0) THEN
			WRITE(*,*) "Error: Could not allocate D4!"
			STOP
		END IF

    D4(1) = - nu/(12.*dx*dx)*(arr(3) - 16.*arr(2) + 30.*arr(1) &
                                - 16.*arr(n) + arr(n-1)) &
            + nu*k_wave*k_wave*cos(- w_wave*time)

    D4(2) = - nu/(12.*dx*dx)*(arr(4) - 16.*arr(3) + 30.*arr(2) &
                                - 16.*arr(1) + arr(n)) &
            + nu*k_wave*k_wave*cos(k_wave*dx - w_wave*time)

		DO i = 3,n-2
      D4(i) = - nu/(12.*dx*dx)*(arr(i+2) - 16.*arr(i+1) + 30.*arr(i) &
                                  - 16.*arr(i-1) + arr(i-2)) &
              + nu*k_wave*k_wave*cos(k_wave*dx*REAL(i-1) - w_wave*time)
		END DO

    D4(n-1) = - nu/(12.*dx*dx)*(arr(1) - 16.*arr(n) + 30.*arr(n-1) &
                                - 16.*arr(n-2) + arr(n-3)) &
            + nu*k_wave*k_wave*cos(k_wave*dx*REAL(n-2) - w_wave*time)

    D4(n) = - nu/(12.*dx*dx)*(arr(2) - 16.*arr(1) + 30.*arr(n) &
                                - 16.*arr(n-1) + arr(n-2)) &
            + nu*k_wave*k_wave*cos(k_wave*dx*REAL(n-1) - w_wave*time)

	END FUNCTION D4

	SUBROUTINE RK2_U2(phi)

		IMPLICIT NONE

		REAL, INTENT(INOUT) :: phi(:)

		INTEGER :: n, nt, errorFlag
		REAL, ALLOCATABLE :: old(:)
		REAL :: time, temp

		IF (sigma > 0.5) THEN
			WRITE(*,*) "CFL number greater than 0.5 will lead to instability!"
			STOP
		END IF

		n = SIZE(phi,1)
		ALLOCATE(old(n), STAT=errorFlag)
		IF (errorFlag /= 0) THEN
			WRITE(*,*) "Error: Could not allocate old!"
			STOP
		END IF
		
		time = 0; nt = 0
		DO WHILE(time < t_f - dt)
			old(:) = phi(:)
			phi(:) = old(:) + 0.5*dt*(U2(phi, time) + D4(phi, time))
			phi(:) = old(:) + dt*(U2(phi, time + 0.5*dt) + D4(phi, time + 0.5*dt))
			time = time + dt
			nt = nt + 1
		END DO

		! Tiny time difference from t_f
		temp = dt
		dt = t_f - time
		sigma = a_adv*dt/dx

		! Stop at t_f in exact
		old(:) = phi(:)
		phi(:) = old(:) + 0.5*dt*(U2(phi, time) + D4(phi, time))
		phi(:) = old(:) + dt*(U2(phi, time + 0.5*dt) + D4(phi, time + 0.5*dt))
		time = time + dt
		nt = nt + 1

		! Change back to original settings
		dt = temp
		sigma = a_adv*dt/dx

		WRITE(*,"(A,1X,I6,1X,A,1X,F18.16)") &
			"After number of time steps", nt, "the time is", time

	END SUBROUTINE RK2_U2

	FUNCTION U1(arr, time)

		IMPLICIT NONE

		REAL, ALLOCATABLE :: U1(:)
		REAL, INTENT(IN) :: arr(:), time

		INTEGER :: n, i, errorFlag

		n = SIZE(arr,1)
		ALLOCATE(U1(n), STAT=errorFlag)
		IF (errorFlag /= 0) THEN
			WRITE(*,*) "Error: Could not allocate U1!"
			STOP
		END IF

		U1(1) = - a_adv*(arr(1) - arr(n))/dx &
				+ (w_wave - a_adv*k_wave)*sin(- w_wave*time)

		DO i = 2,n
			U1(i) = - a_adv*(arr(i) - arr(i-1))/dx &
					+ (w_wave - a_adv*k_wave)*sin(k_wave*dx*REAL(i-1) - w_wave*time)
		END DO

	END FUNCTION U1

	SUBROUTINE EU_U1(phi)

		IMPLICIT NONE

		REAL, INTENT(INOUT) :: phi(:)

		INTEGER :: nt
		REAL :: time, temp

		IF (sigma > 1.) THEN
			WRITE(*,*) "CFL number greater than 1 will lead to instability!"
			STOP
		END IF

		time = 0; nt = 0
		DO WHILE(time < t_f - dt)
			phi(:) = phi(:) + dt*U1(phi, time)
			time = time + dt
			nt = nt + 1
		END DO

		! Tiny time difference from t_f
		temp = dt
		dt = t_f - time
		sigma = a_adv*dt/dx

		! Stop at t_f in exact
		phi(:) = phi(:) + dt*U1(phi, time)
		time = time + dt
		nt = nt + 1

		! Change back to original settings
		dt = temp
		sigma = a_adv*dt/dx

		WRITE(*,"(A,1X,I6,1X,A,1X,F18.16)") &
			"After number of time steps", nt, "the time is", time

	END SUBROUTINE EU_U1

END MODULE Dynamics
