MODULE Dynamics

	USE Initialization
	USE Grid_Levels, ONLY : gl

CONTAINS

	SUBROUTINE RK2_U2(igl, isl, phi0, phi)

		IMPLICIT NONE

		INTEGER, INTENT(IN) :: igl, isl
		REAL, INTENT(IN) :: phi0(:,:)
		REAL, ALLOCATABLE, INTENT(OUT) :: phi(:,:)

		INTEGER :: ef, halo, nx, ny, nt, i, j
		REAL, ALLOCATABLE :: old(:,:), adv(:,:)
		REAL :: cflx, cfly, dt, time

		halo = 2
		cflx = gl(igl)%sl(isl)%cflx
		cfly = gl(igl)%sl(isl)%cfly
		dt = gl(igl)%sl(isl)%dt
		nt = gl(igl)%sl(isl)%nt
		nx = SIZE(phi0,1) + 2*halo
		ny = SIZE(phi0,2) + 2*halo

!!! need to change
		IF (cflx > 0.5 .OR. cfly > 0.5) THEN
			WRITE(*,*) "This CFL number will lead to instability !"
			STOP
		END IF

		ALLOCATE(phi(nx,ny), old(nx,ny), adv(nx,ny), STAT=ef)
		IF (ef /= 0) THEN
			WRITE(*,*) "Error: Cannot allocate phi, old, adv !"
			STOP
		END IF

		! Initial contition
		phi(:,:) = 0.
		phi(1 + halo : nx - halo, 1 + halo : ny - halo) = phi0(:,:)
		
		! Periodic bounday condition
		phi(1 : halo, :) = phi(nx + 1 - 2*halo : nx - halo, :)
		phi(:, 1 : halo) = phi(:, ny + 1 - 2*halo : ny - halo)
		phi(nx + 1 - halo : nx, :) = phi(1 + halo : 2*halo, :)
		phi(:, ny + 1 - halo : ny) = phi(:, 1 + halo : 2*halo)

		time = 0;
		DO i = 1, nt
			old(:,:) = phi(:,:)
			CALL U2(igl, isl, halo, time, phi, adv)
			phi(:,:) = old(:,:) + 0.5*dt*adv(:,:)
			CALL U2(igl, isl, halo, time + 0.5*dt, phi, adv)
			phi(:,:) = old(:,:) + dt*adv(:,:)
			time = REAL(i)*dt
		END DO

		DEALLOCATE(old, adv, STAT=ef)
		IF (ef /= 0) THEN
			WRITE(*,*) "Error: Cannot deallocate old, adv !"
			STOP
		END IF

		WRITE(*, "(A,1X,I6,1X,A,1X,F22.16)") &
			"After number of time steps", nt, "the time is", time

	END SUBROUTINE RK2_U2

	SUBROUTINE U2(igl, isl, halo, time, phi, adv)

		IMPLICIT NONE

		INTEGER, INTENT(IN) :: igl, isl, halo
		REAL, INTENT(IN) :: time
		REAL, INTENT(INOUT) :: phi(:,:)
		REAL, INTENT(OUT) :: adv(:,:)

		INTEGER :: ef, nx, ny, i, j
		REAL :: dx, dy

		dx = gl(igl)%sl(isl)%dx
		dy = gl(igl)%sl(isl)%dy
		nx = SIZE(adv,1)
		ny = SIZE(adv,2)

		! Periodic bounday condition
		phi(1 : halo, :) = phi(nx + 1 - 2*halo : nx - halo, :)
		phi(:, 1 : halo) = phi(:, ny + 1 - 2*halo : ny - halo)
		phi(nx + 1 - halo : nx, :) = phi(1 + halo : 2*halo, :)
		phi(:, ny + 1 - halo : ny) = phi(:, 1 + halo : 2*halo)

		adv(:,:) = 0.
		DO j = 1 + halo, ny - halo
			DO i = 1 + halo, nx - halo
				adv(i,j) = - ax/(2.*dx)*(phi(i-2,j) - 4.*phi(i-1,j) + 3.*phi(i,j)) &
									 - ay/(2.*dy)*(phi(i,j-2) - 4.*phi(i,j-1) + 3.*phi(i,j))
			END DO
		END DO

	END SUBROUTINE U2

END MODULE Dynamics
