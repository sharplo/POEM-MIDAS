MODULE Approx_Solution

	USE Data_Structure
	USE Exact_Solution, ONLY: SourceAdv

CONTAINS

	SUBROUTINE ApproxSolution(igl, isl, phi0, phi)

		IMPLICIT NONE

		INTEGER, INTENT(IN) :: igl, isl
		REAL, INTENT(IN) :: phi0(:,:)
		REAL, ALLOCATABLE, INTENT(OUT) :: phi(:,:)

		INTEGER :: ef, nx, ny, nt, i, j
		REAL, ALLOCATABLE :: old(:,:), adv(:,:)
		REAL :: cflx, cfly, dt, time

		cflx = gl(igl)%sl(isl)%cflx
		cfly = gl(igl)%sl(isl)%cfly
		dt = gl(igl)%sl(isl)%dt
		nt = gl(igl)%sl(isl)%nt
		nx = SIZE(phi0,1) + 2*halo
		ny = SIZE(phi0,2) + 2*halo

		ALLOCATE(phi(nx,ny), old(nx,ny), adv(nx,ny), STAT=ef)
		IF (ef /= 0) THEN
			WRITE(*,*) "Error: Cannot allocate phi, old, adv !"
			STOP
		END IF

		! Initial contition
		time = 0.
		phi(:,:) = 0.
		phi(1 + halo : nx - halo, 1 + halo : ny - halo) = phi0(:,:)
		
		! Boundary condition
		CALL PeriodicBC(phi)

		! Time integration
		SELECT CASE(tSch)
		CASE("EU")
			IF (cflx > 1. .OR. cfly > 1.) THEN
				WRITE(*,*) "This CFL number will lead to instability !"
				STOP
			END IF

			DO i = 1, nt
				CALL RHS(igl, isl, time, phi, adv)
				phi(:,:) = phi(:,:) + dt*adv(:,:)
				time = REAL(i)*dt
			END DO

		CASE("RK2")
			IF (cflx > 0.5 .OR. cfly > 0.5) THEN
				WRITE(*,*) "This CFL number will lead to instability !"
				STOP
			END IF

			DO i = 1, nt
				old(:,:) = phi(:,:)
				CALL RHS(igl, isl, time, phi, adv)
				phi(:,:) = old(:,:) + 0.5*dt*adv(:,:)
				CALL RHS(igl, isl, time + 0.5*dt, phi, adv)
				phi(:,:) = old(:,:) + dt*adv(:,:)
				time = REAL(i)*dt
			END DO

		CASE DEFAULT
			WRITE(*,*) "Error: Not written yet !"
			STOP
		END SELECT

		DEALLOCATE(old, adv, STAT=ef)
		IF (ef /= 0) THEN
			WRITE(*,*) "Error: Cannot deallocate old, adv !"
			STOP
		END IF

		WRITE(*, "(A,1X,I6,1X,A,1X,F22.16)") &
			"After number of time steps", nt, "the time is", time

	END SUBROUTINE ApproxSolution


	SUBROUTINE PeriodicBC(phi)

		IMPLICIT NONE

		REAL, INTENT(INOUT) :: phi(:,:)

		INTEGER :: nx, ny

		nx = SIZE(phi,1); ny = SIZE(phi,2)

		phi(1 : halo, :) = phi(nx + 1 - 2*halo : nx - halo, :)
		phi(nx + 1 - halo : nx, :) = phi(1 + halo : 2*halo, :)
		phi(:, 1 : halo) = phi(:, ny + 1 - 2*halo : ny - halo)
		phi(:, ny + 1 - halo : ny) = phi(:, 1 + halo : 2*halo)

	END SUBROUTINE PeriodicBC

	SUBROUTINE RHS(igl, isl, time, phi, adv)

		IMPLICIT NONE

		INTEGER, INTENT(IN) :: igl, isl
		REAL, INTENT(IN) :: time
		REAL, INTENT(INOUT) :: phi(:,:)
		REAL, INTENT(OUT) :: adv(:,:)

		INTEGER :: ef, nx, ny, i, j
		REAL :: dx, dy, x_adv, y_adv

		dx = gl(igl)%sl(isl)%dx
		dy = gl(igl)%sl(isl)%dy
		nx = SIZE(adv,1)
		ny = SIZE(adv,2)

		! Boundary condition
		CALL PeriodicBC(phi)

		! Advection
		adv(:,:) = 0.

		SELECT CASE(xySch)
		CASE("time")
			adv(:,:) = time**4
		CASE("U1")
			DO j = 1 + halo, ny - halo
				y_adv = dy * REAL(j-1-halo)
				DO i = 1 + halo, nx - halo
					x_adv = dx * REAL(i-1-halo)
					adv(i,j) = - ax/dx*(phi(i,j) - phi(i-1,j)) &
										 - ay/dy*(phi(i,j) - phi(i,j-1)) &
										 + SourceAdv(time, x_adv, y_adv)
				END DO
			END DO
		CASE("U2")
			DO j = 1 + halo, ny - halo
				y_adv = dy * REAL(j-1-halo)
				DO i = 1 + halo, nx - halo
					x_adv = dx * REAL(i-1-halo)
					adv(i,j) = - ax/(2.*dx)*(3.*phi(i,j) - 4.*phi(i-1,j) + phi(i-2,j)) &
										 - ay/(2.*dy)*(3.*phi(i,j) - 4.*phi(i,j-1) + phi(i,j-2)) &
										 + SourceAdv(time, x_adv, y_adv)
				END DO
			END DO
		CASE DEFAULT
			WRITE(*,*) "Error: Not written yet !"
			STOP
		END SELECT

	END SUBROUTINE RHS

END MODULE Approx_Solution
